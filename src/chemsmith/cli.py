"""Unified ChemSmith CLI (`chemsmith render | draw | workbench | feedback | prefs | verify | preview | normalize | stoich | packs | mcp`)."""

from __future__ import annotations

import argparse
import inspect
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from .core.ir import DisplayIntent, ir_from_smiles
from .core.sugar_truth import compile_sugar_spec
from .io import normalize_external_cdxml
from .packs import load_packs
from .pipeline import draw_from_ir, preview_file, verify_file
from .recipe import render_recipe
from .scaffolds import RING_TEMPLATES
from .stoich import compute_stoichiometry


def _print_result(res: Dict[str, Any], as_json: bool) -> None:
    if as_json:
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return
    if "ok" in res:
        status = "OK" if res["ok"] else "FAILED"
        parts = [f"[{status}]"]
        for k in ("cdxml", "svg", "png", "cdx"):
            if res.get(k):
                parts.append(f"{k}={res[k]}")
        print(" ".join(parts))
        if not res["ok"]:
            if res.get("gate1"):
                for g in (res["gate1"] if isinstance(res["gate1"], list) else [res["gate1"]]):
                    if not g.get("ok"):
                        print("  Gate 1 issue:", json.dumps(g, ensure_ascii=False))
            if res.get("gate2") and not res["gate2"].get("ok"):
                print("  Gate 2 errors:", json.dumps(res["gate2"].get("errors", []), ensure_ascii=False))
    else:
        print(json.dumps(res, ensure_ascii=False, indent=2))


def main(argv: Optional[List[str]] = None) -> int:
    # Guard Windows GBK consoles against UnicodeEncodeError when printing arrows/superscripts/symbols
    for _stream in (sys.stdout, sys.stderr):
        if hasattr(_stream, "reconfigure"):
            try:
                _stream.reconfigure(errors="replace")
            except Exception:
                pass
    _LIVE_SHORTCUTS = {"open", "import", "move", "layout", "edit", "link", "inspect", "export"}
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    # Allow both `cs move prod 0.5 0` and `cs live move prod 0.5 0`, with --doc/--state/--no-sight in any position
    if raw_argv and raw_argv[0] in _LIVE_SHORTCUTS:
        raw_argv = ["live", *raw_argv]
    if raw_argv and raw_argv[0] == "live":
        hoisted: List[str] = ["live"]
        rest: List[str] = []
        i = 1
        while i < len(raw_argv):
            tok = raw_argv[i]
            if tok in ("--doc", "--state") and i + 1 < len(raw_argv):
                hoisted.extend([tok, raw_argv[i + 1]])
                i += 2
                continue
            if tok.startswith("--doc=") or tok.startswith("--state="):
                hoisted.append(tok)
                i += 1
                continue
            if tok == "--no-sight" and not any(r == "inspect" for r in rest):
                hoisted.append(tok)
                i += 1
                continue
            rest.append(tok)
            i += 1
        raw_argv = hoisted + rest

    parser = argparse.ArgumentParser(prog="cs", description="ChemSmith live chemistry drawing software")
    sub = parser.add_subparsers(dest="cmd", required=False)

    sub.add_parser("guide", help="Print compact self-onboarding guide for agents (<=38 lines)")
    sub.add_parser("onboard", help="Print AI-guided live onboarding script so the user's own AI teaches them on canvas in 2 minutes")
    p_ak = sub.add_parser(
        "adapter-kit",
        help="Print self-contained Core+Shell integration contract (MCP + CLI + app-rpc) so any third-party Agent/Harness can build its own thin shell",
    )
    p_ak.add_argument("--doc", dest="ak_doc", default=None, help="Optional current .csmith.json path to include")
    p_ak.add_argument("--json", action="store_true", help="Print machine-readable JSON contract")

    p_hlp = sub.add_parser("help", help="Print runnable zero-context action card for any topic (cycle/dual_cycle/branch/noe/mol/box/table/energy/axis/snfg/reuse)")
    p_hlp.add_argument("topic", nargs="?", default=None, help="Topic name (omit to list all topics)")

    p_do = sub.add_parser(
        "do",
        help="Execute plain multi-line ChemSmith canvas actions from file, stdin ('-'), or --cmd (zero .py scripts)",
    )
    p_do.add_argument("source", nargs="?", default="-", help="Path to action file, or '-' to read from stdin")
    p_do.add_argument("-c", "--cmd", dest="inline_cmd", default=None, help="Inline action string (use ';' or newline to separate lines)")
    p_do.add_argument("--doc", dest="do_doc", default=None, help="Optional existing .csmith.json to operate on")
    p_do.add_argument("--state", dest="state_file", default=None, help="Optional live session pointer file (default: .chemsmith_live.json)")
    p_do.add_argument("-o", "--out", dest="out_base", default=None, help="Optional auto-export base path if actions omit `export`")
    p_do.add_argument("--no-prefs", action="store_true", help="Disable automatic local learned preferences")
    p_do.add_argument("--no-sight", action="store_true", help="Skip sight overlay PNG on auto-export")

    p_st = sub.add_parser("studio", help="Open native ChemSmith desktop workstation for live viewing & human fine-tuning")
    p_st.add_argument("doc_path", nargs="?", default=None, help="Path to .csmith.json (defaults to active live canvas)")
    p_st.add_argument("--state", dest="state_file", default=None, help="Optional live session pointer file")
    p_st.add_argument("--port", type=int, default=8765, help="Fallback localhost port for headless mode (default: 8765)")
    p_st.add_argument("--preset", default="paper", help="Preset if creating a new canvas")
    p_st.add_argument("--bg", "--detach", dest="background", action="store_true", help="Launch or wake up native desktop workstation in background")
    p_st.add_argument("--no-browser", action="store_true", help="Headless mode (skip desktop GUI)")

    p_an = sub.add_parser("analyze", help="Compute formula, MW, exact mass, and 4-decimal HRMS adducts for SMILES, peptide sequence, or live canvas molecule")
    p_an.add_argument("target", help="SMILES string, 3-letter peptide sequence (e.g. Ala-Gly-Phe-Ser), or molecule name on active canvas")
    p_an.add_argument("--doc", dest="analyze_doc", default=None, help="Optional .csmith.json to look up molecule name")
    p_an.add_argument("--state", dest="state_file", default=None)

    p_inb = sub.add_parser("inbox", help="Drain or manage offline pending screenshots & drawing requests queued in ChemSmith Desktop")
    p_inb.add_argument("action", nargs="?", default="list", choices=("list", "add", "done", "delete"))
    p_inb.add_argument("value", nargs="?", default=None, help="Instruction text (for add) or task ID (for done/delete)")
    p_inb.add_argument("--kind", default="request", choices=("request", "screenshot", "review"))
    p_inb.add_argument("--title", default=None)
    p_inb.add_argument("--doc", dest="inbox_doc", default=None)
    p_inb.add_argument("--image", dest="inbox_image", default=None)
    p_inb.add_argument("--reply", default="")
    p_inb.add_argument("--all", dest="show_all", action="store_true")
    p_inb.add_argument("--home", default=None)

    p_asst = sub.add_parser("assistant", help="Zero-glue universal assistant slot: let any local AI self-register its launch/dispatch command")
    p_asst.add_argument("action", nargs="?", default="show", choices=("show", "set", "clear"))
    p_asst.add_argument("--name", dest="asst_name", default=None, help="Human-readable assistant name")
    p_asst.add_argument("--app", dest="asst_app", default=None, help="Path to desktop app or .lnk shortcut")
    p_asst.add_argument("--url", dest="asst_url", default=None, help="Web AI URL")
    p_asst.add_argument("--cmd", dest="asst_cmd", default=None, help="Local command template (optional placeholders: {prompt} {doc} {image})")
    p_asst.add_argument("--home", default=None)

    p_rv = sub.add_parser("review", help="Manage pinpoint human coaching notes on the active live canvas (list|add|resolve|delete)")
    p_rv.add_argument("action", nargs="?", default="list", choices=("list", "add", "resolve", "delete"))
    p_rv.add_argument("value", nargs="?", default=None, help="Instruction text (for add) or note ID (for resolve/delete)")
    p_rv.add_argument("--doc", dest="review_doc", default=None, help="Target .csmith.json (defaults to active live canvas)")
    p_rv.add_argument("--state", dest="state_file", default=None)
    p_rv.add_argument("--target", default=None, help="Optional item name/ID bound to this coaching note")
    p_rv.add_argument("--bbox", default=None, help="Optional BL region 'x0,y0,x1,y1'")
    p_rv.add_argument(
        "--category",
        default="layout_balance",
        choices=("legibility", "visual_hierarchy", "chemical_convention", "chemistry_fix", "layout_balance", "group_house_style"),
    )
    p_rv.add_argument(
        "--scope",
        default="this_figure_only",
        choices=("this_figure_only", "local_lab_preference", "universal_chemistry_rule"),
    )
    p_rv.add_argument("--reply", default="", help="Resolution note when resolving")
    p_rv.add_argument("--learn", action="store_true", help="Record & promote this coaching note into local learned preferences")
    p_rv.add_argument("--all", dest="show_all", action="store_true", help="Show resolved notes too when listing")
    p_rv.add_argument("--home", default=None, help="Override CHEMSMITH_HOME directory")

    p_cp = sub.add_parser("copy", help="Copy active canvas (or file) to Windows clipboard as native ChemDraw CDX + PNG/DIB")
    p_cp.add_argument("source", nargs="?", default=None, help="Optional .csmith.json/.cdxml/.cdx path (defaults to active live canvas)")
    p_cp.add_argument("--state", dest="state_file", default=None)
    p_cp.add_argument("--no-png", action="store_true", help="Copy native binary CDX only")
    p_cp.add_argument("--width", type=int, default=2000)

    p_ps = sub.add_parser("paste", help="Paste native ChemDraw CDX/CDXML from Windows clipboard into active live canvas")
    p_ps.add_argument("--doc", dest="paste_doc", default=None, help="Target .csmith.json (defaults to active live canvas)")
    p_ps.add_argument("--state", dest="state_file", default=None)
    p_ps.add_argument("--name", dest="alias", default=None, help="Optional handle name for pasted item")
    p_ps.add_argument("--right-of", dest="right_of", default=None)
    p_ps.add_argument("--below", dest="below", default=None)

    p_cat = sub.add_parser("catalog", help="List finite choices (presets, colors, widgets, icons, rigid_3d_templates)")
    p_cat.add_argument("section", nargs="?", default=None, help="Optional section name")
    p_cat.add_argument("--json", action="store_true", help="Print JSON output")

    p_run = sub.add_parser(
        "run",
        help="Execute a short ChemSmith Live Python script using ChemSmith's own runtime and bind active live truth",
    )
    p_run.add_argument("script", help="Path to .py drawing script (Canvas and Mol are pre-injected)")
    p_run.add_argument("-o", "--out", dest="out_base", default=None, help="Default output base path if script omits export()")
    p_run.add_argument("--state", dest="state_file", default=None, help="Optional live session pointer file (default: .chemsmith_live.json)")
    p_run.add_argument("--no-sight", action="store_true", help="Skip sight overlay PNG on auto-export")
    p_run.add_argument("--width", type=int, default=2400, help="Target PNG width in pixels")

    p_ren = sub.add_parser("render", help="Render a YAML or JSON recipe into CDXML, SVG, and PNG")
    p_ren.add_argument("recipe", help="Path to .yml/.yaml/.json recipe file")
    p_ren.add_argument("-o", "--out", dest="out_cdxml", help="Override output .cdxml path")
    p_ren.add_argument("--no-svg", action="store_true", help="Disable SVG output")
    p_ren.add_argument("--no-png", action="store_true", help="Disable PNG output")
    p_ren.add_argument("--cdx", action="store_true", help="Attempt external .cdx conversion via CHEMSMITH_CDX_CMD")
    p_ren.add_argument("--width", type=int, default=None, help="Target PNG width in pixels")
    p_ren.add_argument("--json", action="store_true", help="Print JSON output")

    p_drw = sub.add_parser("draw", help="Draw a single SMILES or sugar specification directly")
    grp_drw = p_drw.add_mutually_exclusive_group(required=True)
    grp_drw.add_argument("--smiles", help="Input SMILES string")
    grp_drw.add_argument("--sugar", help="Carbohydrate specification string (e.g. a-D-Glcp)")
    p_drw.add_argument("-o", "--out", dest="out_cdxml", required=True, help="Output .cdxml path")
    p_drw.add_argument(
        "--style",
        default="standard_acs",
        help="Style preset name (standard_acs | rsc | angew | thesis_clean | thesis_minimal | presentation)",
    )
    p_drw.add_argument("--no-svg", action="store_true")
    p_drw.add_argument("--no-png", action="store_true")
    p_drw.add_argument("--cdx", action="store_true")
    p_drw.add_argument("--json", action="store_true")

    p_wb = sub.add_parser(
        "workbench",
        help="Execute an Agent-Native ChemDraw Workbench JSON ops file into CDXML, CDX, and PNG",
    )
    p_wb.add_argument("ops_file", help="Path to Workbench JSON ops file")
    p_wb.add_argument("-o", "--out", dest="out_cdxml", default=None, help="Output .cdxml path")
    p_wb.add_argument("--no-cdx", action="store_true", help="Disable binary .cdx output")
    p_wb.add_argument("--no-png", action="store_true", help="Disable .png preview output")
    p_wb.add_argument("--svg", action="store_true", help="Also emit .svg preview output")
    p_wb.add_argument("--emit-doc", action="store_true", help="Also emit reversible .csmith.json project document")
    p_wb.add_argument("--load-doc", dest="load_doc", default=None, help="Reload existing .csmith.json and apply ops on top")
    p_wb.add_argument("--no-local-prefs", action="store_true", help="Disable automatic ~/.chemsmith/packs/learned/preferences.json rules")
    p_wb.add_argument(
        "--frame-width-pt",
        type=float,
        default=None,
        help="Optional fixed-width invisible white locking frame width in pt",
    )
    p_wb.add_argument("--no-white-frame", action="store_true", help="Disable white locking frame rectangle")
    p_wb.add_argument(
        "--preset",
        choices=("paper", "thesis_a4", "slide_16_9"),
        default=None,
        help="Canvas preset (paper | thesis_a4 | slide_16_9)",
    )
    p_wb.add_argument("--width", type=int, default=None, help="Target PNG width in pixels")

    p_fb = sub.add_parser(
        "feedback",
        help="Diff two .csmith.json drafts and record rationale-annotated human feedback into the local edit corpus",
    )
    p_fb.add_argument("--before", required=True, help="Path to draft .csmith.json before human edits")
    p_fb.add_argument("--after", required=True, help="Path to refined .csmith.json after human edits")
    p_fb.add_argument("--diff-only", action="store_true", help="Print semantic diff JSON without appending to journal")
    p_fb.add_argument(
        "--category",
        action="append",
        dest="categories",
        default=[],
        choices=("legibility", "visual_hierarchy", "chemical_convention", "chemistry_fix", "layout_balance", "group_house_style"),
        help="Rationale category tag (repeatable)",
    )
    p_fb.add_argument("--note", default="", help="Plain-language explanation of why these edits were made")
    p_fb.add_argument(
        "--scope",
        default="local_lab_preference",
        choices=("this_figure_only", "local_lab_preference", "universal_chemistry_rule"),
        help="Generalization scope for this edit feedback",
    )
    p_fb.add_argument("--actor", default="human", help="Actor label (default: human)")
    p_fb.add_argument("--doc-id", dest="doc_id", default=None, help="Optional document ID")
    p_fb.add_argument("--intent", default=None, help="Optional original user intent summary")
    p_fb.add_argument("--save-trajectory", action="store_true", help="Save aligned (before, events, after) trajectory JSON")
    p_fb.add_argument("--promote", action="store_true", help="Promote qualifying journal rules into learned preferences.json")
    p_fb.add_argument("--pin", action="store_true", help="Pin promoted rules immediately (min_count=1)")
    p_fb.add_argument("--home", default=None, help="Override CHEMSMITH_HOME directory")

    p_pr = sub.add_parser(
        "prefs",
        help="Inspect, brief, add-note, promote, toggle, delete, or export local learned preferences",
    )
    p_pr.add_argument(
        "action",
        choices=("list", "brief", "promote", "journal", "export", "add-note", "toggle", "delete"),
        help="Preference action (list | brief | promote | journal | export | add-note | toggle | delete)",
    )
    p_pr.add_argument("value", nargs="?", default=None, help="Rule/guidance ID (for toggle/delete) or coaching note text (for add-note)")
    p_pr.add_argument("--preset", default=None, help="Filter brief or scope add-note by preset (paper | thesis_a4 | slide_16_9)")
    p_pr.add_argument(
        "--category",
        default="group_house_style",
        choices=("legibility", "visual_hierarchy", "chemical_convention", "chemistry_fix", "layout_balance", "group_house_style"),
    )
    p_pr.add_argument(
        "--scope",
        default="local_lab_preference",
        choices=("this_figure_only", "local_lab_preference", "universal_chemistry_rule"),
    )
    p_pr.add_argument("--min-count", type=int, default=2, help="Minimum support count for promote (default: 2)")
    p_pr.add_argument("--pin", action="store_true", help="Pin promoted rules immediately (min_count=1)")
    p_pr.add_argument("--limit", type=int, default=20, help="Max journal entries to show")
    p_pr.add_argument("-o", "--out", dest="out_path", default=None, help="Output JSONL path for export")
    p_pr.add_argument("--home", default=None, help="Override CHEMSMITH_HOME directory")
    p_pr.add_argument("--json", action="store_true", help="Print JSON output")

    p_ver = sub.add_parser("verify", help="Run Gate 2 geometry/hygiene and optional Gate 1 identity checks on CDXML")
    p_ver.add_argument("cdxml", help="Input .cdxml file path")
    p_ver.add_argument("--smiles", help="Expected SMILES for Gate 1 check")
    p_ver.add_argument("--sugar", help="Expected sugar_spec string for Gate 1 check")
    p_ver.add_argument("--inchikey", help="Expected InChIKey for Gate 1 check")
    p_ver.add_argument("--json", action="store_true")

    p_prv = sub.add_parser("preview", help="Render SVG and/or PNG preview from an existing CDXML file")
    p_prv.add_argument("cdxml", help="Input .cdxml file path")
    p_prv.add_argument("--svg", dest="out_svg", help="Output .svg path")
    p_prv.add_argument("--png", dest="out_png", help="Output .png path")
    p_prv.add_argument("--no-svg", action="store_true")
    p_prv.add_argument("--no-png", action="store_true")
    p_prv.add_argument("--width", type=int, default=None)
    p_prv.add_argument("--json", action="store_true")

    p_nrm = sub.add_parser(
        "normalize",
        help="Normalize an external ChemDraw .cdx or .cdxml file (strip outer frames, unify text/fonts, rescale, crop)",
    )
    p_nrm.add_argument("input", help="Input .cdx or .cdxml file path")
    p_nrm.add_argument("-o", "--out", dest="output_path", default=None, help="Output .cdxml path (default: <stem>_normalized.cdxml)")
    p_nrm.add_argument("--keep-frames", action="store_true", help="Preserve outer slide border frames")
    p_nrm.add_argument("--keep-colors", action="store_true", help="Preserve non-black caption/title text colors")
    p_nrm.add_argument("--monochrome-all", action="store_true", help="Convert all text, bonds, arrows, and non-orbital graphics to black")
    p_nrm.add_argument("--font", dest="font_name", default="Arial", help="Target Latin font family (default: Arial; empty to disable)")
    p_nrm.add_argument("--label-size", type=float, default=None, help="Override atom label font size in pt")
    p_nrm.add_argument("--caption-size", type=float, default=None, help="Override caption/title font size in pt")
    p_nrm.add_argument("--bond-length", type=float, default=None, help="Target bond length in pt for proportional rescaling")
    p_nrm.add_argument("--no-crop", action="store_true", help="Disable tight-crop margin normalization")
    p_nrm.add_argument("--margin", type=float, default=12.0, help="Tight-crop page margin in pt (default: 12.0)")
    p_nrm.add_argument("--cdx", action="store_true", help="Also emit binary .cdx alongside output .cdxml")
    p_nrm.add_argument("--svg", action="store_true", help="Also emit clean-room .svg preview")
    p_nrm.add_argument("--png", action="store_true", help="Also emit clean-room .png preview")
    p_nrm.add_argument("--json", action="store_true", help="Print JSON output")

    p_pks = sub.add_parser("packs", help="List available styles, templates, abbreviations, and loaded packs")
    p_pks.add_argument("--json", action="store_true")

    p_gal = sub.add_parser(
        "gallery",
        help="Show or generate high-resolution Visual Template Gallery PNG sheets with copy-paste one-line calls",
    )
    p_gal.add_argument("-o", "--out-dir", dest="out_dir", default=None, help="Output directory to render gallery PNGs into")
    p_gal.add_argument("--rebuild", action="store_true", help="Force regeneration instead of using built-in cached PNGs")
    p_gal.add_argument("--cdxml", action="store_true", help="Also emit editable .cdxml files alongside PNG sheets")
    p_gal.add_argument("--width", type=int, default=2600, help="Target PNG width in pixels (default: 2600)")
    p_gal.add_argument("--json", action="store_true", help="Print JSON output")

    p_sto = sub.add_parser("stoich", help="Compute deterministic RDKit stoichiometry and reaction yields")
    grp_sto = p_sto.add_mutually_exclusive_group(required=True)
    grp_sto.add_argument("--input", dest="input_file", help="Path to JSON file with stoichiometry entries")
    grp_sto.add_argument("--json-input", dest="json_input", help="Inline JSON string of entries or {entries, scale_mmol}")
    p_sto.add_argument("--scale-mmol", type=float, default=None, help="Override target limiting scale in mmol")
    p_sto.add_argument("--json", action="store_true", help="Print JSON output")

    p_inv = sub.add_parser("inventory", help="Manage and query local lab reagent inventory (X-MOL .xls/.xlsx/.csv)")
    p_inv.add_argument("inv_action", choices=("status", "import", "search", "check", "clear"), help="Action: status | import | search | check | clear")
    p_inv.add_argument("inv_args", nargs="*", help="File path (for import), query (for search), or reagent names/CAS (for check)")
    p_inv.add_argument("--mode", choices=("replace", "merge"), default="replace", help="Import mode: replace (default) or merge")
    p_inv.add_argument("--cas", dest="inv_cas", default=None, help="Exact CAS number filter")
    p_inv.add_argument("--location", dest="inv_loc", default=None, help="Cabinet/location filter")
    p_inv.add_argument("--in-stock", dest="inv_instock", action="store_true", help="Only return in-stock bottles")
    p_inv.add_argument("--limit", dest="inv_limit", type=int, default=12, help="Max results (default: 12)")
    p_inv.add_argument("--flat", dest="inv_flat", action="store_true", help="List each bottle separately instead of grouping by CAS")
    p_inv.add_argument("--doc", dest="inv_doc", default=None, help="Optional .csmith.json canvas path for `check`")
    p_inv.add_argument("--annotate", dest="inv_annotate", action="store_true", help="Write matched CAS & location onto canvas molecule metadata")
    p_inv.add_argument("--home", dest="inv_home", default=None, help="Optional ChemSmith home directory")
    p_inv.add_argument("--json", action="store_true", help="Print JSON output")

    p_mcp = sub.add_parser("mcp", help="Run stdio MCP server or self-test")
    p_mcp.add_argument("--selftest", action="store_true", help="Run non-interactive self-test of MCP tools and UI app")

    p_int = sub.add_parser("integrate", help="Register/unregister ChemSmith MCP & Skills into local AI hosts (DSH / Antigravity / Claude / Codex)")
    int_grp = p_int.add_mutually_exclusive_group(required=False)
    int_grp.add_argument("--install", action="store_true", help="Register ChemSmith MCP & Skills into detected local AI hosts")
    int_grp.add_argument("--uninstall", action="store_true", help="Remove installer-managed ChemSmith registrations from local AI hosts")
    int_grp.add_argument("--status", action="store_true", help="Inspect current registration status across local AI hosts")
    p_int.add_argument("--app-dir", dest="app_dir", default=None, help="Explicit ChemSmith installation directory")
    p_int.add_argument("--json", action="store_true", help="Print machine-readable JSON output")

    p_rpc = sub.add_parser("app-rpc", help="Thin-shell JSON bridge for DSH and third-party host shells")
    p_rpc.add_argument("--json", dest="rpc_json", default=None, help="JSON payload string (reads stdin if omitted)")

    p_som = sub.add_parser("som", help="Render Chem-SoM numbered visual magnifier PNG + anchor table for a molecule or full canvas")
    p_som.add_argument("mol_name", nargs="?", default=None, help="Molecule name (omit for full-canvas SoM overview)")
    p_som.add_argument("--doc", dest="som_doc", default=None, help="Target .csmith.json/.cdx/.cdxml path")
    p_som.add_argument("-o", "--out", dest="som_out", default=None, help="Optional output PNG path")
    p_som.add_argument("--bonds", action="store_true", help="Also tag bond midpoints (b1, b2...)")
    p_som.add_argument("--width", type=int, default=960)

    p_gst = sub.add_parser("gesture", help="Execute unified pure-core gesture/surgical/physics/proposal JSON (arg, file, or stdin)")
    p_gst.add_argument("source", nargs="?", default="-", help="JSON string, JSON file path, or '-' for stdin")
    p_gst.add_argument("--doc", dest="gst_doc", default=None, help="Target .csmith.json path")
    p_gst.add_argument("--preset", default="paper")
    p_gst.add_argument("--home", default=None)

    p_bk = sub.add_parser("book", help="Folder-as-Book operations: bind-style | apply-style | scan | replace | audit | frames")
    p_bk.add_argument("action", choices=("bind-style", "apply-style", "scan", "replace", "audit", "frames"))
    p_bk.add_argument("args", nargs="*", help="Action parameters (e.g. sample file, query, old new)")
    p_bk.add_argument("--dir", dest="book_dir", default=".", help="Book folder path")
    p_bk.add_argument("--doc", dest="book_doc", default=None, help="Target .csmith.json for apply-style/frames")
    p_bk.add_argument("--reset", action="store_true", help="Reset local style overrides on apply-style")

    p_vt = sub.add_parser("vault", help="Open personal Asset Vault (images/cutouts/SVG/CDX/molecules): list | add | import | place | rename | delete")
    p_vt.add_argument("action", choices=("list", "add", "import", "place", "rename", "delete"))
    p_vt.add_argument("args", nargs="*")
    p_vt.add_argument("--query", default="")
    p_vt.add_argument("--alias", default=None)
    p_vt.add_argument("--category", default="自定义素材")
    p_vt.add_argument("--tags", default="")
    p_vt.add_argument("--transparent", action="store_true", help="Knock out pure white background when adding image")
    p_vt.add_argument("--doc", dest="vt_doc", default=None, help="Target .csmith.json path for `vault place`")
    p_vt.add_argument("--width", type=float, default=None, help="Placed asset width in BL")
    p_vt.add_argument("--home", default=None)

    p_of = sub.add_parser("office", help="Office/Publication bridge: extract | pptx | docx | pub | stoich | ea | safe-crop")
    p_of.add_argument("action", choices=("extract", "pptx", "docx", "pub", "stoich", "ea", "safe-crop"))
    p_of.add_argument("target", nargs="?", default=None, help="Input file, molecule name, or SMILES")
    p_of.add_argument("--doc", dest="off_doc", default=None, help="Target .csmith.json path")
    p_of.add_argument("-o", "--out", dest="off_out", default=None, help="Output file/base path")
    p_of.add_argument("--formats", default="tiff,pdf,eps", help="Publication formats for 'pub'")
    p_of.add_argument("--dpi", type=int, default=600)
    p_of.add_argument("--scale-mmol", dest="scale_mmol", type=float, default=0.5)

    p_disc = sub.add_parser(
        "discover",
        help="Zero-manual self-describing capability search (returns compact copy-pasteable JSON recipes)",
    )
    p_disc.add_argument("query", nargs="*", help="Natural Chinese/English intent keywords (e.g. '电池', 'polymer', '缩写', '当量')")
    p_disc.add_argument("--domain", default="", help="Optional domain filter")
    p_disc.add_argument("--limit", type=int, default=8)
    p_disc.add_argument("--home", default=None)

    p_live = sub.add_parser(
        "live",
        help="Live truth-projection commands on .csmith.json (open/import/move/layout/edit/link/inspect/export)",
    )
    p_live.add_argument("--doc", dest="live_doc", default=None, help="Explicit .csmith.json path (defaults to active session pointer)")
    p_live.add_argument("--state", dest="state_file", default=None, help="Optional session pointer file (default: .chemsmith_live.json)")
    p_live.add_argument("--no-sight", dest="no_sight", action="store_true", help="Do not auto-refresh sibling _sight.png after edits")
    live_sub = p_live.add_subparsers(dest="live_cmd", required=True)

    pl_open = live_sub.add_parser("open", help="Bind an existing or new .csmith.json canvas as active live truth")
    pl_open.add_argument("doc_path", help="Path to .csmith.json")
    pl_open.add_argument("--preset", default="paper", help="Preset when creating a new canvas (paper|thesis|slide|acs|nature)")

    pl_imp = live_sub.add_parser("import", help="Import live items from another .csmith.json canvas")
    pl_imp.add_argument("source", help="Source .csmith.json file")
    pl_imp.add_argument("items", nargs="*", help="Item names/IDs/tags to import (omit for all)")
    pl_imp.add_argument("--right-of", dest="right_of", default=None)
    pl_imp.add_argument("--left-of", dest="left_of", default=None)
    pl_imp.add_argument("--below", dest="below", default=None)
    pl_imp.add_argument("--above", dest="above", default=None)
    pl_imp.add_argument("--gap", dest="gap", type=float, default=None, help="Gap in BL")
    pl_imp.add_argument("--align", default="center")
    pl_imp.add_argument("--name", dest="alias", default=None)

    pl_mv = live_sub.add_parser("move", help="Move an item/group OR molecule atoms ('mol:C2,C3') by (dx, dy) in BL")
    pl_mv.add_argument("target", help="Item name/ID or 'mol_name:C2,C3'")
    pl_mv.add_argument("dx", type=float, help="Horizontal shift in BL")
    pl_mv.add_argument("dy", type=float, help="Vertical shift in BL")

    pl_lay = live_sub.add_parser("layout", help="Refit a box, compactly pack items, snap to anchor, or align items")
    pl_lay.add_argument("targets", nargs="+", help="One or more item names/IDs (or comma-separated)")
    pl_lay.add_argument("--refit", action="store_true", help="Refit container box around its live contents")
    pl_lay.add_argument("--pad", type=float, default=None, help="Padding in BL for --refit")
    pl_lay.add_argument("--include", default=None, help="Comma-separated extra items to include on --refit")
    pl_lay.add_argument("--pack", choices=("x", "y"), default=None, help="Compactly pack targets along x or y")
    pl_lay.add_argument("--align", default=None, help="Alignment mode (ring_y|cy|top|bottom|left|right|cx|right_of|left_of|below|above)")
    pl_lay.add_argument("--to", default=None, help="Anchor item name/ID for snap alignment")
    pl_lay.add_argument("--gap", type=float, default=None, help="Gap in BL for --pack or --to")

    pl_ed = live_sub.add_parser("edit", help="Edit text/conditions/color/dim/arc bend/subtree swing or remove an item")
    pl_ed.add_argument("target", help="Target item name or ID")
    pl_ed.add_argument("--text", default=None)
    pl_ed.add_argument("--above", default=None)
    pl_ed.add_argument("--below", default=None)
    pl_ed.add_argument("--color", default=None)
    pl_ed.add_argument("--dim", action="store_true")
    pl_ed.add_argument("--size", type=float, default=None, help="Font size in pt for text or arrow labels")
    pl_ed.add_argument("--rotate", type=float, default=None, help="Rotate molecule in degrees")
    pl_ed.add_argument("--bend", type=float, default=None, help="Arc bend in BL")
    pl_ed.add_argument("--flip", action="store_true", help="Flip arc bend side or substituent subtree")
    pl_ed.add_argument("--dashed", action="store_true")
    pl_ed.add_argument("--solid", action="store_true")
    pl_ed.add_argument("--site", default=None, help="Molecule site for substituent swing")
    pl_ed.add_argument("--swing", type=float, default=None, help="Rotation angle in degrees for --site")
    pl_ed.add_argument("--auto", action="store_true", help="Auto-resolve steric clash for --site")
    pl_ed.add_argument("--remove", action="store_true", help="Remove target item from canvas")

    pl_lk = live_sub.add_parser("link", help="Add an atom-level arc (noe/hbond/coord/curly) or freehand BL curve")
    pl_lk.add_argument("src", nargs="?", default=None, help="Source endpoint ('mol:site' or 'x,y' in BL)")
    pl_lk.add_argument("dst", nargs="?", default=None, help="Target endpoint ('mol:site' or 'x,y' in BL)")
    pl_lk.add_argument("--kind", default="noe", choices=("noe", "hbond", "coord", "curly", "curve"))
    pl_lk.add_argument("--waypoints", default=None, help="Semicolon-separated BL points for curve, e.g. '0,0;1.5,0.8;3,0'")
    pl_lk.add_argument("--bend", type=float, default=None, help="Explicit bend in BL (omit for auto obstacle routing)")
    pl_lk.add_argument("--color", default=None)
    pl_lk.add_argument("--label", default=None)
    pl_lk.add_argument("--dashed", action="store_true")
    pl_lk.add_argument("--solid", action="store_true")
    pl_lk.add_argument("--name", default=None)

    pl_ins = live_sub.add_parser("inspect", help="Inspect live items, structured conflicts, and project Sight Overlay PNG")
    pl_ins.add_argument("-o", "--out", dest="out_png", default=None, help="Output sight PNG path")
    pl_ins.add_argument("--sites", action="store_true", help="Annotate semantic atom site labels")
    pl_ins.add_argument("--no-sight", dest="inspect_no_sight", action="store_true", help="Skip PNG generation")
    pl_ins.add_argument("--width", type=int, default=1800)

    pl_ex = live_sub.add_parser("export", help="Project live truth into .csmith.json, .cdx, .cdxml, .png, .svg, _sight.png")
    pl_ex.add_argument("out_base", help="Output base path or .cdxml path")
    pl_ex.add_argument("--formats", default="json,cdx,cdxml,png,sight", help="Comma-separated formats (json,cdx,cdxml,png,svg,sight)")
    pl_ex.add_argument("--width", type=int, default=2400)

    args = parser.parse_args(raw_argv)

    if args.cmd is None or args.cmd == "guide":
        from .live import get_guide_text

        print(get_guide_text(include_local_prefs=True))
        return 0

    if args.cmd == "onboard":
        from .assistant_hub import get_ai_onboarding_playbook

        print(get_ai_onboarding_playbook())
        return 0

    if args.cmd == "adapter-kit":
        from .shell_hub import build_shell_adapter_kit

        kit = build_shell_adapter_kit(doc_path=getattr(args, "ak_doc", None))
        if getattr(args, "json", False):
            print(json.dumps(kit, ensure_ascii=False, indent=2))
        else:
            print(kit["markdown"], end="")
        return 0

    if args.cmd == "help":
        from .live import get_help_topic

        try:
            print(get_help_topic(args.topic))
            return 0
        except Exception as exc:
            _print_result({"ok": False, "error": str(exc)}, True)
            return 1

    if args.cmd == "do":
        from .live import run_action_script

        state_p = Path(args.state_file) if args.state_file else Path(".chemsmith_live.json")
        if args.inline_cmd is not None:
            raw_actions = str(args.inline_cmd).replace(" ;; ", "\n").replace(";;", "\n")
        elif args.source == "-":
            raw_actions = sys.stdin.read()
        else:
            sp_file = Path(args.source).expanduser().resolve()
            if not sp_file.is_file():
                _print_result({"ok": False, "error": f"Action file not found: {sp_file}"}, True)
                return 1
            raw_actions = sp_file.read_text(encoding="utf-8-sig")

        doc_p: Optional[Path] = Path(args.do_doc).resolve() if args.do_doc else None
        if doc_p is None and state_p.is_file():
            try:
                sd = json.loads(state_p.read_text(encoding="utf-8"))
                if sd.get("doc"):
                    doc_p = Path(sd["doc"])
            except Exception:
                pass
        if doc_p is None:
            try:
                from .desktop_ipc import get_running_desktop_doc

                doc_p = get_running_desktop_doc()
            except Exception:
                pass

        res = run_action_script(
            raw_actions,
            doc_path=doc_p,
            use_local_prefs=not bool(args.no_prefs),
        )
        if not res.get("ok"):
            _print_result(res, True)
            return 1

        cv_fin = res["canvas"]
        exp_res = res.get("export")
        if exp_res is None and args.out_base:
            fmts = ["json", "cdx", "cdxml", "png"]
            if not args.no_sight:
                fmts.append("sight")
            exp_res = cv_fin.export(args.out_base, formats=fmts)
        final_doc = (exp_res.get("doc") if isinstance(exp_res, dict) else None) or res.get("doc")
        if final_doc:
            dp_res = str(Path(final_doc).resolve())
            state_p.write_text(json.dumps({"doc": dp_res}, ensure_ascii=False, indent=2), encoding="utf-8")
            final_doc = dp_res

        out_payload: Dict[str, Any] = {
            "ok": True,
            "actions_run": res.get("actions_run", 0),
            "doc": final_doc,
            "conflict_count": res.get("conflict_count", 0),
            "conflicts": res.get("conflicts", []),
        }
        if isinstance(exp_res, dict):
            for k in ("cdx", "cdxml", "png", "svg", "sight_png"):
                if exp_res.get(k):
                    out_payload[k] = exp_res[k]
            if exp_res.get("gate2") and not exp_res["gate2"].get("ok"):
                out_payload["gate2_errors"] = exp_res["gate2"].get("errors", [])
        elif final_doc and not args.no_sight:
            dp_p = Path(final_doc)
            stem = dp_p.name[: -len(".csmith.json")] if dp_p.name.endswith(".csmith.json") else dp_p.stem
            sg_p = dp_p.with_name(f"{stem}_sight.png")
            sg_info = cv_fin.inspect(sight=sg_p)
            out_payload["sight_png"] = sg_info.get("sight_png")
        _print_result(out_payload, True)
        return 0

    if args.cmd == "studio":
        from .studio import launch_studio_background, serve_studio

        state_p = Path(args.state_file) if args.state_file else Path(".chemsmith_live.json")
        dp: Optional[Path] = Path(args.doc_path) if args.doc_path else None
        if dp is None and state_p.is_file():
            try:
                sd = json.loads(state_p.read_text(encoding="utf-8"))
                if sd.get("doc"):
                    dp = Path(sd["doc"])
            except Exception:
                pass
        if dp is None:
            dp = Path("canvas.csmith.json").resolve()
        if args.background:
            res_bg = launch_studio_background(
                dp,
                port=int(args.port),
                open_browser=not bool(args.no_browser),
                preset=args.preset,
            )
            _print_result(res_bg, True)
            return 0 if res_bg.get("ok") else 1
        serve_studio(dp, port=int(args.port), open_browser=not bool(args.no_browser), preset=args.preset)
        return 0

    if args.cmd == "analyze":
        from .live import Canvas as LiveCanvas, Mol as LiveMol

        state_p = Path(args.state_file) if args.state_file else Path(".chemsmith_live.json")
        dp_an: Optional[Path] = Path(args.analyze_doc).resolve() if args.analyze_doc else None
        if dp_an is None and state_p.is_file():
            try:
                sd = json.loads(state_p.read_text(encoding="utf-8"))
                if sd.get("doc"):
                    dp_an = Path(sd["doc"])
            except Exception:
                pass
        wb_mol = None
        if dp_an is not None and dp_an.is_file():
            try:
                cv_an = LiveCanvas.open(dp_an, use_local_prefs=False)
                it_an = cv_an._wb.resolve(args.target)._item
                if getattr(it_an, "kind", "") == "mol":
                    wb_mol = it_an.mol
            except Exception:
                wb_mol = None
        try:
            if wb_mol is None:
                wb_mol = LiveMol(args.target)._wb
            res_an = wb_mol.analyze()
            res_an["target"] = args.target
            _print_result(res_an, True)
            return 0 if res_an.get("ok") else 1
        except Exception as exc:
            _print_result({"ok": False, "target": args.target, "error": str(exc)}, True)
            return 1

    if args.cmd == "inbox":
        from .assistant_hub import add_inbox_task, delete_inbox_task, list_inbox_tasks, resolve_inbox_task

        try:
            if args.action == "list":
                tasks = list_inbox_tasks(status=None if args.show_all else "open", home=args.home)
                _print_result({"ok": True, "count": len(tasks), "tasks": tasks}, True)
                return 0
            if args.action == "add":
                if not args.value:
                    raise ValueError("cs inbox add requires an instruction string.")
                item = add_inbox_task(
                    args.value,
                    kind=args.kind,
                    title=args.title,
                    doc_path=args.inbox_doc,
                    image_path=args.inbox_image,
                    home=args.home,
                )
                _print_result({"ok": True, "task": item}, True)
                return 0
            if args.action == "done":
                if not args.value:
                    raise ValueError("cs inbox done requires a task ID (e.g. t1).")
                item = resolve_inbox_task(args.value, reply=args.reply, home=args.home)
                _print_result({"ok": True, "task": item}, True)
                return 0
            if args.action == "delete":
                if not args.value:
                    raise ValueError("cs inbox delete requires a task ID (e.g. t1).")
                ok_d = delete_inbox_task(args.value, home=args.home)
                _print_result({"ok": ok_d, "deleted": args.value}, True)
                return 0 if ok_d else 1
        except Exception as exc:
            _print_result({"ok": False, "error": str(exc)}, True)
            return 1

    if args.cmd == "discover":
        from .discover import discover_capabilities

        q_str = " ".join(args.query or ()).strip()
        res = discover_capabilities(query=q_str, domain=str(args.domain or ""), limit=int(args.limit), home=args.home)
        _print_result(res, True)
        return 0

    if args.cmd == "assistant":
        from .assistant_hub import clear_assistant_slot, load_assistant_slot, save_assistant_slot

        try:
            if args.action == "show":
                _print_result({"ok": True, "assistant": load_assistant_slot(home=args.home)}, True)
                return 0
            if args.action == "clear":
                ok_c = clear_assistant_slot(home=args.home)
                _print_result({"ok": True, "cleared": ok_c}, True)
                return 0
            if args.action == "set":
                if args.asst_cmd:
                    slot = save_assistant_slot("command", args.asst_cmd, name=args.asst_name, home=args.home)
                elif args.asst_app:
                    slot = save_assistant_slot("app", args.asst_app, name=args.asst_name, home=args.home)
                elif args.asst_url:
                    slot = save_assistant_slot("url", args.asst_url, name=args.asst_name, home=args.home)
                else:
                    raise ValueError("cs assistant set requires one of --cmd, --app, or --url.")
                _print_result({"ok": True, "assistant": slot}, True)
                return 0
        except Exception as exc:
            _print_result({"ok": False, "error": str(exc)}, True)
            return 1

    if args.cmd == "review":
        from .live import Canvas as LiveCanvas
        from .workbench.journal import record_coaching_note

        state_p = Path(args.state_file) if args.state_file else Path(".chemsmith_live.json")
        dp_rv: Optional[Path] = Path(args.review_doc).resolve() if args.review_doc else None
        if dp_rv is None and state_p.is_file():
            try:
                sd = json.loads(state_p.read_text(encoding="utf-8"))
                if sd.get("doc"):
                    dp_rv = Path(sd["doc"])
            except Exception:
                pass
        if dp_rv is None or not dp_rv.is_file():
            _print_result({"ok": False, "error": "No active live .csmith.json document found. Pass --doc <file>."}, True)
            return 1
        try:
            cv_rv = LiveCanvas.open(dp_rv, use_local_prefs=False)
            if args.action == "list":
                notes = cv_rv._wb.list_review_notes(status=None if args.show_all else "open")
                _print_result({"ok": True, "doc": str(dp_rv), "count": len(notes), "notes": notes}, True)
                return 0
            if args.action == "add":
                if not args.value:
                    raise ValueError("cs review add requires an instruction string.")
                bb_vals = [float(v.strip()) for v in str(args.bbox).split(",")] if args.bbox else None
                entry = cv_rv._wb.add_review_note(
                    args.value,
                    target=args.target,
                    bbox_bl=bb_vals,
                    category=args.category,
                    scope=args.scope,
                )
                cv_rv._wb.save_doc(dp_rv, doc_id=cv_rv._wb.doc_id or dp_rv.stem.replace(".csmith", ""))
                learned = None
                if args.learn:
                    learned = record_coaching_note(
                        args.value,
                        categories=(args.category,),
                        scope="local_lab_preference" if args.scope == "this_figure_only" else args.scope,
                        preset=cv_rv._wb.preset,
                        target=args.target,
                        bbox_bl=entry.get("bbox_bl"),
                        doc_id=cv_rv._wb.doc_id,
                        home=args.home,
                    )
                _print_result({"ok": True, "doc": str(dp_rv), "note": entry, "learned": learned}, True)
                return 0
            if args.action == "resolve":
                if not args.value:
                    raise ValueError("cs review resolve requires a note ID (e.g. n1).")
                from .studio import push_live_step_if_running

                entry = cv_rv._wb.resolve_review_note(args.value, resolution=args.reply)
                cv_rv._wb.save_doc(dp_rv, doc_id=cv_rv._wb.doc_id or dp_rv.stem.replace(".csmith", ""))
                push_live_step_if_running(
                    cv_rv._wb,
                    f"已按红笔 #{entry['id']} 修改完成",
                    target_bbox_bl=entry.get("bbox_bl"),
                    doc_path=dp_rv,
                )
                learned = None
                if args.learn or entry.get("scope") in ("local_lab_preference", "universal_chemistry_rule"):
                    learned = record_coaching_note(
                        str(entry.get("instruction") or ""),
                        categories=(str(entry.get("category") or "layout_balance"),),
                        scope="local_lab_preference" if entry.get("scope") == "this_figure_only" else str(entry.get("scope")),
                        preset=cv_rv._wb.preset,
                        target=entry.get("target"),
                        bbox_bl=entry.get("bbox_bl"),
                        doc_id=cv_rv._wb.doc_id,
                        home=args.home,
                    )
                _print_result({"ok": True, "doc": str(dp_rv), "note": entry, "learned": learned}, True)
                return 0
            if args.action == "delete":
                if not args.value:
                    raise ValueError("cs review delete requires a note ID (e.g. n1).")
                ok_del = cv_rv._wb.delete_review_note(args.value)
                cv_rv._wb.save_doc(dp_rv, doc_id=cv_rv._wb.doc_id or dp_rv.stem.replace(".csmith", ""))
                _print_result({"ok": ok_del, "doc": str(dp_rv), "deleted": args.value}, True)
                return 0 if ok_del else 1
        except Exception as exc:
            _print_result({"ok": False, "error": str(exc)}, True)
            return 1

    if args.cmd == "copy":
        from .clipboard import copy_to_clipboard

        state_p = Path(args.state_file) if args.state_file else Path(".chemsmith_live.json")
        src_p: Optional[Path] = Path(args.source) if args.source else None
        if src_p is None and state_p.is_file():
            try:
                sd = json.loads(state_p.read_text(encoding="utf-8"))
                if sd.get("doc"):
                    src_p = Path(sd["doc"])
            except Exception:
                pass
        if src_p is None:
            _print_result({"ok": False, "error": "No source file or active live canvas to copy."}, True)
            return 1
        res = copy_to_clipboard(src_p, include_png=not bool(args.no_png), width_px=int(args.width))
        _print_result(res, True)
        return 0 if res.get("ok") else 1

    if args.cmd == "paste":
        import tempfile
        from .clipboard import read_cdx_from_clipboard
        from .live import Canvas as LiveCanvas

        state_p = Path(args.state_file) if args.state_file else Path(".chemsmith_live.json")
        dp = Path(args.paste_doc) if args.paste_doc else None
        if dp is None and state_p.is_file():
            try:
                sd = json.loads(state_p.read_text(encoding="utf-8"))
                if sd.get("doc"):
                    dp = Path(sd["doc"])
            except Exception:
                pass
        if dp is None:
            _print_result({"ok": False, "error": "No target .csmith.json or active live canvas for paste."}, True)
            return 1
        clip = read_cdx_from_clipboard()
        if not clip.get("ok"):
            _print_result(clip, True)
            return 1
        cv = LiveCanvas.open(dp, use_local_prefs=False) if dp.is_file() else LiveCanvas("paper", use_local_prefs=False)
        with tempfile.TemporaryDirectory() as td:
            tmp_xml = Path(td) / "clip_in.cdxml"
            tmp_xml.write_text(str(clip["cdxml"]), encoding="utf-8")
            cv.import_from(tmp_xml, right_of=args.right_of, below=args.below, name=args.alias)
        cv._wb.save_doc(dp, doc_id=cv._wb.doc_id or dp.stem.replace(".csmith", ""))
        info = cv.inspect()
        _print_result({"ok": True, "doc": str(dp), "pasted_format": clip.get("format"), "item_count": info["item_count"]}, True)
        return 0

    if args.cmd == "catalog":
        from .live import get_catalog

        try:
            cat = get_catalog(args.section)
        except Exception as exc:
            _print_result({"ok": False, "error": str(exc)}, True)
            return 1
        if args.json:
            print(json.dumps(cat, ensure_ascii=False, indent=2))
        else:
            for k, v in cat.items():
                if isinstance(v, dict):
                    print(f"[{k}]")
                    for sk, sv in v.items():
                        print(f"  {sk}: {sv}")
                else:
                    print(f"[{k}] {', '.join(str(x) for x in v)}")
        return 0

    if args.cmd == "run":
        from . import live as live_mod

        script_path = Path(args.script).expanduser().resolve()
        if not script_path.is_file():
            _print_result({"ok": False, "error": f"Script not found: {script_path}"}, True)
            return 1

        state_p = Path(args.state_file) if args.state_file else Path(".chemsmith_live.json")
        exports: List[Dict[str, Any]] = []
        created: List[live_mod.Canvas] = []

        class _TrackedCanvas(live_mod.Canvas):
            def __init__(self, *c_args: Any, **c_kwargs: Any) -> None:
                super().__init__(*c_args, **c_kwargs)
                created.append(self)

            def export(self, *e_args: Any, **e_kwargs: Any) -> Dict[str, Any]:
                res_e = super().export(*e_args, **e_kwargs)
                exports.append(res_e)
                return res_e

        ns: Dict[str, Any] = {
            "__name__": "__main__",
            "__file__": str(script_path),
            "Canvas": _TrackedCanvas,
            "Mol": live_mod.Mol,
            "Path": Path,
        }
        try:
            code = compile(script_path.read_text(encoding="utf-8"), str(script_path), "exec")
            exec(code, ns)
        except Exception as exc:
            _print_result({"ok": False, "script": str(script_path), "error": f"{type(exc).__name__}: {exc}"}, True)
            return 1

        if not exports and created:
            target_cv = created[-1]
            out_base = Path(args.out_base) if args.out_base else script_path.with_suffix("")
            fmts = ["json", "cdx", "cdxml", "png"]
            if not args.no_sight:
                fmts.append("sight")
            exports.append(target_cv.export(out_base, formats=fmts, width_px=int(args.width)))

        if not exports:
            _print_result({"ok": True, "script": str(script_path), "note": "Script finished with no Canvas exported."}, True)
            return 0

        last = dict(exports[-1])
        doc_p = last.get("doc")
        if doc_p:
            dp_resolved = str(Path(doc_p).resolve())
            state_p.write_text(json.dumps({"doc": dp_resolved}, ensure_ascii=False, indent=2), encoding="utf-8")
            last["active_live_doc"] = dp_resolved
        summary = {
            "ok": bool(last.get("ok", True)),
            "script": str(script_path),
            "doc": last.get("doc"),
            "cdx": last.get("cdx"),
            "cdxml": last.get("cdxml"),
            "png": last.get("png"),
            "sight_png": last.get("sight_png"),
            "conflict_count": last.get("conflict_count", 0),
            "conflicts": last.get("conflicts", []),
        }
        if last.get("gate2") and not last["gate2"].get("ok"):
            summary["gate2_errors"] = last["gate2"].get("errors", [])
        _print_result(summary, True)
        return 0 if summary["ok"] else 1

    if args.cmd == "render":
        res = render_recipe(
            Path(args.recipe),
            out_cdxml=args.out_cdxml,
            emit_svg=not args.no_svg,
            emit_png=not args.no_png,
            emit_cdx=bool(args.cdx),
            width_px=args.width,
        )
        _print_result(res, args.json)
        return 0 if res.get("ok") else 1

    if args.cmd == "draw":
        ir = compile_sugar_spec({"sugar": args.sugar}) if args.sugar else ir_from_smiles(args.smiles)
        res = draw_from_ir(
            ir,
            out_cdxml=args.out_cdxml,
            intent=DisplayIntent(style_pack=args.style),
            emit_svg=not args.no_svg,
            emit_png=not args.no_png,
            emit_cdx=bool(args.cdx),
        )
        _print_result(res, args.json)
        return 0 if res.get("ok") else 1

    if args.cmd == "workbench":
        from .workbench.ops import run_workbench_ops

        try:
            raw_text = Path(args.ops_file).expanduser().read_text(encoding="utf-8")
            payload = json.loads(raw_text)
            if isinstance(payload, list):
                spec_dict: Dict[str, Any] = {"ops": payload}
            elif isinstance(payload, dict):
                spec_dict = dict(payload)
            else:
                raise ValueError("Workbench JSON file must contain an object or an 'ops' list.")

            if args.preset is not None:
                spec_dict["preset"] = args.preset
                cv_cfg = dict(spec_dict.get("canvas") or {})
                cv_cfg["preset"] = args.preset
                spec_dict["canvas"] = cv_cfg
            if args.frame_width_pt is not None:
                spec_dict["frame_width_pt"] = float(args.frame_width_pt)
            if args.no_white_frame:
                spec_dict["white_frame"] = False

            wb_kwargs: Dict[str, Any] = {
                "emit_cdx": not args.no_cdx,
                "emit_png": not args.no_png,
                "emit_svg": bool(args.svg),
                "emit_doc": bool(args.emit_doc) if args.emit_doc else None,
                "load_doc": args.load_doc,
                "use_local_prefs": False if args.no_local_prefs else None,
            }
            if args.width is not None:
                wb_kwargs["width_px"] = int(args.width)

            sig_params = inspect.signature(run_workbench_ops).parameters
            if "preset" in sig_params and args.preset is not None:
                wb_kwargs["preset"] = args.preset
            if "frame_width_pt" in sig_params and args.frame_width_pt is not None:
                wb_kwargs["frame_width_pt"] = float(args.frame_width_pt)
            if "white_frame" in sig_params and args.no_white_frame:
                wb_kwargs["white_frame"] = False

            res = run_workbench_ops(
                spec_dict,
                out_cdxml=args.out_cdxml,
                **wb_kwargs,
            )
        except Exception as exc:
            _print_result({"ok": False, "error": str(exc)}, True)
            return 1
        _print_result(res, True)
        return 0 if res.get("ok") else 1

    if args.cmd == "feedback":
        from .workbench.journal import diff_docs, record_edit_feedback

        try:
            if args.diff_only:
                diffs = diff_docs(args.before, args.after)
                _print_result({"ok": True, "diff_count": len(diffs), "diffs": diffs}, True)
                return 0
            res = record_edit_feedback(
                before_doc=args.before,
                after_doc=args.after,
                rationale={"categories": list(args.categories or []), "note": str(args.note or "")},
                scope=args.scope,
                actor=args.actor,
                doc_id=args.doc_id,
                intent=args.intent,
                home=args.home,
                save_trajectory=bool(args.save_trajectory),
                auto_promote=bool(args.promote or args.pin),
                promote_min_count=1 if args.pin else 2,
                pin_promoted=bool(args.pin),
            )
        except Exception as exc:
            _print_result({"ok": False, "error": str(exc)}, True)
            return 1
        _print_result(res, True)
        return 0 if res.get("ok") else 1

    if args.cmd == "prefs":
        from .workbench.journal import export_anonymized_corpus, load_journal, record_coaching_note
        from .workbench.prefs import (
            delete_preference_item,
            format_preference_brief,
            load_preferences,
            promote_preferences_from_journal,
            toggle_preference_item,
        )

        try:
            if args.action == "list":
                prefs = load_preferences(home=args.home)
                _print_result({"ok": True, "preferences": prefs}, True)
                return 0
            if args.action == "brief":
                brief = format_preference_brief(preset=args.preset, home=args.home)
                if args.json:
                    _print_result({"ok": True, "preset": args.preset, "brief": brief}, True)
                else:
                    print(brief)
                return 0
            if args.action == "promote":
                res = promote_preferences_from_journal(
                    home=args.home,
                    min_count=int(args.min_count),
                    pin=bool(args.pin),
                )
                _print_result(res, True)
                return 0 if res.get("ok") else 1
            if args.action == "add-note":
                if not args.value:
                    raise ValueError("prefs add-note requires a coaching note string.")
                res = record_coaching_note(
                    args.value,
                    categories=(args.category,),
                    scope=args.scope,
                    preset=args.preset or "*",
                    home=args.home,
                    auto_promote=True,
                    pin=True,
                )
                _print_result(res, True)
                return 0 if res.get("ok") else 1
            if args.action == "toggle":
                if not args.value:
                    raise ValueError("prefs toggle requires a rule_id or guidance id.")
                res = toggle_preference_item(args.value, home=args.home)
                _print_result(res, True)
                return 0 if res.get("ok") else 1
            if args.action == "delete":
                if not args.value:
                    raise ValueError("prefs delete requires a rule_id or guidance id.")
                res = delete_preference_item(args.value, home=args.home)
                _print_result(res, True)
                return 0 if res.get("ok") else 1
            if args.action == "journal":
                entries = load_journal(home=args.home, limit=int(args.limit))
                _print_result({"ok": True, "count": len(entries), "events": entries}, True)
                return 0
            if args.action == "export":
                if not args.out_path:
                    raise ValueError("prefs export requires -o/--out <file.jsonl>.")
                res = export_anonymized_corpus(args.out_path, home=args.home)
                _print_result(res, True)
                return 0 if res.get("ok") else 1
        except Exception as exc:
            _print_result({"ok": False, "error": str(exc)}, True)
            return 1

    if args.cmd == "verify":
        res = verify_file(
            args.cdxml,
            expected_smiles=args.smiles,
            expected_sugar_spec={"sugar": args.sugar} if args.sugar else None,
            expected_inchikey=args.inchikey,
        )
        _print_result(res, args.json)
        return 0 if res.get("ok") else 1

    if args.cmd == "preview":
        res = preview_file(
            args.cdxml,
            out_svg=args.out_svg,
            out_png=args.out_png,
            emit_svg=not args.no_svg,
            emit_png=not args.no_png,
            width_px=args.width,
        )
        _print_result(res, args.json)
        return 0 if res.get("ok") else 1

    if args.cmd == "normalize":
        in_p = Path(args.input)
        out_p = Path(args.output_path) if args.output_path else in_p.with_name(f"{in_p.stem}_normalized.cdxml")
        font_val = (args.font_name or "").strip() or None
        res = normalize_external_cdxml(
            in_p,
            out_p,
            strip_outer_frames=not args.keep_frames,
            monochrome_text=not args.keep_colors,
            monochrome_all=bool(args.monochrome_all),
            font_name=font_val,
            label_size=args.label_size,
            caption_size=args.caption_size,
            target_bond_length=args.bond_length,
            tight_crop=not args.no_crop,
            margin_pt=float(args.margin),
            write_cdx=bool(args.cdx),
            write_svg=bool(args.svg),
            write_png=bool(args.png),
        )
        if args.json:
            print(json.dumps({k: v for k, v in res.items() if k != "cdxml_text"}, ensure_ascii=False, indent=2))
        elif res.get("ok"):
            outs = res.get("outputs") or {}
            parts = ["[OK]"]
            for k in ("cdxml", "cdx", "svg", "png"):
                if outs.get(k):
                    parts.append(f"{k}={outs[k]}")
            parts.append(f"frames_removed={res.get('removed_frames', 0)}")
            parts.append(f"texts_recolored={res.get('recolored_texts', 0)}")
            parts.append(f"scale={res.get('scale_factor', 1.0)}")
            print(" ".join(parts))
        else:
            print(f"[FAILED] {res.get('error', 'Unknown normalization error')}", file=sys.stderr)
        return 0 if res.get("ok") else 1

    if args.cmd == "packs":
        bundle = load_packs()
        res = {
            "ok": True,
            "loaded_packs": list(bundle.loaded_packs),
            "styles": sorted(bundle.styles.keys()),
            "ring_templates": sorted(RING_TEMPLATES.keys()),
            "abbreviation_count": len(bundle.abbreviations),
        }
        _print_result(res, True)
        return 0

    if args.cmd == "gallery":
        from .workbench.gallery import generate_template_gallery, get_builtin_gallery_paths

        if args.out_dir or args.rebuild or args.cdxml:
            res = generate_template_gallery(
                out_dir=args.out_dir,
                width_px=int(args.width),
                emit_cdxml=bool(args.cdxml),
            )
        else:
            res = get_builtin_gallery_paths(ensure_exists=True)
        if args.json:
            print(json.dumps(res, ensure_ascii=False, indent=2))
        else:
            print(f"[OK] Visual Template Gallery ({res.get('source', 'generated')}): {res.get('gallery_dir')}")
            for img in res.get("images") or []:
                print(f"  - {img.get('title')}: {img.get('png')}")
        return 0 if res.get("ok") else 1

    if args.cmd == "stoich":
        try:
            raw_text = (
                Path(args.input_file).read_text(encoding="utf-8")
                if args.input_file
                else str(args.json_input)
            )
            payload = json.loads(raw_text)
        except Exception as exc:
            err_res = {"ok": False, "error": f"Failed to load stoichiometry JSON: {exc}"}
            _print_result(err_res, True if args.json else False)
            return 1
        if isinstance(payload, list):
            entries = payload
            scale = args.scale_mmol
        elif isinstance(payload, dict):
            entries = payload.get("entries") if payload.get("entries") is not None else payload.get("species")
            scale = (
                args.scale_mmol
                if args.scale_mmol is not None
                else (payload.get("scale_mmol") if payload.get("scale_mmol") is not None else payload.get("target_scale_mmol"))
            )
        else:
            entries = None
            scale = args.scale_mmol
        res = compute_stoichiometry(entries or [], target_scale_mmol=scale)
        if args.json:
            _print_result(res, True)
        elif res.get("ok"):
            print(res["markdown_table"])
        else:
            print(f"[FAILED] {res.get('error', 'Unknown stoichiometry error')}", file=sys.stderr)
        return 0 if res.get("ok") else 1

    if args.cmd == "inventory":
        from .inventory import (
            check_canvas_inventory,
            check_reagents,
            clear_inventory,
            import_inventory,
            inventory_status,
            search_inventory,
        )

        act = args.inv_action
        try:
            if act == "status":
                res_i = inventory_status(home=args.inv_home)
            elif act == "import":
                if not args.inv_args:
                    raise ValueError("cs inventory import requires a path to .xls / .xlsx / .csv.")
                res_i = import_inventory(args.inv_args[0], mode=args.mode, home=args.inv_home)
            elif act == "search":
                q_str = " ".join(args.inv_args).strip()
                res_i = search_inventory(
                    q_str,
                    cas=args.inv_cas,
                    location=args.inv_loc,
                    in_stock_only=bool(args.inv_instock),
                    limit=int(args.inv_limit),
                    group_by_cas=not bool(args.inv_flat),
                    home=args.inv_home,
                )
            elif act == "check":
                if args.inv_doc:
                    from .live import Canvas as LiveCanvas

                    dp_inv = Path(args.inv_doc).expanduser().resolve()
                    cv_inv = LiveCanvas.open(dp_inv, use_local_prefs=False)
                    res_i = check_canvas_inventory(cv_inv._wb, annotate_mols=bool(args.inv_annotate), home=args.inv_home)
                    if args.inv_annotate:
                        cv_inv.save_doc(dp_inv)
                else:
                    if not args.inv_args:
                        raise ValueError("cs inventory check requires reagent names/CAS or --doc <canvas>.")
                    res_i = check_reagents(args.inv_args, home=args.inv_home)
            elif act == "clear":
                res_i = clear_inventory(home=args.inv_home)
            else:
                raise ValueError(f"Unsupported inventory action: {act}")
            _print_result(res_i, True if args.json else False)
            return 0 if res_i.get("ok") else 1
        except Exception as exc:
            _print_result({"ok": False, "error": str(exc)}, True)
            return 1

    if args.cmd == "mcp":
        from .mcp_server import main as mcp_main, selftest as mcp_selftest

        if args.selftest:
            res = mcp_selftest()
            print(json.dumps(res, ensure_ascii=False, indent=2))
            return 0 if res.get("ok") else 1
        mcp_main()
        return 0

    if args.cmd == "integrate":
        from .host_integrate import (
            inspect_host_integrations,
            install_host_integrations,
            uninstall_host_integrations,
        )

        if args.uninstall:
            res_i = uninstall_host_integrations()
        elif args.install:
            res_i = install_host_integrations(app_dir=args.app_dir)
        else:
            res_i = inspect_host_integrations()
        _print_result(res_i, bool(args.json) or True)
        return 0 if res_i.get("ok") else 1

    if args.cmd == "app-rpc":
        from .mcp_server import dispatch_tool

        raw_txt = args.rpc_json if args.rpc_json is not None else sys.stdin.read()
        try:
            payload = json.loads(raw_txt or "{}")
            if not isinstance(payload, dict):
                raise ValueError("app-rpc payload must be a JSON object")
            res = dispatch_tool("chem_app_rpc", payload)
        except Exception as exc:
            res = {"ok": False, "error": str(exc)}
        print(json.dumps(res, ensure_ascii=False))
        return 0 if res.get("ok") else 1

    if args.cmd == "som":
        from .core_dispatch import dispatch_core_gesture

        doc_p = args.som_doc
        if not doc_p and Path(".chemsmith_live.json").is_file():
            try:
                doc_p = json.loads(Path(".chemsmith_live.json").read_text(encoding="utf-8")).get("doc")
            except Exception:
                pass
        try:
            res = dispatch_core_gesture(
                {
                    "op": "som",
                    "mol": args.mol_name,
                    "out_png": args.som_out,
                    "include_bonds": bool(args.bonds),
                    "width_px": int(args.width),
                },
                doc_path=doc_p,
            )
        except Exception as exc:
            res = {"ok": False, "error": str(exc)}
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res.get("ok") else 1

    if args.cmd == "gesture":
        from .core_dispatch import dispatch_core_gesture

        src = args.source
        try:
            if src == "-":
                raw_txt = sys.stdin.read()
            elif Path(src).is_file():
                raw_txt = Path(src).read_text(encoding="utf-8")
            else:
                raw_txt = src
            payload = json.loads(raw_txt or "{}")
            doc_p = args.gst_doc or payload.get("doc")
            if not doc_p and Path(".chemsmith_live.json").is_file():
                try:
                    doc_p = json.loads(Path(".chemsmith_live.json").read_text(encoding="utf-8")).get("doc")
                except Exception:
                    pass
            if not doc_p:
                try:
                    from .desktop_ipc import get_running_desktop_doc

                    live_dp = get_running_desktop_doc(home=args.home)
                    if live_dp is not None:
                        doc_p = str(live_dp)
                except Exception:
                    pass
            payload.setdefault("preset", args.preset)
            res = dispatch_core_gesture(payload, doc_path=doc_p, home=args.home)
        except Exception as exc:
            res = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res.get("ok") else 1

    if args.cmd == "book":
        from .core_dispatch import dispatch_core_gesture

        try:
            act = args.action
            bdir = args.book_dir
            if act == "bind-style":
                res = dispatch_core_gesture({"op": "book_bind_style", "book_dir": bdir, "sample_path": args.args[0]})
            elif act == "apply-style":
                res = dispatch_core_gesture({"op": "book_apply_style", "doc": args.book_doc or args.args[0], "reset_overrides": bool(args.reset)})
            elif act == "scan":
                res = dispatch_core_gesture({"op": "book_scan_terms", "book_dir": bdir, "query": args.args[0]})
            elif act == "replace":
                res = dispatch_core_gesture({"op": "book_replace_term", "book_dir": bdir, "old": args.args[0], "new": args.args[1]})
            elif act == "audit":
                res = dispatch_core_gesture({"op": "book_audit", "book_dir": bdir})
            elif act == "frames":
                res = dispatch_core_gesture({"op": "export_frames", "out_dir": args.args[0] if args.args else None}, doc_path=args.book_doc)
            else:
                res = {"ok": False, "error": f"Unknown book action: {act}"}
        except Exception as exc:
            res = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res.get("ok") else 1

    if args.cmd == "vault":
        from .core_dispatch import dispatch_core_gesture

        try:
            act = args.action
            if act == "list":
                res = dispatch_core_gesture(
                    {
                        "op": "vault_list",
                        "query": args.query or (args.args[0] if args.args else ""),
                        "category": args.category if args.category != "自定义素材" else None,
                    },
                    home=args.home,
                )
            elif act == "add":
                t_list = [x.strip() for x in str(args.tags or "").split(",") if x.strip()]
                res = dispatch_core_gesture(
                    {
                        "op": "vault_add",
                        "source": args.args[0],
                        "alias": args.alias or "",
                        "category": args.category,
                        "tags": t_list,
                        "remove_white_bg": bool(args.transparent),
                        "default_width_bl": args.width if args.width is not None else 3.4,
                    },
                    home=args.home,
                )
            elif act == "import":
                t_list = [x.strip() for x in str(args.tags or "").split(",") if x.strip()]
                res = dispatch_core_gesture(
                    {
                        "op": "vault_import",
                        "path": args.args[0],
                        "alias": args.alias,
                        "category": args.category,
                        "tags": t_list,
                    },
                    home=args.home,
                )
            elif act == "place":
                res = dispatch_core_gesture(
                    {
                        "op": "vault_place",
                        "asset": args.args[0],
                        "width_bl": args.width,
                        "name": args.alias,
                    },
                    doc_path=args.vt_doc,
                    home=args.home,
                )
            elif act == "rename":
                res = dispatch_core_gesture({"op": "vault_rename", "asset_id": args.args[0], "alias": args.args[1]}, home=args.home)
            elif act == "delete":
                res = dispatch_core_gesture({"op": "vault_delete", "asset_id": args.args[0]}, home=args.home)
            else:
                res = {"ok": False, "error": f"Unknown vault action: {act}"}
        except Exception as exc:
            res = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res.get("ok") else 1

    if args.cmd == "office":
        from .core_dispatch import dispatch_core_gesture

        try:
            act = args.action
            doc_p = args.off_doc
            if act == "extract":
                res = dispatch_core_gesture({"op": "office_extract", "path": args.target, "out_dir": args.off_out})
            elif act == "pptx":
                res = dispatch_core_gesture({"op": "office_export_pptx", "out": args.off_out}, doc_path=doc_p or args.target)
            elif act == "docx":
                res = dispatch_core_gesture({"op": "office_export_docx", "out": args.off_out}, doc_path=doc_p or args.target)
            elif act == "pub":
                fmts = [f.strip() for f in str(args.formats).split(",") if f.strip()]
                res = dispatch_core_gesture(
                    {"op": "export_pub", "out": args.off_out, "formats": fmts, "dpi": int(args.dpi)},
                    doc_path=doc_p or args.target,
                )
            elif act == "stoich":
                res = dispatch_core_gesture({"op": "reaction_table", "limiting_mmol": float(args.scale_mmol)}, doc_path=doc_p or args.target)
            elif act == "ea":
                res = dispatch_core_gesture({"op": "elemental_analysis", "mol": args.target, "smiles": args.target}, doc_path=doc_p)
            elif act == "safe-crop":
                res = dispatch_core_gesture({"op": "safe_crop", "out": args.off_out}, doc_path=doc_p or args.target)
            else:
                res = {"ok": False, "error": f"Unknown office action: {act}"}
        except Exception as exc:
            res = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res.get("ok") else 1

    if args.cmd == "live":
        from .live import Canvas as LiveCanvas

        state_p = Path(args.state_file) if args.state_file else Path(".chemsmith_live.json")

        def _active_doc_path() -> Path:
            if args.live_doc:
                return Path(args.live_doc)
            if state_p.is_file():
                try:
                    sd = json.loads(state_p.read_text(encoding="utf-8"))
                    if sd.get("doc"):
                        return Path(sd["doc"])
                except Exception:
                    pass
            raise FileNotFoundError("No active live canvas. Pass --doc <file.csmith.json> or run 'cs live open <file>'.")

        def _default_sight_path(doc_p: Path) -> Path:
            stem = doc_p.name[: -len(".csmith.json")] if doc_p.name.endswith(".csmith.json") else doc_p.stem
            return doc_p.with_name(f"{stem}_sight.png")

        def _parse_ep_arg(raw: Optional[str]) -> Any:
            if raw is None:
                return None
            s = str(raw).strip()
            if "," in s and ":" not in s:
                parts = [p.strip() for p in s.split(",")]
                if len(parts) == 2:
                    try:
                        return (float(parts[0]), float(parts[1]))
                    except ValueError:
                        pass
            return s

        try:
            if args.live_cmd == "open":
                dp = Path(args.doc_path).resolve()
                if not dp.is_file():
                    dp.parent.mkdir(parents=True, exist_ok=True)
                    cv_new = LiveCanvas(preset=args.preset)
                    cv_new._wb.save_doc(dp, doc_id=dp.stem.replace(".csmith", ""))
                else:
                    cv_new = LiveCanvas.open(dp)
                state_p.write_text(json.dumps({"doc": str(dp)}, ensure_ascii=False, indent=2), encoding="utf-8")
                info = cv_new.inspect()
                _print_result(
                    {
                        "ok": True,
                        "doc": str(dp),
                        "item_count": info["item_count"],
                        "conflict_count": info["conflict_count"],
                    },
                    True,
                )
                return 0

            dp = _active_doc_path()
            cv = LiveCanvas.open(dp)
            mutated = False

            if args.live_cmd == "import":
                cv.import_from(
                    args.source,
                    items=args.items if args.items else None,
                    right_of=args.right_of,
                    left_of=args.left_of,
                    below=args.below,
                    above=args.above,
                    gap=args.gap,
                    align=args.align,
                    name=args.alias,
                )
                mutated = True
            elif args.live_cmd == "move":
                cv.move(args.target, dx=args.dx, dy=args.dy)
                mutated = True
            elif args.live_cmd == "layout":
                flat_targets: List[str] = []
                for raw_t in args.targets:
                    flat_targets.extend([p.strip() for p in str(raw_t).split(",") if p.strip()])
                inc = [s.strip() for s in str(args.include).split(",") if s.strip()] if args.include else None
                tgt_arg: Any = flat_targets[0] if (args.refit or args.to) and len(flat_targets) == 1 else flat_targets
                cv.layout(
                    tgt_arg,
                    align=args.align,
                    pack=args.pack,
                    gap=args.gap,
                    refit=bool(args.refit),
                    pad=args.pad,
                    to=args.to,
                    include=inc,
                )
                mutated = True
            elif args.live_cmd == "edit":
                dashed_val: Optional[bool] = True if args.dashed else (False if args.solid else None)
                cv.edit(
                    args.target,
                    text=args.text,
                    above=args.above,
                    below=args.below,
                    color=args.color,
                    dim=True if args.dim else None,
                    size=args.size,
                    rotate=args.rotate,
                    bend=args.bend,
                    flip=bool(args.flip),
                    dashed=dashed_val,
                    site=args.site,
                    swing=args.swing,
                    auto=bool(args.auto),
                    remove=bool(args.remove),
                )
                mutated = True
            elif args.live_cmd == "link":
                wps: Optional[List[Tuple[float, float]]] = None
                if args.waypoints:
                    wps = []
                    for seg in str(args.waypoints).split(";"):
                        seg = seg.strip()
                        if not seg:
                            continue
                        xs, ys = [p.strip() for p in seg.split(",", 1)]
                        wps.append((float(xs), float(ys)))
                dashed_val = True if args.dashed else (False if args.solid else None)
                cv.link(
                    _parse_ep_arg(args.src),
                    _parse_ep_arg(args.dst),
                    kind=args.kind,
                    waypoints=wps,
                    bend=args.bend,
                    dashed=dashed_val,
                    color=args.color,
                    label=args.label,
                    name=args.name,
                )
                mutated = True
            elif args.live_cmd == "inspect":
                sight_p = None if args.inspect_no_sight else (Path(args.out_png) if args.out_png else _default_sight_path(dp))
                info = cv.inspect(sight=sight_p, show_sites=bool(args.sites), width_px=int(args.width))
                _print_result({"ok": True, "doc": str(dp), **info}, True)
                return 0
            elif args.live_cmd == "export":
                fmts = [f.strip() for f in str(args.formats).split(",") if f.strip()]
                res = cv.export(args.out_base, formats=fmts, width_px=int(args.width))
                _print_result(res, True)
                return 0 if res.get("ok") else 1

            if mutated:
                from .studio import push_live_step_if_running

                cv._wb.save_doc(dp, doc_id=cv._wb.doc_id or dp.stem.replace(".csmith", ""))
                lbl_map = {
                    "move": "正在微调位置",
                    "layout": "正在调整排版与对齐",
                    "edit": "正在修改样式与文字",
                    "import": "正在导入已有结构",
                    "link": "正在绘制交互弧线",
                }
                tgt_bb = None
                tgt_ref = getattr(args, "target", None) or (args.targets[0] if getattr(args, "targets", None) else None)
                if tgt_ref:
                    try:
                        t_it = cv._wb.resolve(str(tgt_ref).split(":", 1)[0])._item
                        bx0, by0, bx1, by1 = t_it.bbox()
                        tgt_bb = [bx0 / cv.bl, by0 / cv.bl, bx1 / cv.bl, by1 / cv.bl]
                    except Exception:
                        tgt_bb = None
                push_live_step_if_running(
                    cv._wb,
                    lbl_map.get(args.live_cmd, "正在更新画布"),
                    target_bbox_bl=tgt_bb,
                    doc_path=dp,
                )
                sg_path = _default_sight_path(dp)
                out_sg = None
                if not args.no_sight:
                    info = cv.inspect(sight=sg_path)
                    out_sg = info.get("sight_png")
                else:
                    info = cv.inspect()
                _print_result(
                    {
                        "ok": True,
                        "doc": str(dp),
                        "action": args.live_cmd,
                        "sight_png": out_sg,
                        "conflict_count": info["conflict_count"],
                        "conflicts": info["conflicts"],
                    },
                    True,
                )
                return 0
        except Exception as exc:
            _print_result({"ok": False, "error": str(exc)}, True)
            return 1

    return 2


if __name__ == "__main__":
    raise SystemExit(main())
