"""Unified ChemSmith CLI (`chemsmith render | draw | workbench | feedback | prefs | verify | preview | normalize | stoich | packs | mcp`)."""

from __future__ import annotations

import argparse
import inspect
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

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
    parser = argparse.ArgumentParser(prog="chemsmith", description="ChemSmith clean-room chemistry drawing engine")
    sub = parser.add_subparsers(dest="cmd", required=True)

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
        help="Inspect, brief, promote, or export local learned preferences and rationale journal",
    )
    p_pr.add_argument(
        "action",
        choices=("list", "brief", "promote", "journal", "export"),
        help="Preference action (list | brief | promote | journal | export)",
    )
    p_pr.add_argument("--preset", default=None, help="Filter brief by preset (paper | thesis_a4 | slide_16_9)")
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

    p_mcp = sub.add_parser("mcp", help="Run stdio MCP server or self-test")
    p_mcp.add_argument("--selftest", action="store_true", help="Run non-interactive self-test of all 7 MCP tools")

    args = parser.parse_args(argv)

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
        from .workbench.journal import export_anonymized_corpus, load_journal
        from .workbench.prefs import (
            format_preference_brief,
            load_preferences,
            promote_preferences_from_journal,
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

    if args.cmd == "mcp":
        from .mcp_server import main as mcp_main, selftest as mcp_selftest

        if args.selftest:
            res = mcp_selftest()
            print(json.dumps(res, ensure_ascii=False, indent=2))
            return 0 if res.get("ok") else 1
        mcp_main()
        return 0

    return 2


if __name__ == "__main__":
    raise SystemExit(main())
