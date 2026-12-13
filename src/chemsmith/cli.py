"""Unified ChemSmith CLI (`chemsmith render | draw | verify | preview | stoich | packs | mcp`)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

from .core.ir import DisplayIntent, ir_from_smiles
from .core.sugar_truth import compile_sugar_spec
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
    p_drw.add_argument("--style", default="standard_acs", help="Style preset name (standard_acs | rsc | angew | thesis_clean | presentation)")
    p_drw.add_argument("--no-svg", action="store_true")
    p_drw.add_argument("--no-png", action="store_true")
    p_drw.add_argument("--cdx", action="store_true")
    p_drw.add_argument("--json", action="store_true")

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

    p_pks = sub.add_parser("packs", help="List available styles, templates, abbreviations, and loaded packs")
    p_pks.add_argument("--json", action="store_true")

    p_sto = sub.add_parser("stoich", help="Compute deterministic RDKit stoichiometry and reaction yields")
    grp_sto = p_sto.add_mutually_exclusive_group(required=True)
    grp_sto.add_argument("--input", dest="input_file", help="Path to JSON file with stoichiometry entries")
    grp_sto.add_argument("--json-input", dest="json_input", help="Inline JSON string of entries or {entries, scale_mmol}")
    p_sto.add_argument("--scale-mmol", type=float, default=None, help="Override target limiting scale in mmol")
    p_sto.add_argument("--json", action="store_true", help="Print JSON output")

    p_mcp = sub.add_parser("mcp", help="Run stdio MCP server or self-test")
    p_mcp.add_argument("--selftest", action="store_true", help="Run non-interactive self-test of all 5 MCP tools")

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
