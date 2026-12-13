"""Converged 6-tool stdio MCP server & synchronous dispatcher for ChemSmith."""

from __future__ import annotations

import asyncio
import difflib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import threading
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
from .core.sugar_truth import compile_sugar_spec
from .io import normalize_external_cdxml, read_cdxml
from .packs import load_packs
from .pipeline import draw_from_ir, preview_file, verify_file
from .playbooks import PLAYBOOK_GENRES, get_playbooks
from .recipe import normalize_item_captions, render_recipe, resolve_item_ir
from .scaffolds import RING_TEMPLATES
from .stoich import compute_stoichiometry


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

_CHEM_CATALOG_SECTIONS = frozenset({
    "all",
    "styles",
    "abbreviations",
    "templates",
    "scenes",
    "packs",
    "playbooks",
})

_SCENE_KIND_ENUM = list(SCENE_KINDS)

_STYLE_PACK_ENUM = list(STYLE_PACK_ENUM)

_SCENE_CATALOG = [dict(entry) for entry in SCENE_CATALOG]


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
            close = difflib.get_close_matches(str(k), allowed_sorted, n=1, cutoff=0.55)
            hint = f" Did you mean '{close[0]}'?" if close else ""
            return {
                "ok": False,
                "error": (
                    f"Unknown parameter '{k}' for {tool_name}.{hint} "
                    f"Allowed parameters: {', '.join(allowed_sorted)}"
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
            return render_recipe(
                args["recipe"],
                out_cdxml=args.get("out_cdxml"),
                emit_svg=args.get("emit_svg"),
                emit_png=args.get("emit_png"),
                emit_cdx=args.get("emit_cdx"),
                width_px=args.get("width_px"),
            )
        out_cdxml = args.get("out_cdxml")
        if not out_cdxml:
            return {
                "ok": False,
                "error": "chem_draw requires 'out_cdxml' (or 'recipe' with an 'output' field).",
            }

        intent_dict = dict(args.get("intent") or {})
        scene = dict(intent_dict.get("scene") or {})
        if args.get("kind") is not None:
            scene["kind"] = str(args["kind"])
        sp_raw = args.get("style_pack") if args.get("style_pack") is not None else args.get("style")
        if sp_raw is not None:
            intent_dict["style_pack"] = normalize_style_pack_value(str(sp_raw), scene=scene)
        for top_ik in ("style_overrides", "scaffolds", "alkyne_dir"):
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
        return draw_from_ir(
            irs=irs,
            out_cdxml=out_cdxml,
            intent=intent,
            emit_svg=bool(args.get("emit_svg", True)),
            emit_png=bool(args.get("emit_png", True)),
            emit_cdx=bool(args.get("emit_cdx", False)),
            width_px=args.get("width_px"),
        )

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
        if sec == "playbooks":
            try:
                return {"ok": True, "playbooks": get_playbooks(str(args.get("genre", "all")))}
            except ValueError as exc:
                return {"ok": False, "error": str(exc)}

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
        if sec in ("all", "scenes"):
            out["scenes"] = _SCENE_CATALOG
        if sec == "all":
            out["playbook_genres"] = list(PLAYBOOK_GENRES)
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
        "chem_verify",
        "chem_read",
        "chem_catalog",
        "chem_stoich",
        "normalize_cdxml",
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
        proc = subprocess.Popen(
            [sys.executable, "-X", "utf8", "-m", "chemsmith", "mcp"],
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
    """Verify all 6 converged MCP tools and live stdio MCP handshake end-to-end."""
    with tempfile.TemporaryDirectory(prefix="chemsmith_mcp_test_") as tmp:
        cdxml_p = Path(tmp) / "selftest_glc.cdxml"
        cat_res = dispatch_tool("chem_catalog", {"section": "all"})
        pb_res = dispatch_tool("chem_catalog", {"section": "playbooks", "genre": "all"})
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

        pb_ok = bool(
            pb_res.get("ok")
            and all(g in (pb_res.get("playbooks") or {}) for g in PLAYBOOK_GENRES)
        )
        stoich_ok = bool(stoich_res.get("ok"))
        norm_ok = bool(norm_res.get("ok") and norm_p.is_file() and norm_p.with_suffix(".cdx").is_file())
        tools_ok = bool(
            cat_res.get("ok")
            and pb_ok
            and stoich_ok
            and draw_res.get("ok")
            and ver_res.get("ok")
            and read_res.get("ok")
            and norm_ok
        )
        out: Dict[str, Any] = {
            "ok": tools_ok,
            "catalog_styles": sorted((cat_res.get("styles") or {}).keys()),
            "playbook_genres": list(cat_res.get("playbook_genres") or []),
            "playbooks_ok": pb_ok,
            "stoich_ok": stoich_ok,
            "draw_ok": draw_res.get("ok"),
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
    from mcp.types import TextContent, Tool

    tool_defs: List[Tool] = [
        Tool(
            name="chem_draw",
            description=(
                "Draw SMILES, sugar_spec, ChemIR(s), reactants/products, or a declarative YAML/JSON recipe into strict "
                "CDXML, SVG, and PNG, running chemical identity (Gate 1) and geometry/hygiene (Gate 2) checks."
            ),
            inputSchema={
                "type": "object",
                "properties": {
                    "recipe": {"type": ["object", "string"], "description": "Recipe dict, YAML/JSON string, or file path"},
                    "out_cdxml": {"type": "string", "description": "Output .cdxml path"},
                    "smiles": {"type": "string", "description": "Input SMILES string for single molecule"},
                    "sugar_spec": {"type": "object", "description": "Carbohydrate SugarSpec dict"},
                    "ir": {"type": "object", "description": "Pre-built ChemIR dict"},
                    "generic_haworth": {"type": "object", "description": "Truncated generic 5/6-ring Haworth primitive spec"},
                    "items": {"type": "array", "items": {"type": "object"}, "description": "List of molecule items"},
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
                        "enum": _SCENE_KIND_ENUM,
                        "description": "Scene layout kind",
                    },
                    "style_pack": {
                        "type": "string",
                        "enum": _STYLE_PACK_ENUM,
                        "description": "Visual style preset",
                    },
                    "style": {
                        "type": "string",
                        "enum": _STYLE_PACK_ENUM,
                        "description": "Alias for style_pack",
                    },
                    "style_overrides": {
                        "type": "object",
                        "description": "Inline per-figure style overrides (bond_length, label_size, caption_size, line_width, colors, etc.)",
                    },
                    "scaffolds": {
                        "type": ["boolean", "string"],
                        "description": "Enable/disable automatic scaffold templates (true/false/'none'/'coordgen_only')",
                    },
                    "alkyne_dir": {
                        "type": "string",
                        "enum": ["auto", "up", "down"],
                        "description": "Preferred internal alkyne orientation ('auto' | 'up' | 'down')",
                    },
                    "intent": {"type": "object", "description": "Advanced DisplayIntent dict (scene, orientations, highlights, annotations, balls, style_overrides)"},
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
            name="chem_verify",
            description="Verify a CDXML file (Gate 2 + optional Gate 1) or verify a SMILES / sugar_spec / ChemIR before drawing.",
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
            description=(
                "List available ChemSmith styles, ring templates, superatom abbreviations, "
                "scene layouts, packs, and literature figure design playbooks."
            ),
            inputSchema={
                "type": "object",
                "properties": {
                    "section": {
                        "type": "string",
                        "enum": ["all", "styles", "abbreviations", "templates", "scenes", "packs", "playbooks"],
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
            description=(
                "Compute deterministic RDKit molecular formulas, exact masses, molecular weights, "
                "stoichiometry (mmol, mass_mg, volume_ml/volume_ul), and product theoretical/isolated yields."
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
            name="normalize_cdxml",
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
    ]

    server = Server("chemsmith")

    @server.list_tools()
    async def list_tools() -> List[Tool]:
        return tool_defs

    @server.call_tool()
    async def call_tool(name: str, arguments: Dict[str, Any]) -> List[TextContent]:
        try:
            res = dispatch_tool(name, arguments)
        except (ValueError, TypeError) as exc:
            res = {"ok": False, "error": str(exc)}
        return [TextContent(type="text", text=json.dumps(res, ensure_ascii=False))]

    return server


async def _main_async() -> None:
    from mcp.server.stdio import stdio_server

    server = create_server()
    async with stdio_server() as (read_stream, write_stream):
        await server.run(read_stream, write_stream, server.create_initialization_options())


def main() -> None:
    asyncio.run(_main_async())


if __name__ == "__main__":
    main()
