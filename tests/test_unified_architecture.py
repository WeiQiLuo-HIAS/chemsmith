"""Unified architecture tests: VectorDoc, outward equilibrium barbs, SceneGraph, RingTemplates, CLI, MCP, DSH bundle."""

from __future__ import annotations

import contextlib
import io
import json
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

import chemsmith
from chemsmith.canvas import VArrow, VectorDoc, cdxml_to_vector_doc, scene_to_vector_doc
from chemsmith.cli import main as cli_main
from chemsmith.core import DisplayIntent, compile_sugar_spec, ir_from_smiles
from chemsmith.layout import Box, AssembledScene, assemble_scene, layout_col, layout_grid, layout_row, merge_boxes
from chemsmith.mcp_server import _SCENE_CATALOG, _SCENE_KIND_ENUM, dispatch_tool
from chemsmith.packs import load_packs
from chemsmith.pipeline import draw_from_ir, preview_file, verify_file
from chemsmith.recipe import render_recipe
from chemsmith.render.svg_renderer import render_svg_text
from chemsmith.scaffolds import RING_TEMPLATES
from chemsmith.core import AtomIR, BondIR, ChemIR


class TestUnifiedArchitecture(unittest.TestCase):
    def test_vector_doc_outward_half_left_barbs(self) -> None:
        """Screen y-down HalfLeft equilibrium shafts must point barbs outward (UP on top, DOWN on bottom)."""
        vdoc = VectorDoc(
            width=120.0,
            height=40.0,
            bg="#FFFFFF",
            items=(
                VArrow(x1=20.0, y1=18.0, x2=90.0, y2=18.0, head_style="HalfLeft", z=1.0),
                VArrow(x1=90.0, y1=21.2, x2=20.0, y2=21.2, head_style="HalfLeft", z=2.0),
            ),
        )
        svg_root = ET.fromstring(render_svg_text(vdoc))
        polys = [el for el in svg_root.iter() if el.tag.endswith("polygon")]
        self.assertEqual(len(polys), 2)

        top_pts = [tuple(map(float, pair.split(","))) for pair in polys[0].attrib["points"].split()]
        bot_pts = [tuple(map(float, pair.split(","))) for pair in polys[1].attrib["points"].split()]
        self.assertLess(min(y for _, y in top_pts), 18.0, "Top rightward HalfLeft barb must point UP (-y)")
        self.assertGreater(max(y for _, y in bot_pts), 21.2, "Bottom leftward HalfLeft barb must point DOWN (+y)")

    def test_cdxml_to_vector_doc_and_superatom_left_flip(self) -> None:
        """Left-attached chair OBn displays properly flipped as BnO in both CDXML <t> and SVG, with crisp Greek Unicode in SVG."""
        ir = compile_sugar_spec({
            "sugar": "alpha-D-Glcp",
            "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
        })
        with tempfile.TemporaryDirectory() as tmp:
            cdxml_p = Path(tmp) / "glc_obn.cdxml"
            res = draw_from_ir(
                ir,
                cdxml_p,
                intent={"scene": {"kind": "single", "titles": ["α-D-Glcp (Δ test)"]}},
                emit_svg=True,
                emit_png=True,
            )
            self.assertTrue(res["ok"])
            cdxml_txt = cdxml_p.read_text(encoding="utf-8")
            svg_txt = Path(res["svg"]).read_text(encoding="utf-8")

            # Raw Greek forbidden in CDXML, allowed & crisp in SVG (split cleanly across Symbol/Arial tspans)
            self.assertFalse(any(0x0370 <= ord(ch) <= 0x03FF for ch in cdxml_txt))
            self.assertIn(">α<", svg_txt)
            self.assertIn("-D-Glcp (", svg_txt)
            self.assertIn(">Δ<", svg_txt)
            # C4-OBn is on left side -> displays BnO in SVG while keeping OBn canonical in CDXML
            self.assertIn("BnO", svg_txt)

            # Standalone cdxml_to_vector_doc + preview_file works identically from disk
            prev = preview_file(cdxml_p, out_svg=Path(tmp) / "reprev.svg", out_png=Path(tmp) / "reprev.png")
            self.assertTrue(prev["ok"])
            self.assertIn("BnO", Path(prev["svg"]).read_text(encoding="utf-8"))
            self.assertGreater(Path(prev["png"]).stat().st_size, 500)

    def test_ring_template_registry_and_oxo_parity(self) -> None:
        self.assertEqual(len(RING_TEMPLATES), 37)
        for key in (
            "oxo_half_chair_4H3",
            "oxo_half_chair_3H4",
            "pyranose_oxo_chair_4C1",
            "pyranose_oxo_chair_1C4",
            "pyranose_oxo_4E_envelope",
            "pyranose_oxo_4H3_sideon",
            "pyranose_oxo_3H4_sideon",
            "pyranose_oxo_B25_boat",
            "generic_haworth_sugar",
            "generic_haworth_oxocarbenium",
            "furanose_oxo_E3",
            "furanose_oxo_E3_left",
            "furanose_oxo_3E",
            "furanose_oxo_3E_left",
            "furanose_oxo_bicyclic_330",
        ):
            self.assertIn(key, RING_TEMPLATES)
        oxo = RING_TEMPLATES["oxo_half_chair_4H3"]
        self.assertEqual(oxo.wedge_edges, (("C3", "C4"), ("C1", "C2")))

    def test_scene_graph_row_col_grid_and_nested_recipe(self) -> None:
        m1 = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="a")
        m2 = ir_from_smiles("CO[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="b")
        style = load_packs(include_user_packs=False).styles["standard_acs"]
        b1 = Box(assemble_scene([m1], DisplayIntent()), style)
        b2 = Box(assemble_scene([m2], DisplayIntent()), style)
        bbs_row = layout_row([b1, b2], gap=30.0)
        self.assertLess(bbs_row[0][2], bbs_row[1][0])
        merged = merge_boxes([b1, b2], style)
        self.assertEqual(len(merged.molecules), 2)

        # Nested composable row scene via DisplayIntent
        nested_sc = assemble_scene(
            [m1, m2],
            DisplayIntent.from_dict({
                "scene": {
                    "kind": "row",
                    "gap_bl": 2.0,
                    "children": [
                        {"mol_indices": [0], "scene": {"kind": "single", "titles": ["Left"]}},
                        {"mol_indices": [1], "scene": {"kind": "single", "titles": ["Right"]}},
                    ],
                }
            }),
        )
        self.assertEqual(len(nested_sc.molecules), 2)
        vdoc = scene_to_vector_doc(nested_sc)
        self.assertGreater(vdoc.width, 150.0)

    def test_rsc_and_angew_style_packs(self) -> None:
        ir = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
        with tempfile.TemporaryDirectory() as tmp:
            for spack in ("rsc", "angew"):
                res = draw_from_ir(ir, Path(tmp) / f"{spack}.cdxml", intent={"style_pack": spack})
                self.assertTrue(res["ok"], f"{spack} failed: {res}")
                self.assertTrue(Path(res["svg"]).is_file())
                self.assertTrue(Path(res["png"]).is_file())

    def test_all_eleven_examples_render_cleanly(self) -> None:
        ex_dir = ROOT / "examples"
        ymls = sorted(ex_dir.glob("*.yml"))
        self.assertEqual(len(ymls), 11)
        with tempfile.TemporaryDirectory() as tmp:
            for yml in ymls:
                with self.subTest(example=yml.name):
                    out_p = Path(tmp) / (yml.stem + ".cdxml")
                    res = render_recipe(yml, out_cdxml=out_p)
                    self.assertTrue(res["ok"], f"{yml.name} failed: {res}")
                    self.assertTrue(Path(res["svg"]).is_file())
                    self.assertTrue(Path(res["png"]).is_file())

    def test_partial_bond_transition_state_and_organic_migrations(self) -> None:
        """Cyclic partial-bond transition states ([C...Br...C] and [C...N...C]) & 72+ abbrs render cleanly."""
        ts_br = ChemIR(
            atoms=[AtomIR("c1", "C"), AtomIR("c2", "C"), AtomIR("c3", "C"), AtomIR("c4", "C"), AtomIR("br", "Br", radical=1)],
            bonds=[
                BondIR("b1", "c1", "c2", order=1),
                BondIR("b2", "c2", "c3", order=1),
                BondIR("b3", "c3", "c4", order=1),
                BondIR("b4", "c1", "br", kind="partial", order=1),
                BondIR("b5", "c4", "br", kind="partial", order=1),
            ],
        )
        ts_n = ChemIR(
            atoms=[AtomIR("c1", "C"), AtomIR("c2", "C"), AtomIR("c3", "C"), AtomIR("c4", "C"), AtomIR("n1", "N", radical=1)],
            bonds=[
                BondIR("b1", "c1", "c2", order=1),
                BondIR("b2", "c2", "c3", order=1),
                BondIR("b3", "c3", "c4", order=1),
                BondIR("b4", "c1", "n1", kind="partial", order=1),
                BondIR("b5", "c4", "n1", kind="partial", order=1),
            ],
        )
        bundle = load_packs(include_user_packs=False)
        labels = {a["label"] for a in bundle.abbreviations}
        self.assertGreaterEqual(len(labels), 60)
        for req in ("NHTs", "NHNs", "NPhth", "NHCbz", "PPh3", "OTs", "OMs", "OCF3", "SCF3", "SF5"):
            self.assertIn(req, labels)
        with tempfile.TemporaryDirectory() as tmp:
            for tag, ir_ts in (("ts_br", ts_br), ("ts_n", ts_n)):
                res = draw_from_ir(ir_ts, Path(tmp) / f"{tag}.cdxml", emit_svg=True, emit_png=True)
                self.assertTrue(res["ok"], f"{tag} failed: {res}")
                self.assertIn('Display="Dash"', Path(res["cdxml"]).read_text(encoding="utf-8"))
                self.assertTrue(Path(res["svg"]).is_file())
                self.assertTrue(Path(res["png"]).is_file())

    def test_beginner_docs_present(self) -> None:
        self.assertGreater((ROOT / "AI_SETUP.md").stat().st_size, 500)
        self.assertGreater((ROOT / "docs" / "BEGINNER_GUIDE_ZH.md").stat().st_size, 500)

    def test_cli_subcommands_and_mcp_tools(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_p = Path(tmp) / "cli_glc.cdxml"
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc1 = cli_main(["draw", "--smiles", "CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", "-o", str(out_p), "--style", "rsc", "--json"])
            self.assertEqual(rc1, 0)
            self.assertTrue(json.loads(buf.getvalue())["ok"])

            buf2 = io.StringIO()
            with contextlib.redirect_stdout(buf2):
                rc2 = cli_main(["verify", str(out_p), "--smiles", "CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", "--json"])
            self.assertEqual(rc2, 0)
            self.assertTrue(json.loads(buf2.getvalue())["ok"])

            buf3 = io.StringIO()
            with contextlib.redirect_stdout(buf3):
                rc3 = cli_main(["mcp", "--selftest"])
            self.assertEqual(rc3, 0)
            st_payload = json.loads(buf3.getvalue())
            self.assertTrue(st_payload["ok"])
            self.assertTrue(st_payload.get("workbench_ok"))

            # CLI `chemsmith workbench` subcommand (with defaults + --no-cdx --no-png)
            wb_ops_path = Path(tmp) / "wb_ops.json"
            wb_ops_path.write_text(
                json.dumps(
                    {
                        "ops": [
                            {"op": "stamp", "as": "sm", "smiles": "COc1ccc(Br)cc1"},
                            {"op": "stamp", "as": "pr", "smiles": "COc1ccc(-c2ccccc2)cc1"},
                            {"op": "place", "mol": "sm", "as": "h_sm", "x": 0.0, "y": 0.0},
                            {"op": "step", "src": "h_sm", "mol": "pr", "as": "h_pr", "above": "Pd(PPh_{3})_{4}", "below": "80 °C"},
                        ]
                    },
                    ensure_ascii=False,
                ),
                encoding="utf-8",
            )
            wb_out_full = Path(tmp) / "cli_wb_full.cdxml"
            buf_wb1 = io.StringIO()
            with contextlib.redirect_stdout(buf_wb1):
                rc_wb1 = cli_main(
                    ["workbench", str(wb_ops_path), "-o", str(wb_out_full), "--preset", "paper", "--frame-width-pt", "480"]
                )
            self.assertEqual(rc_wb1, 0, buf_wb1.getvalue())
            wb1_res = json.loads(buf_wb1.getvalue())
            self.assertTrue(wb1_res["ok"])
            self.assertTrue(wb_out_full.is_file())
            self.assertTrue(wb_out_full.with_suffix(".cdx").is_file())
            self.assertTrue(wb_out_full.with_suffix(".png").is_file())

            wb_out_min = Path(tmp) / "cli_wb_min.cdxml"
            buf_wb2 = io.StringIO()
            with contextlib.redirect_stdout(buf_wb2):
                rc_wb2 = cli_main(["workbench", str(wb_ops_path), "-o", str(wb_out_min), "--no-cdx", "--no-png"])
            self.assertEqual(rc_wb2, 0, buf_wb2.getvalue())
            wb2_res = json.loads(buf_wb2.getvalue())
            self.assertTrue(wb2_res["ok"])
            self.assertTrue(wb_out_min.is_file())
            self.assertIsNone(wb2_res.get("cdx"))
            self.assertIsNone(wb2_res.get("png"))

            # MCP `draw_workbench` direct dispatch (preset='auto' -> 'paper')
            wb_mcp_out = Path(tmp) / "mcp_wb.cdxml"
            wb_mcp_res = dispatch_tool(
                "draw_workbench",
                {
                    "preset": "auto",
                    "out_cdxml": str(wb_mcp_out),
                    "frame_width_pt": 460.0,
                    "white_frame": True,
                    "ops": [
                        {"op": "stamp", "as": "ar", "smiles": "c1ccccc1"},
                        {"op": "place", "mol": "ar", "as": "h_ar", "x": 0.0, "y": 0.0},
                    ],
                },
            )
            self.assertTrue(wb_mcp_res["ok"], wb_mcp_res)
            self.assertTrue(wb_mcp_out.is_file())
            self.assertTrue(wb_mcp_out.with_suffix(".cdx").is_file())
            self.assertTrue(wb_mcp_out.with_suffix(".png").is_file())

            wb_err = dispatch_tool("draw_workbench", {"bogus_key": 1})
            self.assertFalse(wb_err["ok"])

        cat = dispatch_tool("chem_catalog", {"section": "all"})
        self.assertTrue(cat["ok"])
        self.assertGreaterEqual(len(cat["scenes"]), 10)

    def test_dsh_bundle_manifests_valid(self) -> None:
        import yaml

        pkg = json.loads((ROOT / "dsh-bundle" / "package.json").read_text(encoding="utf-8"))
        self.assertEqual(pkg["dsh"]["bundle"]["patch"], "./cordis.patch.yml")

        class _DshLoader(yaml.SafeLoader):
            pass

        _DshLoader.add_constructor("tag:yaml.org,2002:js", lambda loader, node: f"!!js {loader.construct_scalar(node)}")
        patch_data = yaml.load((ROOT / "dsh-bundle" / "cordis.patch.yml").read_text(encoding="utf-8"), Loader=_DshLoader)
        self.assertIsInstance(patch_data, list)
        cfg = patch_data[0]["insert"][0]["config"]
        self.assertEqual(cfg["serverName"], "chemsmith")
        self.assertEqual(cfg["transport"], "stdio")

    def test_readme_en_and_beginner_links_present(self) -> None:
        import re

        for rel in ("README.md", "README_EN.md", "AI_SETUP.md", "docs/BEGINNER_GUIDE_ZH.md", "dsh-bundle/README.md"):
            p = ROOT / rel
            self.assertTrue(p.exists(), f"missing doc: {rel}")
            text = p.read_text(encoding="utf-8")
            self.assertGreater(len(text.strip()), 200, f"empty doc: {rel}")
            self.assertIn("https://github.com/WeiQiLuo-HIAS/chemsmith", text, f"missing GitHub URL in {rel}")
            self.assertIsNone(re.search(r"pip install -e \.(?!\[all\])", text), f"bare pip install -e . in {rel}")
            self.assertNotIn("#egg=chemsmith[all]", text, f"deprecated egg fragment in {rel}")
            for line in text.splitlines():
                if "chemsmith render" in line:
                    self.assertNotIn(" --png", line, f"invalid --png flag on render in {rel}: {line}")
                    self.assertNotIn(" --svg", line, f"invalid --svg flag on render in {rel}: {line}")
                if "chemsmith preview" in line:
                    self.assertNotIn(" --out", line, f"invalid --out flag on preview in {rel}: {line}")

        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        readme_en = (ROOT / "README_EN.md").read_text(encoding="utf-8")
        skill_doc = (ROOT / "SKILL.md").read_text(encoding="utf-8")
        self.assertIn("AI_SETUP.md", readme)
        self.assertIn("SKILL.md", readme)
        self.assertIn("thesis_clean", readme)
        self.assertIn("ADAPTER_KIT.md", readme)
        self.assertIn("ADAPTER_KIT.md", readme_en)
        self.assertIn("chem_catalog", skill_doc)
        self.assertIn("draw_workbench", skill_doc)
        self.assertIn("chem_stoich", skill_doc)
        self.assertIn("chem_stoich", readme)
        self.assertIn("chem_stoich", readme_en)
        legacy_name = "lu" + "ban"
        self.assertNotIn(legacy_name, readme.lower())
        self.assertNotIn(legacy_name, readme_en.lower())
        for rel in ("README.md", "README_EN.md", "AI_SETUP.md"):
            doc_txt = (ROOT / rel).read_text(encoding="utf-8")
            for forbidden_prompt in ("CHEMSMITH_AGENT_ONBOARDING", "人类读者不用点开", "强制规则", "严禁", "完整接管"):
                self.assertNotIn(forbidden_prompt, doc_txt, f"prompt-injection phrasing {forbidden_prompt!r} in {rel}")
        for curated_png in (
            "examples/06_catalytic_cycle.png",
            "examples/07_condition_table.png",
            "examples/09_halogen_migration.png",
            "examples/02_lewis_x_trisaccharide.png",
        ):
            self.assertTrue((ROOT / curated_png).is_file(), f"Missing curated showcase image {curated_png}")
            self.assertIn(curated_png, readme)
            self.assertIn(curated_png, readme_en)

        # Version & changelog parity across package metadata and DSH bundle
        pyproject_txt = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
        ver_match = re.search(r'(?m)^version\s*=\s*"([^"]+)"', pyproject_txt)
        self.assertIsNotNone(ver_match, "version missing in pyproject.toml")
        pkg_meta = json.loads((ROOT / "dsh-bundle" / "package.json").read_text(encoding="utf-8"))
        self.assertEqual(ver_match.group(1), chemsmith.__version__)
        self.assertEqual(pkg_meta["version"], chemsmith.__version__)
        self.assertEqual(chemsmith.__version__, "0.9.2")
        changelog_txt = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
        self.assertIn(f"## [{chemsmith.__version__}]", changelog_txt)

        # Dynamic abbreviation count sync across user/agent docs
        abbr_rows = json.loads((ROOT / "src" / "chemsmith" / "assets" / "standard" / "abbreviations.json").read_text(encoding="utf-8"))
        abbr_count = len(abbr_rows)
        for rel in ("README.md", "README_EN.md", "AI_SETUP.md", "docs/BEGINNER_GUIDE_ZH.md"):
            doc_txt = (ROOT / rel).read_text(encoding="utf-8")
            self.assertIn(str(abbr_count), doc_txt, f"expected abbr count {abbr_count} in {rel}")
            for stale in ("60 个标准缩写", "68 built-in", "68 种"):
                self.assertNotIn(stale, doc_txt, f"stale count {stale!r} in {rel}")

        # MCP scene kind enum / catalog parity
        self.assertEqual(set(_SCENE_KIND_ENUM), {d["kind"] for d in _SCENE_CATALOG})

    def test_one_click_install_scripts_and_sandbox_roundtrip(self) -> None:
        import os
        import re
        import shutil
        import subprocess
        import sys
        import yaml

        ps_exe = shutil.which("powershell") or shutil.which("pwsh")
        self.assertIsNotNone(ps_exe, "powershell/pwsh executable required on Windows test host")

        skill_text = (ROOT / "SKILL.md").read_text(encoding="utf-8")
        self.assertIn("cloud: false", skill_text)
        self.assertIn("offline_mode: true", skill_text)
        self.assertIn('retention: "none"', skill_text)

        hazard_patterns = [
            re.compile(r"\b(?:iex|invoke-expression)\b", re.I),
            re.compile(r"\b(?:curl|wget|iwr|irm)\b[^\n|;]*\|\s*(?:ba|z)?sh\b", re.I),
            re.compile(r"base64\s+(?:-d|--decode)\s*\|", re.I),
            re.compile(r"\bsetx\s+(?:\/m\s+)?path\b", re.I),
            re.compile(r"CurrentVersion\\Run", re.I),
            re.compile(r"\bschtasks\s+/create\b", re.I),
            re.compile(r"\.(?:bashrc|zshrc|bash_profile|profile)\b", re.I),
            re.compile(r"\bset-executionpolicy\b", re.I),
            re.compile(r"\.aws[\\/]credentials|id_(?:rsa|ed25519)", re.I),
        ]
        for rel in ("install.ps1", "install.sh", "uninstall.ps1", "uninstall.sh", "scripts/dsh_install_helper.py"):
            p = ROOT / rel
            self.assertTrue(p.is_file(), f"missing installer artifact: {rel}")
            raw = p.read_bytes()
            raw.decode("ascii")  # pure ASCII keeps PowerShell 5.1 CP936 and bash safe
            txt = raw.decode("ascii")
            for pat in hazard_patterns:
                self.assertIsNone(pat.search(txt), f"security hazard pattern {pat.pattern!r} matched in {rel}")
            if rel in ("install.ps1", "install.sh"):
                self.assertIn("pip-install", txt, f"missing pip-install delegation in {rel}")
                self.assertIn("--wall-timeout", txt, f"missing --wall-timeout guard in {rel}")
                self.assertIn("dsh-runtimes", txt, f"missing dsh-runtimes Python lookup in {rel}")
            if rel == "scripts/dsh_install_helper.py":
                self.assertIn("--timeout", txt, f"missing --timeout guard in {rel}")
                self.assertIn("NO_PROXY", txt, f"missing NO_PROXY mirror bypass in {rel}")
            if rel.endswith(".sh"):
                self.assertNotIn(b"\r\n", raw, f"CRLF line ending found in {rel}")

        class _DshLoader(yaml.SafeLoader):
            pass

        _DshLoader.add_constructor("tag:yaml.org,2002:js", lambda loader, node: f"!!js {loader.construct_scalar(node)}")

        with tempfile.TemporaryDirectory() as tmp_dsh:
            dsh_home = Path(tmp_dsh)
            desktop_dir = dsh_home / "profiles" / "desktop"
            web_dir = dsh_home / "profiles" / "web"
            desktop_dir.mkdir(parents=True, exist_ok=True)
            web_dir.mkdir(parents=True, exist_ok=True)

            (desktop_dir / "cordis.patch.yml").write_text(
                "- insert:\n    - id: dsh-exoskeleton\n      name: dsh-exoskeleton\n",
                encoding="utf-8",
            )
            (web_dir / "cordis.patch.yml").write_text("[]\n", encoding="utf-8")

            env = os.environ.copy()
            env["PYTHONPATH"] = str(ROOT / "src")

            for run_idx in range(2):
                res = subprocess.run(
                    [
                        ps_exe,
                        "-NoProfile",
                        "-ExecutionPolicy",
                        "Bypass",
                        "-File",
                        str(ROOT / "install.ps1"),
                        "-DshHome",
                        str(dsh_home),
                        "-PythonExe",
                        sys.executable,
                        "-SkipPip",
                    ],
                    cwd=str(ROOT),
                    env=env,
                    capture_output=True,
                    text=True,
                    encoding="utf-8",
                )
                self.assertEqual(res.returncode, 0, f"install.ps1 run {run_idx + 1} failed:\n{res.stdout}\n{res.stderr}")

            self.assertTrue((dsh_home / "skills" / "chemsmith" / "SKILL.md").is_file())
            self.assertEqual(
                (dsh_home / "skills" / "chemsmith" / "SKILL.md").read_bytes(),
                (ROOT / "SKILL.md").read_bytes(),
            )
            self.assertTrue((dsh_home / "skills" / "chemsmith" / "AI_SETUP.md").is_file())
            self.assertEqual(
                (dsh_home / "skills" / "chemsmith" / "AI_SETUP.md").read_bytes(),
                (ROOT / "AI_SETUP.md").read_bytes(),
            )
            self.assertTrue((dsh_home / "chemsmith" / "examples" / "09_halogen_migration.yml").is_file())
            self.assertTrue((dsh_home / "chemsmith" / "uninstall.ps1").is_file())
            self.assertFalse((dsh_home / "workbench-v2").exists())

            for pdir in (desktop_dir, web_dir):
                raw_patch = (pdir / "cordis.patch.yml").read_text(encoding="utf-8")
                self.assertEqual(raw_patch.count("# BEGIN chemsmith"), 1, f"expected single managed block in {pdir}")
                loaded = yaml.load(raw_patch, Loader=_DshLoader)
                self.assertIsInstance(loaded, list)
                chem_rows = [
                    row
                    for block in loaded
                    if isinstance(block, dict)
                    for row in (block.get("insert") or [])
                    if isinstance(row, dict) and row.get("id") == "chemsmith"
                ]
                self.assertEqual(len(chem_rows), 1)
                self.assertEqual(Path(chem_rows[0]["config"]["command"]).resolve(), Path(sys.executable).resolve())

            self.assertIn("dsh-exoskeleton", (desktop_dir / "cordis.patch.yml").read_text(encoding="utf-8"))

            un_res = subprocess.run(
                [
                    ps_exe,
                    "-NoProfile",
                    "-ExecutionPolicy",
                    "Bypass",
                    "-File",
                    str(dsh_home / "chemsmith" / "uninstall.ps1"),
                    "-DshHome",
                    str(dsh_home),
                ],
                cwd=str(ROOT),
                env=env,
                capture_output=True,
                text=True,
                encoding="utf-8",
            )
            self.assertEqual(un_res.returncode, 0, f"uninstall.ps1 failed:\n{un_res.stdout}\n{un_res.stderr}")
            self.assertFalse((dsh_home / "skills" / "chemsmith").exists())
            self.assertFalse((dsh_home / "chemsmith").exists())
            desktop_after = (desktop_dir / "cordis.patch.yml").read_text(encoding="utf-8")
            self.assertIn("dsh-exoskeleton", desktop_after)
            self.assertNotIn("chemsmith", desktop_after)
            self.assertEqual((web_dir / "cordis.patch.yml").read_text(encoding="utf-8").strip(), "[]")

            # (b) When workbench-v2 already exists, install.ps1 installs chemsmith.mjs and uninstall.ps1 removes it
            exo_dir = dsh_home / "workbench-v2"
            exo_dir.mkdir(parents=True, exist_ok=True)
            res_exo = subprocess.run(
                [
                    ps_exe,
                    "-NoProfile",
                    "-ExecutionPolicy",
                    "Bypass",
                    "-File",
                    str(ROOT / "install.ps1"),
                    "-DshHome",
                    str(dsh_home),
                    "-PythonExe",
                    sys.executable,
                    "-SkipPip",
                ],
                cwd=str(ROOT),
                env=env,
                capture_output=True,
                text=True,
                encoding="utf-8",
            )
            self.assertEqual(res_exo.returncode, 0, f"install.ps1 with workbench-v2 failed:\n{res_exo.stdout}\n{res_exo.stderr}")
            installed_mjs = exo_dir / "parts" / "chemsmith.mjs"
            self.assertTrue(installed_mjs.is_file())
            self.assertEqual(
                installed_mjs.read_bytes(),
                (ROOT / "dsh-bundle" / "chemsmith-exoskeleton.mjs").read_bytes(),
            )

            un_exo = subprocess.run(
                [
                    ps_exe,
                    "-NoProfile",
                    "-ExecutionPolicy",
                    "Bypass",
                    "-File",
                    str(dsh_home / "chemsmith" / "uninstall.ps1"),
                    "-DshHome",
                    str(dsh_home),
                ],
                cwd=str(ROOT),
                env=env,
                capture_output=True,
                text=True,
                encoding="utf-8",
            )
            self.assertEqual(un_exo.returncode, 0, f"uninstall.ps1 with workbench-v2 failed:\n{un_exo.stdout}\n{un_exo.stderr}")
            self.assertFalse(installed_mjs.exists())
            self.assertTrue(exo_dir.is_dir())


if __name__ == "__main__":
    unittest.main(verbosity=2)
