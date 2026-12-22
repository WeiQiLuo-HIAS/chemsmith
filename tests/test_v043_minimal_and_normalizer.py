"""Tests for ChemSmith v0.4.3: thesis_minimal style preset, external CDX/CDXML normalizer, and renderer/conformer fixes."""

from __future__ import annotations

import contextlib
import io
import json
import math
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

import chemsmith
from chemsmith import normalize_external_cdxml
from chemsmith.canvas.vector_doc import cdxml_to_vector_doc
from chemsmith.cli import main as cli_main
from chemsmith.core import DisplayIntent, compile_sugar_spec, ir_from_smiles
from chemsmith.io import cdx_bytes_to_cdxml_text, cdxml_text_to_cdx_bytes, cdxml_to_cdx
from chemsmith.layout import assemble_scene
from chemsmith.mcp_server import dispatch_tool
from chemsmith.pipeline import draw_from_ir, verify_file
from chemsmith.recipe import render_recipe
from chemsmith.render.svg_renderer import render_svg_text


def _build_external_chemdraw_cdxml() -> str:
    """Build a realistic desktop-ChemDraw-style CDXML (14.4 BL, outer blue frame, small interior box, mixed colors & fonts)."""
    return (
        '<?xml version="1.0" encoding="UTF-8" ?>\n'
        '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >\n'
        '<CDXML CreationProgram="ChemDraw 22.0" BondLength="14.40" '
        'LabelFont="4" LabelSize="10.0" LabelFace="96" '
        'CaptionFont="4" CaptionSize="10.0" '
        'LineWidth="0.60" BoldWidth="2.00" BondSpacing="18" HashSpacing="2.50" MarginWidth="1.60" '
        'ChainAngle="120" color="3" bgcolor="2" BoundingBox="0 0 600 400">\n'
        "<colortable>\n"
        '  <color r="1.0000" g="1.0000" b="1.0000"/>\n'
        '  <color r="0.0000" g="0.0000" b="0.0000"/>\n'
        '  <color r="0.0000" g="0.2510" b="0.5020"/>\n'
        '  <color r="0.8000" g="0.1000" b="0.1000"/>\n'
        "</colortable>\n"
        "<fonttable>\n"
        '  <font id="4" charset="iso-8859-1" name="Times New Roman"/>\n'
        '  <font id="7" charset="x-mac-roman" name="Symbol"/>\n'
        '  <font id="9" charset="GB2312" name="SimSun"/>\n'
        "</fonttable>\n"
        '<page id="10" BoundingBox="0 0 600 400" Width="600" Height="400" DrawingSpace="pages">\n'
        '  <graphic id="20" Z="1" GraphicType="Rectangle" RectangleType="RoundEdge" CornerRadius="400" '
        'BoundingBox="40 30 560 360" color="4" LineWidth="1.50"/>\n'
        '  <graphic id="21" Z="2" GraphicType="Rectangle" RectangleType="RoundEdge" CornerRadius="300" '
        'BoundingBox="380 80 465 130" color="3" LineWidth="0.80"/>\n'
        '  <t id="22" Z="3" p="422 108" Justification="Center">'
        '<s font="4" size="10.0" color="5">Cat. Box</s></t>\n'
        '  <fragment id="30">\n'
        '    <n id="31" p="120.00 180.00" Z="10"/>\n'
        '    <n id="32" p="132.47 172.80" Z="11"/>\n'
        '    <n id="33" p="144.94 180.00" Z="12"/>\n'
        '    <n id="34" p="144.94 194.40" Z="13"/>\n'
        '    <n id="35" p="132.47 201.60" Z="14"/>\n'
        '    <n id="36" p="120.00 194.40" Z="15"/>\n'
        '    <n id="37" p="157.41 172.80" Z="16" Element="8"/>\n'
        '    <b id="41" Z="20" B="31" E="32" Order="2"/>\n'
        '    <b id="42" Z="21" B="32" E="33"/>\n'
        '    <b id="43" Z="22" B="33" E="34" Order="2"/>\n'
        '    <b id="44" Z="23" B="34" E="35"/>\n'
        '    <b id="45" Z="24" B="35" E="36" Order="2"/>\n'
        '    <b id="46" Z="25" B="36" E="31"/>\n'
        '    <b id="47" Z="26" B="33" E="37"/>\n'
        "  </fragment>\n"
        '  <arrow id="50" Z="30" Tail3D="230 186 0" Head3D="330 186 0" '
        'ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="1000" color="3"/>\n'
        '  <t id="51" Z="31" p="280 174" Justification="Center">'
        '<s font="4" size="10.0" color="4">Condition (</s>'
        '<s font="7" size="10.0" color="4">a</s>'
        '<s font="4" size="10.0" color="5">)-selectivity</s></t>\n'
        '  <t id="52" Z="32" p="280 206" Justification="Center">'
        '<s font="9" size="10.0" color="5">反应条件示例</s></t>\n'
        "</page>\n"
        "</CDXML>\n"
    )


class TestV043ThesisMinimal(unittest.TestCase):
    def test_thesis_minimal_composite_strips_verbose_banners_and_cards(self) -> None:
        """thesis_minimal composite turns '(a) Established Paradigm: ...' into crisp 'a)' with zero outer cards/banners."""
        m1 = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="m1")
        m2 = ir_from_smiles("CO[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="m2")
        intent = DisplayIntent.from_dict({
            "style_pack": "thesis_minimal",
            "scene": {
                "kind": "composite",
                "slide_frame": {"title": "Should Be Suppressed", "border_color": "accent_blue"},
                "blocks": [
                    {
                        "panel_label": "(a) Established Paradigm: Conventional Activation",
                        "mol_indices": [0],
                        "card": {"border_color": "accent_blue", "fill": "soft_blue_bg"},
                        "scene": {"kind": "single"},
                    },
                    {
                        "panel_label": "(b) This Work: Mild Catalytic Activation",
                        "mol_indices": [1],
                        "card": {"border_color": "accent_orange", "fill": "soft_red_bg"},
                        "scene": {"kind": "single"},
                    },
                ],
            },
        })
        sc = assemble_scene([m1, m2], intent)
        cap_texts = [str(c.get("text", "")).strip() for c in sc.captions]
        self.assertIn("a)", cap_texts)
        self.assertIn("b)", cap_texts)
        self.assertFalse(any("Established Paradigm" in t for t in cap_texts), f"Verbose title leaked: {cap_texts}")
        self.assertFalse(any("Should Be Suppressed" in t for t in cap_texts), f"Slide banner leaked: {cap_texts}")
        visible_frames = [fr for fr in sc.frames if not fr.get("layout_only")]
        self.assertEqual(len(visible_frames), 0, f"Expected 0 outer cards/slide banners, got {visible_frames}")

    def test_thesis_minimal_catalytic_cycle_defaults_and_overrides(self) -> None:
        """thesis_minimal catalytic_cycle defaults to 0 boxes, 0 center title, monochrome black arrows; overrides work."""
        m_a = ir_from_smiles("c1ccccc1O", prefix="ca")
        m_b = ir_from_smiles("c1ccccc1OC", prefix="cb")
        base_scene = {
            "kind": "catalytic_cycle",
            "center_label": "Cu(I)/Cu(II)\nCycle",
            "cycle_nodes": [
                {"text": "Cu(I)Ln", "color": "accent_blue"},
                {"mol": 0},
                {"text": "Cu(III)Ln", "color": "accent_orange"},
                {"mol": 1},
            ],
            "steps": [
                {"reagent": "oxidative addition"},
                {"reagent": "transmetalation"},
                {"reagent": "reductive elimination"},
                {"reagent": "turnover"},
            ],
        }

        # Default thesis_minimal: 0 boxes, 0 center title, monochrome black arrows (color_idx == 3)
        sc_min = assemble_scene(
            [m_a, m_b],
            DisplayIntent.from_dict({"style_pack": "thesis_minimal", "scene": base_scene}),
        )
        visible_frames_min = [fr for fr in sc_min.frames if not fr.get("layout_only")]
        self.assertEqual(len(visible_frames_min), 0, f"Expected 0 boxes in thesis_minimal cycle, got {visible_frames_min}")
        caps_min = [str(c.get("text", "")) for c in sc_min.captions]
        self.assertFalse(any("Cu(I)/Cu(II)" in t for t in caps_min), f"Center title should be omitted by default: {caps_min}")
        self.assertGreaterEqual(len(sc_min.arrows), 4)
        for arr in sc_min.arrows:
            self.assertEqual(int(arr.get("color_idx", 3)), 3, f"Expected monochrome black arrow, got {arr}")

        # Explicit overrides: box=True on node + show_center_title=True
        override_scene = {
            **base_scene,
            "show_center_title": True,
            "cycle_nodes": [
                {"text": "Cu(I)Ln", "box": True},
                {"mol": 0},
                {"text": "Cu(III)Ln", "box": False},
                {"mol": 1},
            ],
        }
        sc_ov = assemble_scene(
            [m_a, m_b],
            DisplayIntent.from_dict({"style_pack": "thesis_minimal", "scene": override_scene}),
        )
        visible_frames_ov = [fr for fr in sc_ov.frames if not fr.get("layout_only")]
        self.assertEqual(len(visible_frames_ov), 1, f"Expected exactly 1 boxed node override, got {visible_frames_ov}")
        caps_ov = [str(c.get("text", "")) for c in sc_ov.captions]
        self.assertTrue(any("Cu(I)/Cu(II)" in t for t in caps_ov), f"Expected center title with show_center_title=True: {caps_ov}")

    def test_thesis_minimal_condition_optimization_and_scope_grid_monochrome_three_line(self) -> None:
        """condition_optimization and scope_grid render crisp 3-line monochrome layouts under thesis_minimal."""
        m1 = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="opt1")
        m2 = ir_from_smiles("CO[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="opt2")
        with tempfile.TemporaryDirectory() as tmp:
            res_opt = draw_from_ir(
                [m1, m2],
                Path(tmp) / "opt_min.cdxml",
                intent={
                    "style_pack": "thesis_minimal",
                    "scene": {
                        "kind": "condition_optimization",
                        "arrows": [{"reagent": "Cat. (5 mol%)", "condition": "CH2Cl2, rt"}],
                        "optimization_table": {
                            "headers": ["Entry", "Deviation", "Yield (%)"],
                            "rows": [
                                {"entry": "1", "change": "None", "yield": "92", "optimal": True},
                                {"entry": "2", "change": "THF instead of CH2Cl2", "yield": "45"},
                            ],
                        },
                    },
                },
                emit_svg=True,
                emit_png=False,
            )
            self.assertTrue(res_opt["ok"], f"condition_optimization failed: {res_opt}")
            root_opt = ET.parse(res_opt["cdxml"]).getroot()
            # Three-line table uses horizontal <graphic GraphicType="Line"/> rules, not outer box rectangles
            line_graphics = [
                g for g in root_opt.iter("graphic") if g.attrib.get("GraphicType") == "Line"
            ]
            rect_graphics = [
                g for g in root_opt.iter("graphic") if g.attrib.get("GraphicType") == "Rectangle"
            ]
            self.assertGreaterEqual(len(line_graphics), 3)
            self.assertEqual(len(rect_graphics), 0)

            res_scope = draw_from_ir(
                [m1, m2],
                Path(tmp) / "scope_min.cdxml",
                intent={
                    "style_pack": "thesis_minimal",
                    "scene": {
                        "kind": "scope_grid",
                        "per_row": 2,
                        "show_divider": True,
                        "titles": ["**3a**, 88%", "**3b**, 91%"],
                    },
                },
                emit_svg=True,
                emit_png=False,
            )
            self.assertTrue(res_scope["ok"], f"scope_grid failed: {res_scope}")
            root_sc = ET.parse(res_scope["cdxml"]).getroot()
            rect_sc = [g for g in root_sc.iter("graphic") if g.attrib.get("GraphicType") == "Rectangle"]
            self.assertEqual(len(rect_sc), 0)
            # Yield captions should be monochrome black (color="3")
            yield_spans = [
                s for s in root_sc.iter("s") if s.text and ("88%" in s.text or "91%" in s.text)
            ]
            self.assertEqual(len(yield_spans), 2)
            for sp in yield_spans:
                self.assertEqual(sp.attrib.get("color"), "3")


class TestV043Normalizer(unittest.TestCase):
    def test_normalize_external_cdxml_full_pipeline_cdx_cli_and_mcp(self) -> None:
        """normalize_external_cdxml strips outer frame, keeps interior box, unifies color/font (preserving Symbol & CJK), rescales, crops, roundtrips .cdx, and works via CLI & MCP."""
        self.assertIs(chemsmith.normalize_external_cdxml, normalize_external_cdxml)

        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            in_cdxml = tmp_dir / "external.cdxml"
            in_cdxml.write_text(_build_external_chemdraw_cdxml(), encoding="utf-8")

            # Also test binary .cdx input via roundtrip
            in_cdx = cdxml_to_cdx(in_cdxml, tmp_dir / "external.cdx")
            self.assertTrue(in_cdx.is_file())
            self.assertEqual(in_cdx.read_bytes()[:8], b"VjCD0100")

            # Binary CDX -> CDXML roundtrip preserves benzene + phenol fragment
            rt_xml = cdx_bytes_to_cdxml_text(in_cdx.read_bytes())
            self.assertIn("<fragment", rt_xml)
            self.assertEqual(len(cdxml_text_to_cdx_bytes(rt_xml)[:8]), 8)

            out_cdxml = tmp_dir / "normalized.cdxml"
            rep = normalize_external_cdxml(
                in_cdx,
                out_cdxml,
                strip_outer_frames=True,
                monochrome_text=True,
                font_name="Arial",
                target_bond_length=25.2,
                tight_crop=True,
                margin_pt=12.0,
                write_cdx=True,
                write_svg=True,
                write_png=True,
            )
            self.assertTrue(rep["ok"], f"normalize_external_cdxml failed: {rep}")
            self.assertEqual(rep["removed_frames"], 1, f"Should strip only the outer blue frame: {rep}")
            self.assertGreaterEqual(rep["recolored_texts"], 2)
            self.assertTrue(rep["font_unified"])
            self.assertAlmostEqual(rep["scale_factor"], 25.2 / 14.4, places=2)
            self.assertTrue(Path(rep["outputs"]["cdxml"]).is_file())
            self.assertTrue(Path(rep["outputs"]["cdx"]).is_file())
            self.assertTrue(Path(rep["outputs"]["svg"]).is_file())
            self.assertTrue(Path(rep["outputs"]["png"]).is_file())

            # Inspect normalized XML
            root = ET.parse(out_cdxml).getroot()
            self.assertAlmostEqual(float(root.attrib["BondLength"]), 25.2, places=1)
            # Outer blue frame stripped, small interior Cat. Box preserved
            rects = [g for g in root.iter("graphic") if g.attrib.get("GraphicType") == "Rectangle"]
            self.assertEqual(len(rects), 1, f"Expected small interior box preserved, got {len(rects)} rects")

            # Check font unification: Latin -> Arial, Symbol preserved, CJK preserved
            font_map = {f.attrib["id"]: f.attrib["name"] for f in root.findall("./fonttable/font")}
            arial_ids = {fid for fid, fn in font_map.items() if fn.lower() == "arial"}
            symbol_ids = {fid for fid, fn in font_map.items() if fn.lower() == "symbol"}
            cjk_ids = {fid for fid, fn in font_map.items() if "simsun" in fn.lower() or "yahei" in fn.lower()}
            self.assertTrue(arial_ids, f"Arial missing in fonttable: {font_map}")
            self.assertTrue(symbol_ids, f"Symbol missing in fonttable: {font_map}")
            self.assertTrue(cjk_ids, f"CJK font missing in fonttable: {font_map}")

            # Resolve black color index from colortable
            black_ids = {"0"}
            ct = root.find("colortable")
            if ct is not None:
                for idx_c, c_el in enumerate(ct.findall("color")):
                    if (
                        float(c_el.attrib.get("r", "1")) < 0.05
                        and float(c_el.attrib.get("g", "1")) < 0.05
                        and float(c_el.attrib.get("b", "1")) < 0.05
                    ):
                        black_ids.add(str(idx_c + 2))

            saw_latin = saw_sym = saw_cjk = False
            for s_el in root.iter("s"):
                txt = s_el.text or ""
                fid = s_el.attrib.get("font", "")
                self.assertIn(s_el.attrib.get("color", "3"), black_ids, f"Non-black text span: {txt!r}")
                if "Condition" in txt or "Cat. Box" in txt:
                    self.assertIn(fid, arial_ids, f"Expected Arial on {txt!r}, got {font_map.get(fid)}")
                    saw_latin = True
                elif txt == "a":
                    self.assertIn(fid, symbol_ids, f"Expected Symbol preserved on Greek 'a', got {font_map.get(fid)}")
                    saw_sym = True
                elif "反应条件" in txt:
                    self.assertIn(fid, cjk_ids, f"Expected CJK font preserved on {txt!r}, got {font_map.get(fid)}")
                    saw_cjk = True
            self.assertTrue(saw_latin and saw_sym and saw_cjk)

            # Tight crop verified: bbox_after starts at 0, 0
            self.assertIsNotNone(rep["bbox_after"])
            self.assertEqual(rep["bbox_after"][:2], [0.0, 0.0])

            # Gate 1 + Gate 2 verification passes on normalized file
            ver = verify_file(out_cdxml, expected_smiles="Oc1ccccc1")
            self.assertTrue(ver["ok"], f"Normalized CDXML failed verify_file: {ver}")

            # CLI `normalize --json`
            cli_out = tmp_dir / "cli_norm.cdxml"
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = cli_main([
                    "normalize",
                    str(in_cdxml),
                    "-o",
                    str(cli_out),
                    "--bond-length",
                    "25.2",
                    "--cdx",
                    "--json",
                ])
            self.assertEqual(rc, 0)
            cli_payload = json.loads(buf.getvalue())
            self.assertTrue(cli_payload["ok"])
            self.assertTrue(cli_out.is_file())
            self.assertTrue(cli_out.with_suffix(".cdx").is_file())

            # MCP `normalize_cdxml`
            mcp_out = tmp_dir / "mcp_norm.cdxml"
            mcp_res = dispatch_tool(
                "normalize_cdxml",
                {
                    "input_path": str(in_cdxml),
                    "output_path": str(mcp_out),
                    "target_bond_length": 25.2,
                    "write_svg": True,
                },
            )
            self.assertTrue(mcp_res["ok"], f"MCP normalize_cdxml failed: {mcp_res}")
            self.assertTrue(mcp_out.is_file())
            self.assertTrue(mcp_out.with_suffix(".svg").is_file())


class TestV043UniversalFixes(unittest.TestCase):
    def test_external_cdxml_formula_subscripts_and_headless_arrows(self) -> None:
        """External CDXML plain <s>CCl3</s>/<s>CF3</s> render subscripted '3', and ArrowheadHead='None' renders 0 arrowheads."""
        ext_cdxml = (
            '<?xml version="1.0" encoding="UTF-8" ?>\n'
            '<CDXML BondLength="25.2" LabelFont="3" LabelSize="14.0" color="3" bgcolor="2">\n'
            '<colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>\n'
            '<fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>\n'
            '<page id="1" BoundingBox="0 0 320 220">\n'
            '  <fragment id="2">\n'
            '    <n id="3" p="60 100"/>\n'
            '    <n id="4" p="85 100" NodeType="Fragment"><t p="80 105" Justification="Left"><s font="3" size="14.0">CCl3</s></t></n>\n'
            '    <n id="5" p="60 125" NodeType="Fragment"><t p="55 130" Justification="Left"><s font="3" size="14.0" face="96">CF3</s></t></n>\n'
            '    <n id="6" p="35 100" NodeType="Fragment"><t p="40 105" Justification="Right"><s font="3" size="14.0">NO2</s></t></n>\n'
            '    <n id="7" p="60 75" NodeType="Fragment"><t p="55 80" Justification="Left"><s font="3" size="14.0">CO2Me</s></t></n>\n'
            '    <b id="8" B="3" E="4"/><b id="9" B="3" E="5"/><b id="10" B="3" E="6"/><b id="11" B="3" E="7"/>\n'
            "  </fragment>\n"
            '  <arrow id="20" Tail3D="120 50 0" Head3D="210 50 0" ArrowheadHead="None" ArrowheadType="Solid"/>\n'
            '  <arrow id="21" Tail3D="120 80 0" Head3D="210 80 0" ArrowheadType="None"/>\n'
            '  <arrow id="22" Tail3D="120 110 0" Head3D="210 110 0" ArrowheadHead="None" ArrowheadTail="None" ArrowheadType="Solid"/>\n'
            '  <arrow id="23" Tail3D="120 140 0" Head3D="210 140 0" ArrowheadHead="Full" ArrowheadType="Solid"/>\n'
            '  <arrow id="24" Tail3D="120 170 0" Head3D="210 170 0" ArrowheadHead="None" ArrowheadTail="Full" ArrowheadType="Solid"/>\n'
            "</page>\n"
            "</CDXML>\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "ext_fixes.cdxml"
            p.write_text(ext_cdxml, encoding="utf-8")
            svg_txt = render_svg_text(cdxml_to_vector_doc(p))
            svg_root = ET.fromstring(svg_txt)

            # Collect both positioned rich-line <g class="chem-rich-line"> and plain <text> elements
            text_runs = []
            for el in svg_root.iter():
                if el.tag.endswith("g") and el.attrib.get("class") == "chem-rich-line":
                    children = [c for c in el if c.tag.endswith("text")]
                    if children:
                        base_y = float(children[0].attrib.get("y", "0"))
                        runs = [
                            (c.text or "", float(c.attrib.get("font-size", "14")), float(c.attrib.get("y", "0")) - base_y)
                            for c in children
                        ]
                        text_runs.append(("".join(r[0] for r in runs), runs))
                elif el.tag.endswith("text"):
                    tspans = [sp for sp in el if sp.tag.endswith("tspan")]
                    if tspans:
                        runs = [
                            (sp.text or "", float(sp.attrib.get("font-size", "14")), float(sp.attrib.get("dy", "0")))
                            for sp in tspans
                        ]
                        text_runs.append(("".join(r[0] for r in runs), runs))

            by_full = dict(text_runs)
            self.assertIn("CCl3", by_full)
            self.assertIn("CF3", by_full)
            self.assertIn("O2N", by_full)
            self.assertIn("CO2Me", by_full)
            for key_f, expected_sub in (("CCl3", "3"), ("CF3", "3"), ("O2N", "2"), ("CO2Me", "2")):
                sub_hits = [r for r in by_full[key_f] if r[0] == expected_sub and r[1] < 12.0 and r[2] > 1.0]
                self.assertTrue(sub_hits, f"Expected subscript {expected_sub!r} in {key_f}: {by_full[key_f]}")

            # Only arrows 23 (head=Full) and 24 (tail=Full) should emit arrowhead polygons (0 for arrows 20, 21, 22)
            polys = [el for el in svg_root.iter() if el.tag.endswith("polygon")]
            self.assertEqual(len(polys), 2, f"Expected exactly 2 arrowhead polygons, got {len(polys)}")

        # Also verify our own CDXML writer emits explicit face="32" on both right- and left-facing superatoms
        ir_f = ir_from_smiles("FC(F)(F)c1ccc(C(Cl)(Cl)Cl)cc1")
        with tempfile.TemporaryDirectory() as tmp:
            out_f = Path(tmp) / "super_sub.cdxml"
            res_f = draw_from_ir(ir_f, out_f, emit_svg=True, emit_png=False)
            self.assertTrue(res_f["ok"])
            cdxml_root = ET.parse(out_f).getroot()
            frag_sub_spans = [
                (s.text, s.attrib.get("face"))
                for n in cdxml_root.iter("n")
                if n.attrib.get("NodeType") == "Fragment"
                for s in n.findall("./t/s")
                if s.attrib.get("face") == "32"
            ]
            self.assertGreaterEqual(len(frag_sub_spans), 2, f"Expected face='32' subscripts on CF3/CCl3: {frag_sub_spans}")

    def test_ptfai_donor_default_outward_anti_conformation(self) -> None:
        """PTFAI (-OC(=NPh)CF3) on alpha/beta pyranose donors lays out N-Ph outward away from the sugar ring and passes Gate 1 + Gate 2."""
        cases = [
            ("alpha-smi", ir_from_smiles("O([C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O)C(=Nc1ccccc1)C(F)(F)F"), None),
            ("beta-smi", ir_from_smiles("O([C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O)C(=Nc1ccccc1)C(F)(F)F"), None),
            (
                "alpha-sugar-spec",
                compile_sugar_spec({
                    "sugar": "alpha-D-Glcp",
                    "subs": {"C1": "[*]OC(=Nc1ccccc1)C(F)(F)F", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
                }),
                None,
            ),
            (
                "beta-sugar-spec",
                compile_sugar_spec({
                    "sugar": "beta-D-Glcp",
                    "subs": {"C1": "[*]OC(=Nc1ccccc1)C(F)(F)F", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
                }),
                None,
            ),
            (
                "alpha-sugar-expand-ph",
                compile_sugar_spec({
                    "sugar": "alpha-D-Glcp",
                    "subs": {"C1": "[*]OC(=Nc1ccccc1)C(F)(F)F", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
                }),
                {"abbreviate": {"expand": ["Ph"]}},
            ),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            for name, ir, intent_d in cases:
                with self.subTest(case=name):
                    out_p = Path(tmp) / f"{name}.cdxml"
                    res = draw_from_ir(ir, out_p, intent=intent_d, emit_svg=True, emit_png=False)
                    self.assertTrue(res["ok"], f"{name} failed Gate 1+2: {res}")

                    sc = assemble_scene([ir], DisplayIntent.from_dict(intent_d or {}))
                    mol = sc.molecules[0]
                    n_id = next(nid for nid, nd in mol.nodes.items() if nd.get("element") == 7)
                    n_nd = mol.nodes[n_id]
                    ph_id = next(
                        (bd["e"] if bd["b"] == n_id else bd["b"])
                        for bd in mol.bonds
                        if (bd["b"] == n_id or bd["e"] == n_id) and float(bd.get("order", 1.0)) < 1.5
                    )
                    ph_nd = mol.nodes[ph_id]
                    ang_nph = math.degrees(math.atan2(ph_nd["y"] - n_nd["y"], ph_nd["x"] - n_nd["x"]))
                    # Must point cleanly outward to the right/down-right (+10 deg .. +75 deg), never straight UP (-90 deg) or back left
                    self.assertGreater(ph_nd["x"], n_nd["x"] + 8.0, f"{name}: N-Ph must point outward (+x), got ang={ang_nph:.1f}")
                    self.assertGreater(ang_nph, 0.0, f"{name}: N-Ph should not point up toward sugar ring, got ang={ang_nph:.1f}")
                    self.assertLess(ang_nph, 80.0, f"{name}: N-Ph angle out of expected outward range: {ang_nph:.1f}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
