"""Tests for ChemSmith v0.4.4: architecture slimming, strong-model escape hatches, Gate 2 calibration & precision polish."""

from __future__ import annotations

import asyncio
import importlib.util
import math
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.canvas.vector_doc import (
    VLine,
    VText,
    _compute_double_side_hint,
    _estimate_vtext_glyph_box,
    cdxml_to_vector_doc,
    scene_to_vector_doc,
)
from chemsmith.core import AtomIR, BondIR, ChemIR, DisplayIntent, ir_from_smiles
from chemsmith.core.ir import SCENE_KINDS, ir_from_dict
from chemsmith.gates.geometry_gate import run_geometry_gate
from chemsmith.layout import assemble_scene
from chemsmith.mcp_server import (
    _CHEM_DRAW_KEYS,
    _CHEM_STOICH_KEYS,
    _SCENE_CATALOG,
    _SCENE_KIND_ENUM,
    _STYLE_PACK_ENUM,
    create_server,
    dispatch_tool,
)
from chemsmith.pipeline import draw_from_ir
from chemsmith.recipe import normalize_item_captions, render_recipe
from chemsmith.scaffolds import RING_TEMPLATES


def _segment_intersects_box(
    p1: tuple[float, float],
    p2: tuple[float, float],
    box: tuple[float, float, float, float],
) -> bool:
    """Liang-Barsky segment vs axis-aligned rectangle intersection test."""
    x0, y0, x1, y1 = box
    dx = p2[0] - p1[0]
    dy = p2[1] - p1[1]
    t0, t1 = 0.0, 1.0
    for p, q in (
        (-dx, p1[0] - x0),
        (dx, x1 - p1[0]),
        (-dy, p1[1] - y0),
        (dy, y1 - p1[1]),
    ):
        if abs(p) < 1e-9:
            if q < 0.0:
                return False
        else:
            r = q / p
            if p < 0.0:
                if r > t1:
                    return False
                if r > t0:
                    t0 = r
            else:
                if r < t0:
                    return False
                if r < t1:
                    t1 = r
    return t0 <= t1


def _point_to_box_dist(pt: tuple[float, float], box: tuple[float, float, float, float]) -> float:
    dx = max(box[0] - pt[0], 0.0, pt[0] - box[2])
    dy = max(box[1] - pt[1], 0.0, pt[1] - box[3])
    return math.hypot(dx, dy)


class TestV044SchemaTruth(unittest.TestCase):
    def test_canonical_ring_templates_and_conformer_alias(self) -> None:
        """All canonical RING_TEMPLATES keys are accepted in DisplayIntent and oxocarbenium_conformer aliases to conformer."""
        for key in ("pyranose_oxo_B25_boat", "pyranose_oxo_4H3_sideon", "furanose_oxo_3E"):
            self.assertIn(key, RING_TEMPLATES)
            di = DisplayIntent.from_dict({"conformer": key})
            self.assertEqual(di.conformer, key)
            di_ori = DisplayIntent.from_dict({"orientations": {"pyr_1": {"conformer": key}}})
            self.assertEqual(di_ori.orientations["pyr_1"]["conformer"], key)

        # Every registered RING_TEMPLATES key must be accepted without drift
        for key in RING_TEMPLATES:
            di_all = DisplayIntent.from_dict({"conformer": key})
            self.assertEqual(di_all.conformer, key)

        # Alias normalization: oxocarbenium_conformer -> conformer
        di_alias = DisplayIntent.from_dict({"oxocarbenium_conformer": "pyranose_oxo_B25_boat"})
        self.assertEqual(di_alias.conformer, "pyranose_oxo_B25_boat")
        self.assertEqual(di_alias.oxocarbenium_conformer, "pyranose_oxo_B25_boat")

        di_direct = DisplayIntent(oxocarbenium_conformer="4E")
        self.assertEqual(di_direct.conformer, "4E")

        di_ori_alias = DisplayIntent.from_dict({"orientations": {"pyr_1": {"oxocarbenium_conformer": "4H3_sideon"}}})
        self.assertEqual(di_ori_alias.orientations["pyr_1"]["conformer"], "4H3_sideon")

        sc_norm = normalize_item_captions(
            [{"smiles": "CCO", "oxocarbenium_conformer": "B25"}],
            {"kind": "row"},
        )
        self.assertEqual(sc_norm["per_molecule_intents"][0]["conformer"], "B25")

    def test_mcp_schema_single_source_truth_and_target_scale_mmol(self) -> None:
        """mcp_server advertises canvas, generic_haworth, substituent_legend, thesis_minimal, and target_scale_mmol."""
        self.assertEqual(tuple(_SCENE_KIND_ENUM), SCENE_KINDS)
        self.assertEqual(set(_SCENE_KIND_ENUM), {d["kind"] for d in _SCENE_CATALOG})
        for kind_req in ("canvas", "generic_haworth", "substituent_legend"):
            self.assertIn(kind_req, _SCENE_KIND_ENUM)
        self.assertIn("thesis_minimal", _STYLE_PACK_ENUM)
        self.assertIn("generic_haworth", _CHEM_DRAW_KEYS)
        self.assertIn("style_overrides", _CHEM_DRAW_KEYS)
        self.assertIn("scaffolds", _CHEM_DRAW_KEYS)
        self.assertIn("alkyne_dir", _CHEM_DRAW_KEYS)
        self.assertIn("target_scale_mmol", _CHEM_STOICH_KEYS)

        cat = dispatch_tool("chem_catalog", {"section": "all"})
        self.assertTrue(cat["ok"])
        self.assertIn("thesis_minimal", cat["styles"])
        self.assertEqual(len(cat["templates"]), 37)
        self.assertEqual(len(cat["abbreviations"]), 85)
        self.assertEqual(len(cat["scenes"]), 16)
        scene_names = {s["kind"] for s in cat["scenes"]}
        for kind_req in ("canvas", "generic_haworth", "substituent_legend"):
            self.assertIn(kind_req, scene_names)

        # Functional test for chem_stoich target_scale_mmol alias
        st = dispatch_tool(
            "chem_stoich",
            {
                "entries": [
                    {"name": "PhBr", "role": "limiting", "smiles": "Brc1ccccc1", "equiv": 1.0},
                    {"name": "Styrene", "role": "reactant", "smiles": "C=Cc1ccccc1", "equiv": 1.5},
                ],
                "target_scale_mmol": 2.0,
            },
        )
        self.assertTrue(st["ok"], f"chem_stoich failed: {st}")
        rows = st.get("entries") or st.get("rows") or []
        self.assertEqual(len(rows), 2)
        self.assertAlmostEqual(float(rows[0]["mmol"]), 2.0, places=2)
        self.assertAlmostEqual(float(rows[1]["mmol"]), 3.0, places=2)

        # Live MCP JSON schema check when mcp package is installed
        if importlib.util.find_spec("mcp") is not None:
            from mcp.types import ListToolsRequest

            srv = create_server()
            handler = srv.request_handlers[ListToolsRequest]
            res_tools = asyncio.run(handler(ListToolsRequest(method="tools/list")))
            tools_by_name = {t.name: t for t in res_tools.root.tools}
            draw_props = tools_by_name["chem_draw"].inputSchema["properties"]
            self.assertIn("generic_haworth", draw_props)
            self.assertIn("style_overrides", draw_props)
            self.assertIn("scaffolds", draw_props)
            self.assertIn("alkyne_dir", draw_props)
            for kind_req in ("canvas", "generic_haworth", "substituent_legend"):
                self.assertIn(kind_req, draw_props["kind"]["enum"])
            self.assertIn("thesis_minimal", draw_props["style_pack"]["enum"])
            stoich_props = tools_by_name["chem_stoich"].inputSchema["properties"]
            self.assertIn("target_scale_mmol", stoich_props)
            self.assertIn("draw_workbench", tools_by_name)
            wb_props = tools_by_name["draw_workbench"].inputSchema["properties"]
            self.assertEqual(wb_props["preset"]["enum"], ["auto", "paper", "thesis_a4", "slide_16_9", "custom"])
            op_enum = wb_props["ops"]["items"]["properties"]["op"]["enum"]
            for req_op in (
                "stamp", "clone", "markush", "clear_site", "attach", "set_label",
                "recolor", "dim", "show_terminal_me", "decorate", "flip_h", "flip_v",
                "rotate", "place", "step", "bracket", "arrow", "curved_arrow",
                "text", "divider", "align", "distribute",
            ):
                self.assertIn(req_op, op_enum)
            for req_prop in ("out_cdxml", "emit_cdx", "emit_png", "frame_width_pt", "white_frame"):
                self.assertIn(req_prop, wb_props)

    def test_unified_scene_legend_sphere_def_and_text_def(self) -> None:
        """Unified scene.legend supports both kind='sphere_def' and kind='text_def'."""
        m1 = ir_from_smiles("COc1ccccc1", prefix="a")
        m2 = ir_from_smiles("CCOc1ccccc1", prefix="b")

        with tempfile.TemporaryDirectory() as tmp:
            # 1. sphere_def
            p_sp = Path(tmp) / "legend_sphere.cdxml"
            res_sp = draw_from_ir(
                [m1, m2],
                p_sp,
                intent={
                    "style_pack": "thesis_clean",
                    "scene": {
                        "kind": "scope_grid",
                        "per_row": 2,
                        "titles": ["1a", "1b"],
                        "legend": {
                            "kind": "sphere_def",
                            "label": "Ar",
                            "smiles": "[*]c1ccc(OC)cc1",
                            "fill": "#F5E3E3",
                        },
                    },
                },
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res_sp["ok"], f"sphere_def legend failed: {res_sp}")
            txt_sp = p_sp.read_text(encoding="utf-8")
            self.assertIn('OrbitalType="sShaded"', txt_sp)

            # 2. text_def
            p_tx = Path(tmp) / "legend_text.cdxml"
            res_tx = draw_from_ir(
                [m1, m2],
                p_tx,
                intent={
                    "style_pack": "thesis_clean",
                    "scene": {
                        "kind": "scope_grid",
                        "per_row": 2,
                        "titles": ["1a", "1b"],
                        "legend": {
                            "kind": "text_def",
                            "label": "G =",
                            "smiles": "[*]c1ccc(OC)cc1",
                        },
                    },
                },
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res_tx["ok"], f"text_def legend failed: {res_tx}")
            txt_tx = p_tx.read_text(encoding="utf-8")
            self.assertNotIn('OrbitalType="sShaded"', txt_tx)
            self.assertIn("G =", txt_tx)


class TestV044EscapeHatches(unittest.TestCase):
    def test_escape1_style_overrides(self) -> None:
        """style_overrides sets custom bond_length and label_size directly in emitted CDXML."""
        with tempfile.TemporaryDirectory() as tmp:
            p_out = Path(tmp) / "style_ov.cdxml"
            res = dispatch_tool(
                "chem_draw",
                {
                    "smiles": "CC(=O)Oc1ccccc1",
                    "out_cdxml": str(p_out),
                    "style_pack": "standard_acs",
                    "style_overrides": {"bond_length": 20.0, "label_size": 11.0},
                    "emit_svg": False,
                    "emit_png": False,
                },
            )
            self.assertTrue(res["ok"], f"style_overrides failed: {res}")
            root = ET.fromstring(p_out.read_text(encoding="utf-8"))
            self.assertAlmostEqual(float(root.attrib["BondLength"]), 20.0, places=2)
            self.assertAlmostEqual(float(root.attrib["LabelSize"]), 11.0, places=2)

    def test_escape2_scaffolds_false_and_explicit_atom_coords(self) -> None:
        """scaffolds=False renders flat CoordGen on tetra-O-methyl pyranose; explicit AtomIR(x, y) is preserved."""
        smi_pyr = "CO[C@@H]1O[C@H](COC)[C@@H](OC)[C@H](OC)[C@H]1OC"
        ir_pyr = ir_from_smiles(smi_pyr)

        with tempfile.TemporaryDirectory() as tmp:
            p_chair = Path(tmp) / "pyr_chair.cdxml"
            res_chair = draw_from_ir(ir_pyr, p_chair, emit_svg=False, emit_png=False)
            self.assertTrue(res_chair["ok"], f"default chair failed: {res_chair}")
            self.assertIn('Display="Bold"', p_chair.read_text(encoding="utf-8"))

            p_flat = Path(tmp) / "pyr_flat.cdxml"
            res_flat = draw_from_ir(
                ir_pyr,
                p_flat,
                intent={"scaffolds": False},
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res_flat["ok"], f"scaffolds=False failed: {res_flat}")
            self.assertNotIn('Display="Bold"', p_flat.read_text(encoding="utf-8"))

            # Explicit AtomIR(x, y) coordinates preserved (including ir_from_dict roundtrip)
            raw_ir_dict = {
                "atoms": [
                    {"id": "a0", "element": "C", "x": 0.0, "y": 0.0},
                    {"id": "a1", "element": "C", "x": 1.0, "y": 0.0},
                    {"id": "a2", "element": "C", "x": 1.5, "y": 0.8660254},
                    {"id": "a3", "element": "O", "x": 2.5, "y": 0.8660254},
                ],
                "bonds": [
                    {"id": "b1", "a": "a0", "b": "a1", "order": 1},
                    {"id": "b2", "a": "a1", "b": "a2", "order": 1},
                    {"id": "b3", "a": "a2", "b": "a3", "order": 1},
                ],
            }
            ir_xy = ir_from_dict(raw_ir_dict)
            self.assertEqual(ir_xy.atoms[2].x, 1.5)
            self.assertAlmostEqual(ir_xy.atoms[2].y or 0.0, 0.8660254, places=5)

            sc = assemble_scene([ir_xy], DisplayIntent())
            bl = float(sc.style["bond_length"])
            nodes = sc.molecules[0].nodes
            p0 = (nodes["a0"]["x"], nodes["a0"]["y"])
            p1 = (nodes["a1"]["x"], nodes["a1"]["y"])
            p2 = (nodes["a2"]["x"], nodes["a2"]["y"])
            p3 = (nodes["a3"]["x"], nodes["a3"]["y"])
            self.assertAlmostEqual(p1[0] - p0[0], 1.0 * bl, delta=0.05)
            self.assertAlmostEqual(p1[1] - p0[1], 0.0, delta=0.05)
            self.assertAlmostEqual(p2[0] - p1[0], 0.5 * bl, delta=0.05)
            self.assertAlmostEqual(p2[1] - p1[1], 0.8660254 * bl, delta=0.05)
            self.assertAlmostEqual(p3[0] - p2[0], 1.0 * bl, delta=0.05)
            self.assertAlmostEqual(p3[1] - p2[1], 0.0, delta=0.05)

            p_xy = Path(tmp) / "explicit_xy.cdxml"
            res_xy = draw_from_ir(ir_xy, p_xy, emit_svg=False, emit_png=False)
            self.assertTrue(res_xy["ok"], f"explicit AtomIR(x, y) failed: {res_xy}")

    def test_escape3_freeform_canvas_blocks_and_arrows(self) -> None:
        """Freeform scene.kind='canvas' places blocks at exact (x_bl, y_bl) and connects arrows cleanly."""
        recipe = {
            "style_pack": "thesis_clean",
            "scene": {
                "kind": "canvas",
                "blocks": [
                    {"smiles": "c1ccccc1", "x_bl": 0.0, "y_bl": 0.0, "anchor": "center", "title": "Start"},
                    {"smiles": "Brc1ccccc1", "x_bl": 8.0, "y_bl": 0.0, "anchor": "center", "title": "End"},
                    {"text": "Freeform Canvas Note", "x_bl": 4.0, "y_bl": -3.2, "anchor": "center"},
                ],
                "arrows": [
                    {"from": 0, "to": 1, "reagent": "Br2", "condition": "FeBr3"},
                    {"from_bl": [1.5, 3.2], "to_bl": [6.5, 3.2], "label": "alt path", "dashed": True},
                ],
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            p_cv = Path(tmp) / "canvas.cdxml"
            res = render_recipe(recipe, out_cdxml=p_cv, emit_svg=True, emit_png=False)
            self.assertTrue(res["ok"], f"canvas scene failed: {res}")
            root = ET.fromstring(p_cv.read_text(encoding="utf-8"))
            bl = float(root.attrib["BondLength"])
            frags = root.findall(".//page/fragment")
            self.assertEqual(len(frags), 2)
            xs0 = [float(n.attrib["p"].split()[0]) for n in frags[0].findall("n") if "p" in n.attrib]
            xs1 = [float(n.attrib["p"].split()[0]) for n in frags[1].findall("n") if "p" in n.attrib]
            cx0, cx1 = sum(xs0) / len(xs0), sum(xs1) / len(xs1)
            self.assertAlmostEqual((cx1 - cx0) / bl, 8.0, delta=0.8)
            arrows = root.findall(".//arrow")
            self.assertGreaterEqual(len(arrows), 2)
            txt_all = p_cv.read_text(encoding="utf-8")
            for tok in ("Freeform Canvas Note", "Br", "alt path"):
                self.assertIn(tok, txt_all)

    def test_escape4_generic_annotations_text_line_box_arrow(self) -> None:
        """Generic text, line, box, and arrow annotations work end-to-end in apply_annotations."""
        ir = ir_from_smiles("c1ccccc1")
        anns = [
            {"kind": "text", "text": "Key Intermediate", "x_bl": 0.0, "y_bl": -2.8, "bold": True, "size": 12.0},
            {"kind": "line", "from_bl": [-2.5, 2.8], "to_bl": [2.5, 2.8], "dashed": True, "width": 1.2},
            {"kind": "box", "target": 0, "pad_bl": 0.55, "rounded": True, "fill": "#F3F6FA", "color": "#2B5B84"},
            {"kind": "arrow", "from_bl": [3.0, 0.0], "to_bl": [5.5, 0.0], "label": "hν", "double_headed": True},
        ]
        sc = assemble_scene([ir], DisplayIntent.from_dict({"annotations": anns}))
        self.assertTrue(any("Key Intermediate" in str(c.get("text", "")) for c in sc.captions))
        self.assertTrue(any("hν" in str(c.get("text", "")) for c in sc.captions))
        self.assertGreaterEqual(len(sc.dividers), 1)
        self.assertGreaterEqual(len(sc.frames), 2)  # filled + stroked rect
        self.assertGreaterEqual(len(sc.arrows), 1)

        with tempfile.TemporaryDirectory() as tmp:
            p_ann = Path(tmp) / "generic_anns.cdxml"
            res = draw_from_ir(
                ir,
                p_ann,
                intent={"style_pack": "thesis_clean", "annotations": anns},
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res["ok"], f"generic annotations failed: {res}")


def _wrap_cdxml(body: str, *, bl: float = 25.20, width: float = 360.0, height: float = 200.0) -> str:
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<CDXML BondLength="{bl:.2f}" LabelSize="12.0" LineWidth="1.20">\n'
        "  <colortable>\n"
        '    <color r="1.0" g="1.0" b="1.0"/>\n'
        '    <color r="0.0" g="0.0" b="0.0"/>\n'
        "  </colortable>\n"
        "  <fonttable>\n"
        '    <font id="3" charset="iso-8859-1" name="Arial"/>\n'
        "  </fonttable>\n"
        f'  <page id="1" Width="{width:.0f}" Height="{height:.0f}">\n'
        f"{body}\n"
        "  </page>\n"
        "</CDXML>\n"
    )


class TestV044Gate2Calibration(unittest.TestCase):
    def test_dashed_ts_bond_145bl_and_170deg_diaryl_ether_pass_zero_errors(self) -> None:
        """Dashed 1.45 BL TS bond and 170-deg Ph-O-Ph diaryl ether pass Gate 2 with 0 errors."""
        bl = 25.2
        with tempfile.TemporaryDirectory() as tmp:
            # 1. Dashed 1.45 BL TS bond
            ts_len = 1.45 * bl
            p_ts = Path(tmp) / "ts_145bl.cdxml"
            p_ts.write_text(
                _wrap_cdxml(
                    f"""    <fragment id="2">
      <n id="10" p="100.00 100.00"/>
      <n id="11" p="{100.00 + ts_len:.2f} 100.00" Element="35"/>
      <b id="20" B="10" E="11" Display="Dash"/>
    </fragment>""",
                    bl=bl,
                    width=300,
                    height=200,
                ),
                encoding="utf-8",
            )
            g2_ts = run_geometry_gate(p_ts)
            self.assertTrue(g2_ts["ok"], f"1.45 BL dashed TS bond should pass Gate 2: {g2_ts}")
            self.assertEqual(g2_ts["errors"], [])

            # 2. 170-deg Ph-O-Ph diaryl ether (neither ring is sugar-like -> zero glycosidic_bridge_linear error)
            # Construct two regular hexagons attached to O at (200, 100) with C1-O-C1' = 170 deg
            ox, oy = 200.0, 100.0
            a_left = math.radians(175.0)
            a_right = math.radians(5.0)
            lc = (ox + bl * math.cos(a_left), oy + bl * math.sin(a_left))
            rc = (ox + bl * math.cos(a_right), oy + bl * math.sin(a_right))

            def _hex_pts(c_attach: tuple[float, float], out_rad: float) -> list[tuple[float, float]]:
                cx = c_attach[0] + bl * math.cos(out_rad)
                cy = c_attach[1] + bl * math.sin(out_rad)
                base = out_rad + math.pi
                return [
                    (cx + bl * math.cos(base + k * math.pi / 3.0), cy + bl * math.sin(base + k * math.pi / 3.0))
                    for k in range(6)
                ]

            l_pts = _hex_pts(lc, a_left)
            r_pts = _hex_pts(rc, a_right)
            nodes_xml = [f'<n id="100" p="{ox:.2f} {oy:.2f}" Element="8"/>']
            bonds_xml = ['<b id="200" B="100" E="101"/>', '<b id="201" B="100" E="111"/>']
            bid = 202
            for idx, (px, py) in enumerate(l_pts):
                nodes_xml.append(f'<n id="{101 + idx}" p="{px:.2f} {py:.2f}"/>')
            for k in range(6):
                ord_attr = ' Order="2"' if k % 2 == 0 else ""
                bonds_xml.append(f'<b id="{bid}" B="{101 + k}" E="{101 + ((k + 1) % 6)}"{ord_attr}/>')
                bid += 1
            for idx, (px, py) in enumerate(r_pts):
                nodes_xml.append(f'<n id="{111 + idx}" p="{px:.2f} {py:.2f}"/>')
            for k in range(6):
                ord_attr = ' Order="2"' if k % 2 == 0 else ""
                bonds_xml.append(f'<b id="{bid}" B="{111 + k}" E="{111 + ((k + 1) % 6)}"{ord_attr}/>')
                bid += 1

            p_ph = Path(tmp) / "ph_o_ph_170.cdxml"
            p_ph.write_text(
                _wrap_cdxml(
                    f"""    <fragment id="2">
      {' '.join(nodes_xml)}
      {' '.join(bonds_xml)}
    </fragment>""",
                    bl=bl,
                    width=420,
                    height=220,
                ),
                encoding="utf-8",
            )
            g2_ph = run_geometry_gate(p_ph)
            self.assertTrue(g2_ph["ok"], f"170-deg Ph-O-Ph must pass Gate 2 cleanly: {g2_ph}")
            self.assertEqual(g2_ph["errors"], [])

    def test_upside_down_pyranose_chair_is_soft_warning(self) -> None:
        """rotate_deg=180 pyranose chair emits upside_down_pyranose_chair as soft WARNING, not hard ERROR."""
        ir_glc = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
        with tempfile.TemporaryDirectory() as tmp:
            p_inv = Path(tmp) / "rot180_glc.cdxml"
            res = draw_from_ir(
                ir_glc,
                p_inv,
                intent={
                    "style_pack": "thesis_clean",
                    "orientations": {"pyr_1": {"rotate_deg": 180}},
                },
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res["ok"], f"rotate_deg=180 chair should not hard-fail Gate 2: {res}")
            g2 = run_geometry_gate(p_inv)
            self.assertTrue(g2["ok"])
            self.assertFalse(any(e["code"] == "upside_down_pyranose_chair" for e in g2["errors"]))
            self.assertTrue(
                any(w["code"] == "upside_down_pyranose_chair" for w in g2["warnings"]),
                f"Expected upside_down_pyranose_chair warning, got warnings={g2['warnings']}",
            )

    def test_inconsistent_peer_text_style_warning_vs_stacked_title_subtitle(self) -> None:
        """inconsistent_peer_text_style warns on parallel mismatched captions and stays silent on stacked title+subtitle."""
        with tempfile.TemporaryDirectory() as tmp:
            p_peer = Path(tmp) / "peer_mismatch.cdxml"
            p_peer.write_text(
                _wrap_cdxml(
                    """    <t id="10" p="80.0 90.0" Justification="Center"><s font="3" size="12.0" face="1">Pathway A</s></t>
    <t id="11" p="200.0 90.0" Justification="Center"><s font="3" size="10.5" face="0">Pathway B</s></t>""",
                    width=360,
                    height=160,
                ),
                encoding="utf-8",
            )
            g2_peer = run_geometry_gate(p_peer)
            self.assertTrue(g2_peer["ok"], f"peer mismatch should only warn, not error: {g2_peer}")
            self.assertEqual(g2_peer["errors"], [])
            self.assertTrue(
                any(w["code"] == "inconsistent_peer_text_style" for w in g2_peer["warnings"]),
                f"Expected inconsistent_peer_text_style warning, got {g2_peer['warnings']}",
            )

            p_stack = Path(tmp) / "stacked_title_sub.cdxml"
            p_stack.write_text(
                _wrap_cdxml(
                    """    <t id="10" p="150.0 80.0" Justification="Center"><s font="3" size="12.0" face="1">Main Title</s></t>
    <t id="11" p="150.0 95.0" Justification="Center"><s font="3" size="10.5" face="0">Yield 92%</s></t>""",
                    width=300,
                    height=160,
                ),
                encoding="utf-8",
            )
            g2_stack = run_geometry_gate(p_stack)
            self.assertTrue(g2_stack["ok"], f"stacked title+subtitle failed Gate 2: {g2_stack}")
            self.assertFalse(
                any(w["code"] == "inconsistent_peer_text_style" for w in g2_stack["warnings"]),
                f"Stacked title+subtitle must not trigger inconsistent_peer_text_style: {g2_stack['warnings']}",
            )


class TestV044RendererAndGeometryPrecision(unittest.TestCase):
    def test_explicit_o_and_vertical_p_double_paren_o_trimming(self) -> None:
        """Explicit <n Element='8'><t><s>O</s></t></n> and vertical P=(O) bonds keep >= 1.8 pt ink gap with zero piercing."""
        cdxml_txt = _wrap_cdxml(
            """    <fragment id="2">
      <n id="10" p="80.00 100.00"/>
      <n id="11" p="105.20 100.00" Element="8"><t><s font="3" size="12.0">O</s></t></n>
      <b id="20" B="10" E="11"/>
    </fragment>
    <fragment id="3">
      <n id="30" p="190.00 125.20" Element="15"><t><s font="3" size="12.0">P</s></t></n>
      <n id="31" p="190.00 100.00" Element="8"><t><s font="3" size="12.0">(O)</s></t></n>
      <b id="40" B="30" E="31" Order="2"/>
    </fragment>""",
            width=300,
            height=200,
        )
        with tempfile.TemporaryDirectory() as tmp:
            p_trim = Path(tmp) / "trim_explicit_o.cdxml"
            p_trim.write_text(cdxml_txt, encoding="utf-8")
            vdoc = cdxml_to_vector_doc(p_trim)
        vtexts = [it for it in vdoc.items if isinstance(it, VText)]
        vlines = [it for it in vdoc.items if isinstance(it, VLine)]
        self.assertEqual(len(vtexts), 3)  # O, P, (O)
        self.assertEqual(len(vlines), 3)  # 1 single C-O + 2 parallel P=(O) strokes

        gboxes: dict[str, tuple[float, float, float, float]] = {}
        for vt in vtexts:
            txt = "".join(r.text for ln in vt.lines for r in ln).strip()
            gbox = _estimate_vtext_glyph_box(vt.lines, vt.align, vt.x, vt.y, 12.0)
            self.assertIsNotNone(gbox)
            assert gbox is not None
            gboxes[txt] = gbox

        self.assertIn("O", gboxes)
        self.assertIn("P", gboxes)
        self.assertIn("(O)", gboxes)

        for vl in vlines:
            p1 = (vl.x1, vl.y1)
            p2 = (vl.x2, vl.y2)
            for lbl, gbox in gboxes.items():
                self.assertFalse(
                    _segment_intersects_box(p1, p2, gbox),
                    f"Bond line {p1}->{p2} pierced glyph '{lbl}' box {gbox}",
                )
            # Check vertical P=(O) strokes maintain >= 1.8 pt ink-to-ink gap from both (O) and P
            if abs(vl.x1 - vl.x2) < 1.0:
                y_top = min(vl.y1, vl.y2)
                y_bot = max(vl.y1, vl.y2)
                gap_top = y_top - gboxes["(O)"][3] - 0.5 * vl.width
                gap_bot = gboxes["P"][1] - y_bot - 0.5 * vl.width
                self.assertGreaterEqual(gap_top, 1.8, f"Vertical P=(O) top ink gap too tight: {gap_top:.2f} pt")
                self.assertGreaterEqual(gap_bot, 1.8, f"Vertical P=(O) bottom ink gap too tight: {gap_bot:.2f} pt")
            else:
                # Horizontal C-O single bond keeps >= 1.8 pt ink gap from explicit O
                d_end = _point_to_box_dist(p2, gboxes["O"]) - 0.5 * vl.width
                self.assertGreaterEqual(d_end, 1.8, f"Explicit O ink gap too tight: {d_end:.2f} pt")

    def test_folded_pseudoring_terminal_cc_biased_inward(self) -> None:
        """Folded pseudo-ring terminal C=C double bond biases its parallel stroke strictly inward."""
        pts = {
            "o0": (0.0, 45.0),
            "c1": (25.0, 45.0),
            "c2": (38.0, 22.0),
            "c3": (25.0, 0.0),
            "c4": (0.0, 0.0),
            "c5": (-25.0, 0.0),
        }
        adj = {
            "o0": ["c1"],
            "c1": ["o0", "c2"],
            "c2": ["c1", "c3"],
            "c3": ["c2", "c4"],
            "c4": ["c3", "c5"],
            "c5": ["c4"],
        }
        elems = {"o0": 8, "c1": 6, "c2": 6, "c3": 6, "c4": 6, "c5": 6}
        p1, p2 = pts["c4"], pts["c5"]
        # Vector p1->p2 is (-25, 0), so left normal n = (-dy, dx)/L = (0, -1) (UP, -y).
        # Concave fold interior (o0, c1, c2) sits at +y (DOWN), so hint must be -1.0 (along +y)!
        hint = _compute_double_side_hint(
            2.0,
            "",
            "c4",
            "c5",
            p1,
            p2,
            adj,
            lambda nid: pts[nid],
            bond_orders={("c4", "c5"): 2.0, ("c5", "c4"): 2.0},
            elements=elems,
        )
        self.assertEqual(hint, -1.0, f"Expected inward (+y) double-bond hint -1.0, got {hint}")

        # Verify end-to-end via scene_to_vector_doc using explicit AtomIR(x, y)
        ir_fold = ChemIR(
            atoms=[
                AtomIR("o0", "O", x=0.0, y=45.0),
                AtomIR("c1", "C", x=25.0, y=45.0),
                AtomIR("c2", "C", x=38.0, y=22.0),
                AtomIR("c3", "C", x=25.0, y=0.0),
                AtomIR("c4", "C", x=0.0, y=0.0),
                AtomIR("c5", "C", x=-25.0, y=0.0),
            ],
            bonds=[
                BondIR("b1", "o0", "c1", order=1),
                BondIR("b2", "c1", "c2", order=1),
                BondIR("b3", "c2", "c3", order=1),
                BondIR("b4", "c3", "c4", order=1),
                BondIR("b5", "c4", "c5", order=2),
            ],
        )
        sc = assemble_scene([ir_fold], DisplayIntent())
        vdoc = scene_to_vector_doc(sc)
        horiz_lines = [
            it for it in vdoc.items
            if isinstance(it, VLine) and abs(it.y1 - it.y2) < 0.5 and abs(it.x2 - it.x1) > 10.0
        ]
        # Isolate the leftmost top horizontal bond (C4=C5): its 2 parallel strokes must put the shorter offset stroke at larger y (+y inward)
        min_x = min(min(ln.x1, ln.x2) for ln in horiz_lines)
        c4c5_lines = [ln for ln in horiz_lines if min(ln.x1, ln.x2) < min_x + 12.0]
        self.assertEqual(len(c4c5_lines), 2, f"Expected 2 strokes for terminal C=C, got {c4c5_lines}")
        c4c5_by_len = sorted(c4c5_lines, key=lambda ln: abs(ln.x2 - ln.x1))
        short_offset, full_main = c4c5_by_len[0], c4c5_by_len[1]
        self.assertGreater(
            short_offset.y1,
            full_main.y1 + 2.0,
            f"Expected shorter offset stroke strictly inward (+y > main), got offset={short_offset.y1:.2f} vs main={full_main.y1:.2f}",
        )

    def test_12_orthoester_anticollinearity(self) -> None:
        """1,2-orthoester ketal substituents stay >= 22 deg clear of upper O-Ck ring-bond extensions."""
        ir_oe = ir_from_smiles("CO[C@]1(C)O[C@@H]2[C@@H](O)[C@H](O)[C@H](CO)O[C@@H]2O1")
        with tempfile.TemporaryDirectory() as tmp:
            p_oe = Path(tmp) / "orthoester.cdxml"
            res = draw_from_ir(ir_oe, p_oe, emit_svg=False, emit_png=False)
            self.assertTrue(res["ok"], f"1,2-orthoester failed: {res}")

            root = ET.fromstring(p_oe.read_text(encoding="utf-8"))
            frag = root.find(".//fragment")
            assert frag is not None
            nodes: dict[str, tuple[float, float, int]] = {}
            for n in frag.findall("n"):
                if "p" not in n.attrib:
                    continue
                x, y = (float(v) for v in n.attrib["p"].split())
                nodes[n.attrib["id"]] = (x, y, int(n.attrib.get("Element", "6")))
            adj: dict[str, list[str]] = {nid: [] for nid in nodes}
            for b in frag.findall("b"):
                u, v = b.attrib["B"], b.attrib["E"]
                if u in adj and v in adj:
                    adj[u].append(v)
                    adj[v].append(u)

            # Locate orthoester ketal carbon Ck: Element=6, degree 4, bonded to 2 ring-O (deg 2) + 2 exocyclic subs
            ck_id = None
            ring_os: list[str] = []
            exo_subs: list[str] = []
            for nid, (_, _, el) in nodes.items():
                if el != 6 or len(adj[nid]) != 4:
                    continue
                nbs_o_ring = [nb for nb in adj[nid] if nodes[nb][2] == 8 and len(adj[nb]) == 2]
                if len(nbs_o_ring) == 2:
                    ck_id = nid
                    ring_os = nbs_o_ring
                    exo_subs = [nb for nb in adj[nid] if nb not in ring_os]
                    break
            self.assertIsNotNone(ck_id, "Could not locate 1,2-orthoester ketal carbon Ck")
            assert ck_id is not None and len(exo_subs) == 2

            pck = nodes[ck_id][:2]
            ext_angles = [
                math.degrees(math.atan2(pck[1] - nodes[ro][1], pck[0] - nodes[ro][0]))
                for ro in ring_os
            ]
            sub_angles = [
                math.degrees(math.atan2(nodes[sb][1] - pck[1], nodes[sb][0] - pck[0]))
                for sb in exo_subs
            ]
            min_sep = min(
                abs(((sa - ea + 180.0) % 360.0) - 180.0)
                for sa in sub_angles
                for ea in ext_angles
            )
            self.assertGreaterEqual(
                min_sep,
                22.0,
                f"1,2-orthoester ketal substituents too close to ring-bond extension: min_sep={min_sep:.1f} deg",
            )

    def test_abz_alkyne_dir_up_vs_down(self) -> None:
        """Unfolded ABz ester obeys alkyne_dir='up' vs 'down' while passing Gate 1 + Gate 2."""
        smi_abz = (
            "O=C(O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1)"
            "c1ccccc1C#Cc1ccccc1"
        )
        ir_abz = ir_from_smiles(smi_abz)

        def _alkyne_rel_y(cdxml_path: Path) -> float:
            root = ET.fromstring(cdxml_path.read_text(encoding="utf-8"))
            frag = root.find(".//fragment")
            assert frag is not None
            nodes = {
                n.attrib["id"]: tuple(float(v) for v in n.attrib["p"].split())
                for n in frag.findall("n")
                if "p" in n.attrib
            }
            adj: dict[str, list[str]] = {nid: [] for nid in nodes}
            triple_bond = None
            for b in frag.findall("b"):
                u, v = b.attrib["B"], b.attrib["E"]
                if u in adj and v in adj:
                    adj[u].append(v)
                    adj[v].append(u)
                if b.attrib.get("Order") == "3":
                    triple_bond = (u, v)
            assert triple_bond is not None
            c_a, c_b = triple_bond
            y_alk = 0.5 * (nodes[c_a][1] + nodes[c_b][1])
            # Find the aryl ring attached to the ortho-benzoate side (has a carbonyl C=O neighbor on ortho carbon)
            # Measure against the centroid of the adjacent 6-membered ring sharing the benzoate carbonyl
            order_map: dict[tuple[str, str], str] = {}
            for b in frag.findall("b"):
                order_map[(b.attrib["B"], b.attrib["E"])] = b.attrib.get("Order", "1")
                order_map[(b.attrib["E"], b.attrib["B"])] = b.attrib.get("Order", "1")
            ph_y = None
            for end_c in (c_a, c_b):
                for nb in adj[end_c]:
                    if nb in (c_a, c_b):
                        continue
                    # BFS/DFS 6-cycle from nb
                    ring_atoms: set[str] = set()

                    def _find6(path: list[str]) -> None:
                        if ring_atoms:
                            return
                        cur = path[-1]
                        if len(path) == 6:
                            if path[0] in adj[cur]:
                                ring_atoms.update(path)
                            return
                        for nx in adj[cur]:
                            if nx not in path and nx not in (c_a, c_b):
                                _find6(path + [nx])

                    _find6([nb])
                    if ring_atoms:
                        has_carbonyl = any(
                            order_map.get((ra, ex)) == "1"
                            and any(order_map.get((ex, ex2)) == "2" for ex2 in adj[ex] if ex2 != ra)
                            for ra in ring_atoms
                            for ex in adj[ra]
                            if ex not in ring_atoms and ex not in (c_a, c_b)
                        )
                        if has_carbonyl:
                            ph_y = sum(nodes[ra][1] for ra in ring_atoms) / 6.0
                            break
                if ph_y is not None:
                    break
            assert ph_y is not None
            return y_alk - ph_y

        with tempfile.TemporaryDirectory() as tmp:
            p_up = Path(tmp) / "abz_up.cdxml"
            res_up = draw_from_ir(
                ir_abz,
                p_up,
                intent={"style_pack": "thesis_clean", "alkyne_dir": "up"},
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res_up["ok"], f"ABz alkyne_dir='up' failed: {res_up}")

            p_dn = Path(tmp) / "abz_down.cdxml"
            res_dn = draw_from_ir(
                ir_abz,
                p_dn,
                intent={"style_pack": "thesis_clean", "alkyne_dir": "down"},
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res_dn["ok"], f"ABz alkyne_dir='down' failed: {res_dn}")

            dy_up = _alkyne_rel_y(p_up)
            dy_dn = _alkyne_rel_y(p_dn)
            self.assertLess(dy_up, 0.0, f"alkyne_dir='up' should place C#C above phenyl centroid (dy={dy_up:.2f})")
            self.assertGreater(dy_dn, 0.0, f"alkyne_dir='down' should place C#C below phenyl centroid (dy={dy_dn:.2f})")

    def test_skill_md_slimmed_word_count(self) -> None:
        """Progressive-disclosure SKILL.md stays a concise navigation card (<= 450 words, <= 50 lines)."""
        text = (ROOT / "SKILL.md").read_text(encoding="utf-8")
        words = text.split()
        lines = text.splitlines()
        self.assertGreaterEqual(len(words), 180)
        self.assertLessEqual(len(words), 450, f"SKILL.md bloated to {len(words)} words (limit 450)")
        self.assertLessEqual(len(lines), 50, f"SKILL.md bloated to {len(lines)} lines (limit 50)")


if __name__ == "__main__":
    unittest.main(verbosity=2)
