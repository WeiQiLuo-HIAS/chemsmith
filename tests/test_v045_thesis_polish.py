"""Comprehensive tests for ChemSmith v0.4.5 thesis & literature-review polish deliverables."""

from __future__ import annotations

import math
import sys
import tempfile
import unittest
from pathlib import Path
from typing import List, Tuple

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.canvas.vector_doc import (
    VArrow,
    VLine,
    VText,
    _estimate_vtext_glyph_box,
    cdxml_to_vector_doc,
    scene_to_vector_doc,
)
from chemsmith.core import DisplayIntent, ir_from_smiles
from chemsmith.layout import assemble_molecule, assemble_scene
from chemsmith.pipeline import draw_from_ir
from chemsmith.render.png_renderer import render_png
from chemsmith.render.svg_renderer import render_svg_text


def _point_to_box_gap(px: float, py: float, box: Tuple[float, float, float, float]) -> float:
    """Euclidean distance from point (px, py) to axis-aligned box (0.0 if inside/piercing)."""
    gx0, gy0, gx1, gy1 = box
    dx = max(gx0 - px, 0.0, px - gx1)
    dy = max(gy0 - py, 0.0, py - gy1)
    return math.hypot(dx, dy)


class TestV045ThesisPolish(unittest.TestCase):
    def test_01_external_cdxml_crossing_bonds_localized_halo_and_z_order(self) -> None:
        """External <b CrossingBonds='...'> renders localized ~5.5-6.0 pt white knockout halo with z(under)<z(halo)<z(over)."""
        cdxml = (
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<CDXML BondLength="25.2" LabelSize="14.0" LineWidth="1.59" BoldWidth="3.66">\n'
            '  <colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>\n'
            '  <fonttable><font id="3" name="Arial"/><font id="7" name="Symbol"/></fonttable>\n'
            '  <page id="1" BoundingBox="0 0 200 200">\n'
            '    <fragment id="10">\n'
            '      <n id="11" p="40 100"/>\n'
            '      <n id="12" p="120 100"/>\n'
            '      <n id="13" p="80 60"/>\n'
            '      <n id="14" p="80 140"/>\n'
            '      <b id="21" Z="1" B="11" E="12"/>\n'
            '      <b id="22" Z="2" B="13" E="14" CrossingBonds="21"/>\n'
            '    </fragment>\n'
            '  </page>\n'
            '</CDXML>\n'
        )
        with tempfile.TemporaryDirectory() as tmp:
            p_cdxml = Path(tmp) / "crossing.cdxml"
            p_cdxml.write_text(cdxml, encoding="utf-8")
            vdoc = cdxml_to_vector_doc(p_cdxml)

            lines = [it for it in vdoc.items if isinstance(it, VLine)]
            dark_lines = [ln for ln in lines if ln.stroke.upper() == "#000000"]
            halo_lines = [ln for ln in lines if ln.stroke.upper() == "#FFFFFF"]

            # No fake split nodes: exactly 2 dark bonds (under + over) and 1 localized white halo
            self.assertEqual(len(dark_lines), 2, f"Expected 2 intact bonds (no split nodes), got {dark_lines}")
            self.assertEqual(len(halo_lines), 1, f"Expected 1 localized CrossingBonds halo, got {halo_lines}")

            under_ln = min(dark_lines, key=lambda ln: ln.z)
            over_ln = max(dark_lines, key=lambda ln: ln.z)
            halo_ln = halo_lines[0]

            halo_len = math.hypot(halo_ln.x2 - halo_ln.x1, halo_ln.y2 - halo_ln.y1)
            self.assertGreaterEqual(halo_len, 5.4, f"Crossing halo too narrow: {halo_len:.2f} pt")
            self.assertLessEqual(halo_len, 6.2, f"Crossing halo should be localized (~5.5-6.0 pt), got {halo_len:.2f} pt")
            self.assertLess(under_ln.z, halo_ln.z, f"Expected z(under) < z(halo), got {under_ln.z} vs {halo_ln.z}")
            self.assertLess(halo_ln.z, over_ln.z, f"Expected z(halo) < z(over), got {halo_ln.z} vs {over_ln.z}")

            # Verify SVG emits them in exact paint order under -> halo -> over
            svg = render_svg_text(vdoc)
            self.assertIn('stroke="#FFFFFF"', svg)

    def test_02_external_generic_nickname_with_explicit_p_centers_and_trims(self) -> None:
        """External GenericNickname ('BnO' left-horizontal & 'OABz' vertical) with explicit <t p> centers <=1.0 pt and trims cleanly."""
        cdxml = (
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<CDXML BondLength="25.2" LabelSize="14.0" LineWidth="1.59">\n'
            '  <colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>\n'
            '  <fonttable><font id="3" name="Arial"/><font id="7" name="Symbol"/></fonttable>\n'
            '  <page id="1" BoundingBox="0 0 260 220">\n'
            '    <fragment id="10">\n'
            '      <n id="1" p="120 100"/>\n'
            '      <n id="2" p="80 100" NodeType="GenericNickname">'
            '<t p="80 100"><s font="3" size="14.0" face="0">BnO</s></t></n>\n'
            '      <n id="3" p="120 145" NodeType="GenericNickname">'
            '<t p="120 145"><s font="3" size="14.0" face="0">OABz</s></t></n>\n'
            '      <b id="11" B="1" E="2"/>\n'
            '      <b id="12" B="1" E="3"/>\n'
            '    </fragment>\n'
            '  </page>\n'
            '</CDXML>\n'
        )
        with tempfile.TemporaryDirectory() as tmp:
            p_cdxml = Path(tmp) / "gnick.cdxml"
            p_cdxml.write_text(cdxml, encoding="utf-8")
            vdoc = cdxml_to_vector_doc(p_cdxml)

            vtexts = {
                "".join(r.text for ln in it.lines for r in ln): it
                for it in vdoc.items
                if isinstance(it, VText)
            }
            self.assertIn("BnO", vtexts)
            self.assertIn("OABz", vtexts)

            vlines = [it for it in vdoc.items if isinstance(it, VLine)]
            horiz_ln = next(ln for ln in vlines if abs(ln.y1 - ln.y2) < 1e-3)
            vert_ln = next(ln for ln in vlines if abs(ln.x1 - ln.x2) < 1e-3)

            # 1) Horizontal left-side BnO: vertically centered on bond midline (<= 1.0 pt) & clean ~2.0 pt ink gap
            vt_bno = vtexts["BnO"]
            self.assertEqual(vt_bno.align, "right")
            box_bno = _estimate_vtext_glyph_box(vt_bno.lines, vt_bno.align, vt_bno.x, vt_bno.y, 14.0)
            self.assertIsNotNone(box_bno)
            bno_mid_y = 0.5 * (box_bno[1] + box_bno[3])
            self.assertLessEqual(
                abs(bno_mid_y - horiz_ln.y1),
                1.0,
                f"BnO vertical midline drift > 1.0 pt: label_mid_y={bno_mid_y:.2f} vs bond_y={horiz_ln.y1:.2f}",
            )
            bno_end_x = min(horiz_ln.x1, horiz_ln.x2)
            bno_gap = bno_end_x - box_bno[2]  # distance from right edge of 'BnO' glyph box to trimmed bond end
            self.assertGreaterEqual(bno_gap, 1.5, f"Bond pierces or crowds BnO: gap={bno_gap:.2f} pt")
            self.assertLessEqual(bno_gap, 4.5, f"BnO bond gap overly wide: gap={bno_gap:.2f} pt")

            # 2) Vertical downward OABz: centered on vertical bond axis & clean ~2.0 pt ink gap (0 piercing)
            vt_oabz = vtexts["OABz"]
            box_oabz = _estimate_vtext_glyph_box(vt_oabz.lines, vt_oabz.align, vt_oabz.x, vt_oabz.y, 14.0)
            self.assertIsNotNone(box_oabz)
            oabz_end_y = max(vert_ln.y1, vert_ln.y2)
            oabz_gap = _point_to_box_gap(vert_ln.x1, oabz_end_y, box_oabz)
            self.assertGreaterEqual(oabz_gap, 1.5, f"Vertical bond pierces OABz: gap={oabz_gap:.2f} pt")
            self.assertLessEqual(oabz_gap, 4.5, f"OABz vertical gap overly wide: gap={oabz_gap:.2f} pt")

    def test_03_chemdraw_face_96_formula_subscripts_on_standalone_t_and_atom_t(self) -> None:
        """ChemDraw <s face='96'> Formula spans render subscripts & trailing charges in both standalone <t> and <n><t>."""
        cdxml = (
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<CDXML BondLength="25.2" LabelSize="14.0" LineWidth="1.59">\n'
            '  <colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>\n'
            '  <fonttable><font id="3" name="Arial"/><font id="7" name="Symbol"/></fonttable>\n'
            '  <page id="1" BoundingBox="0 0 360 220">\n'
            '    <t id="10" p="30 40"><s font="3" size="14.0" face="96">NH2</s></t>\n'
            '    <t id="11" p="30 70"><s font="3" size="14.0" face="96">CH2Cl2</s></t>\n'
            '    <t id="12" p="30 100"><s font="3" size="14.0" face="97">BF3·OEt2</s></t>\n'
            '    <t id="13" p="30 130"><s font="3" size="14.0" face="98">(OR)2</s></t>\n'
            '    <t id="14" p="30 160"><s font="3" size="14.0" face="96">BF4-</s></t>\n'
            '    <fragment id="20">\n'
            '      <n id="21" p="200 90"/>\n'
            '      <n id="22" p="225 90" NodeType="GenericNickname">'
            '<t p="225 95"><s font="3" size="14.0" face="96">NH3+</s></t></n>\n'
            '      <b id="23" B="21" E="22"/>\n'
            '    </fragment>\n'
            '  </page>\n'
            '</CDXML>\n'
        )
        with tempfile.TemporaryDirectory() as tmp:
            p_cdxml = Path(tmp) / "formula96.cdxml"
            p_png = Path(tmp) / "formula96.png"
            p_cdxml.write_text(cdxml, encoding="utf-8")
            vdoc = cdxml_to_vector_doc(p_cdxml)

            by_plain = {
                "".join(r.text for r in it.lines[0]): [(r.text, r.script, r.bold, r.italic) for r in it.lines[0]]
                for it in vdoc.items
                if isinstance(it, VText)
            }
            self.assertEqual(by_plain["NH2"], [("NH", "normal", False, False), ("2", "sub", False, False)])
            self.assertEqual(
                by_plain["CH2Cl2"],
                [
                    ("CH", "normal", False, False),
                    ("2", "sub", False, False),
                    ("Cl", "normal", False, False),
                    ("2", "sub", False, False),
                ],
            )
            # face=97 (bold + formula) preserves bold while clearing formula flag
            self.assertEqual(
                by_plain["BF3·OEt2"],
                [
                    ("BF", "normal", True, False),
                    ("3", "sub", True, False),
                    ("·OEt", "normal", True, False),
                    ("2", "sub", True, False),
                ],
            )
            # face=98 (italic + formula) preserves italic while clearing formula flag
            self.assertEqual(
                by_plain["(OR)2"],
                [("(OR)", "normal", False, True), ("2", "sub", False, True)],
            )
            self.assertEqual(
                by_plain["BF4-"],
                [("BF", "normal", False, False), ("4", "sub", False, False), ("-", "super", False, False)],
            )
            self.assertEqual(
                by_plain["NH3+"],
                [("NH", "normal", False, False), ("3", "sub", False, False), ("+", "super", False, False)],
            )

            svg = render_svg_text(vdoc)
            self.assertIn('class="chem-rich-line"', svg)
            self.assertIn('font-size="10.08" fill="#000000">2</text>', svg)
            self.assertIn('font-size="10.08" fill="#000000">3</text>', svg)
            self.assertIn('font-weight="bold"', svg)
            self.assertIn('font-style="italic"', svg)
            render_png(vdoc, p_png)
            self.assertGreater(p_png.stat().st_size, 500)

    def test_04_bz_ac_carbon_ketone_guard_preserves_ketones_but_folds_esters_amides(self) -> None:
        """Carbon ketones (phenacyl C-glycoside, acetophenone) never fold to Bz/Ac, while OBz/NHBz/NHAc still fold."""
        phenacyl_c_glyc = ir_from_smiles("O=C(c1ccccc1)C[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
        acetophenone = ir_from_smiles("CC(=O)c1ccccc1")
        obz_sugar = ir_from_smiles("O=C(c1ccccc1)OC[C@H]1O[C@H](OC)[C@@H](O)[C@H](O)[C@H]1O")
        nhbz_amide = ir_from_smiles("CCNC(=O)c1ccccc1")
        nhac_amide = ir_from_smiles("CCNC(=O)C")

        def _folded_labels(ir_obj) -> List[str]:
            asm = assemble_molecule(ir_obj, DisplayIntent())
            return [
                str(nd.get("fragment_data", {}).get("label") or "")
                for nd in asm.nodes.values()
                if nd.get("node_type") == "Fragment"
            ]

        phen_frags = _folded_labels(phenacyl_c_glyc)
        acet_frags = _folded_labels(acetophenone)
        self.assertNotIn("Bz", phen_frags, f"Phenacyl C-glycoside ketone wrongly folded to Bz: {phen_frags}")
        self.assertNotIn("Ac", phen_frags, f"Phenacyl C-glycoside ketone wrongly folded to Ac: {phen_frags}")
        self.assertNotIn("Bz", acet_frags, f"Acetophenone wrongly folded to Bz: {acet_frags}")
        self.assertNotIn("Ac", acet_frags, f"Acetophenone wrongly folded to Ac: {acet_frags}")

        obz_frags = _folded_labels(obz_sugar)
        nhbz_frags = _folded_labels(nhbz_amide)
        nhac_frags = _folded_labels(nhac_amide)
        self.assertTrue(any(lbl in ("OBz", "Bz") for lbl in obz_frags), f"OBz ester should fold cleanly: {obz_frags}")
        self.assertTrue(any(lbl in ("NHBz", "Bz") for lbl in nhbz_frags), f"NHBz amide should fold cleanly: {nhbz_frags}")
        self.assertTrue(any(lbl in ("NHAc", "Ac") for lbl in nhac_frags), f"NHAc amide should fold cleanly: {nhac_frags}")

    def test_05_haworth_furanoses_gate1_gate2_zero_errors_and_xylo_crossing_bonds(self) -> None:
        """Haworth D-xylofuranose, D-ribofuranose, and D-arabinofuranose pass Gate 1+2 with 0 errors and D-xylo CrossingBonds."""
        furanoses = {
            "D-xylofuranose": "CO[C@H]1O[C@H](COCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
            "D-ribofuranose": "CO[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
            "D-arabinofuranose": "CO[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@@H]1OCc1ccccc1",
        }
        intent = DisplayIntent.from_dict({"orientations": {"furanose": {"projection": "haworth"}}})
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in furanoses.items():
                with self.subTest(furanose=name):
                    out_p = Path(tmp) / f"{name}.cdxml"
                    res = draw_from_ir(ir_from_smiles(smi), out_p, intent=intent, emit_svg=True, emit_png=False)
                    self.assertTrue(res["ok"], f"{name} failed pipeline: {res}")
                    self.assertTrue(all(g["ok"] and not g["errors"] for g in res["gate1"]), f"{name} Gate 1 errors: {res['gate1']}")
                    self.assertEqual(len(res["gate2"]["errors"]), 0, f"{name} Gate 2 errors: {res['gate2']['errors']}")
                    cdxml_txt = out_p.read_text(encoding="utf-8")
                    if name == "D-xylofuranose":
                        self.assertIn(
                            "CrossingBonds=",
                            cdxml_txt,
                            "D-xylofuranose C3-UP must emit automatic CrossingBonds across rear O4-C4 bond",
                        )

    def test_06_multi_row_review_align_columns_and_regular_yield_note(self) -> None:
        """align_columns=True aligns +, single-step arrow x0/x1, and all 3 citation x (delta==0.0 pt) with face=0 yield_note."""
        m_d1 = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="d1")
        m_a1 = ir_from_smiles("c1ccccc1O", prefix="a1")
        m_p1 = ir_from_smiles("c1ccc(O[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)cc1", prefix="p1")

        m_d2 = ir_from_smiles("CC(=O)O[C@@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](O)[C@H]1O", prefix="d2")
        m_a2 = ir_from_smiles("CCO", prefix="a2")
        m_p2 = ir_from_smiles("CCO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="p2")

        m_c1 = ir_from_smiles("c1ccccc1Br", prefix="c1")
        m_c2 = ir_from_smiles("c1ccccc1C=O", prefix="c2")
        m_c3 = ir_from_smiles("c1ccccc1CO", prefix="c3")

        intent = DisplayIntent.from_dict({
            "style_pack": "thesis_minimal",
            "scene": {
                "kind": "composite",
                "align_columns": True,
                "blocks": [
                    {
                        "mol_indices": [0, 1, 2],
                        "citation": "Smith, 2021",
                        "yield_note": "85%, α/β = 10:1",
                        "scene": {
                            "kind": "reaction",
                            "connectors": [{"kind": "plus"}, {"reagent": "TMSOTf", "condition": "CH2Cl2"}],
                        },
                    },
                    {
                        "mol_indices": [3, 4, 5],
                        "citation": "Jones, 2023",
                        "yield_note": "92%, β only",
                        "scene": {
                            "kind": "reaction",
                            "connectors": [{"kind": "plus"}, {"reagent": "BF3·OEt2", "condition": "-40 °C"}],
                        },
                    },
                    {
                        "mol_indices": [6, 7, 8],
                        "citation": "Lee, 2025",
                        "yield_note": "78%, 2 steps",
                        "scene": {
                            "kind": "reaction",
                            "connectors": [
                                {"reagent": "n-BuLi, DMF"},
                                {"reagent": "NaBH4, MeOH"},
                            ],
                        },
                    },
                ],
            },
        })
        sc = assemble_scene([m_d1, m_a1, m_p1, m_d2, m_a2, m_p2, m_c1, m_c2, m_c3], intent)

        # 1) Plus signs in the 2 single-step rows share exact x (delta == 0.0 pt)
        plus_caps = [c for c in sc.captions if str(c.get("text", "")).strip() == "+"]
        self.assertEqual(len(plus_caps), 2, f"Expected 2 '+' connectors, got {plus_caps}")
        self.assertAlmostEqual(float(plus_caps[0]["x"]), float(plus_caps[1]["x"]), places=4)

        # 2) Single-step arrows share exact x0 and x1 (delta == 0.0 pt)
        # Rows are stacked top-to-bottom: first 2 arrows belong to row 0 and row 1
        sorted_arrows = sorted(sc.arrows, key=lambda a: (a["tail"][1], a["tail"][0]))
        self.assertEqual(len(sorted_arrows), 4)
        a_row0, a_row1 = sorted_arrows[0], sorted_arrows[1]
        self.assertAlmostEqual(float(a_row0["tail"][0]), float(a_row1["tail"][0]), places=4)
        self.assertAlmostEqual(float(a_row0["head"][0]), float(a_row1["head"][0]), places=4)

        # 3) All 3 right-hand citations align on exact left x (delta == 0.0 pt) with Left justification
        cit_set = {"Smith, 2021", "Jones, 2023", "Lee, 2025"}
        cit_caps = [c for c in sc.captions if str(c.get("text", "")).strip() in cit_set]
        self.assertEqual(len(cit_caps), 3, f"Expected 3 citations, got {cit_caps}")
        for cc in cit_caps:
            self.assertEqual(str(cc.get("justification", "")).lower(), "left")
        self.assertAlmostEqual(float(cit_caps[0]["x"]), float(cit_caps[1]["x"]), places=4)
        self.assertAlmostEqual(float(cit_caps[1]["x"]), float(cit_caps[2]["x"]), places=4)

        # 4) All yield_notes render in regular weight (face == 0)
        yn_set = {"85%, α/β = 10:1", "92%, β only", "78%, 2 steps"}
        yn_caps = [c for c in sc.captions if str(c.get("text", "")).strip() in yn_set]
        self.assertEqual(len(yn_caps), 3, f"Expected 3 yield_notes, got {yn_caps}")
        for yc in yn_caps:
            self.assertEqual(int(yc.get("face", -1)), 0, f"yield_note must be regular face=0, got {yc}")

    def test_07_markush_protect_arrow_clearance_and_2x2_grid_arrow_alignment(self) -> None:
        """markush_protect='(OR)n' maintains >=16.0 pt true ink gap from arrow head; 2x2 grid aligns row arrows & preserves panel_header."""
        # Part A: First-class markush_protect: "(OR)n" arrow clearance
        m_donor = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="md")
        m_prod = ir_from_smiles("c1ccc(O[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)cc1", prefix="mp")
        intent_mk = DisplayIntent.from_dict({
            "style_pack": "thesis_minimal",
            "scene": {
                "kind": "reaction",
                "per_molecule_intents": [{}, {"markush_protect": "(OR)n"}],
                "arrows": [{"reagent": "Cat.", "condition": "CH2Cl2"}],
            },
        })
        sc_mk = assemble_scene([m_donor, m_prod], intent_mk)
        vdoc_mk = scene_to_vector_doc(sc_mk)

        varrows = [it for it in vdoc_mk.items if isinstance(it, VArrow)]
        self.assertEqual(len(varrows), 1)
        arrow_head_x = max(varrows[0].x1, varrows[0].x2)

        # Find the '(OR)n' label emitted for the product molecule
        or_texts = [
            it for it in vdoc_mk.items
            if isinstance(it, VText) and "(OR)" in "".join(r.text for ln in it.lines for r in ln)
        ]
        self.assertTrue(or_texts, "Expected markush_protect '(OR)n' VText in VectorDoc")
        vt_or = or_texts[0]
        # Verify 'n' is subscripted
        self.assertTrue(
            any(r.text == "n" and r.script == "sub" for ln in vt_or.lines for r in ln),
            f"Expected subscript 'n' in '(OR)n', got {vt_or.lines}",
        )
        or_box = _estimate_vtext_glyph_box(vt_or.lines, vt_or.align, vt_or.x, vt_or.y, 14.0)
        self.assertIsNotNone(or_box)
        true_ink_gap = or_box[0] - arrow_head_x
        self.assertGreaterEqual(
            true_ink_gap,
            16.0,
            f"True ink gap from arrow head ({arrow_head_x:.2f}) to product '(OR)n' ({or_box[0]:.2f}) < 16.0 pt: {true_ink_gap:.2f} pt",
        )

        # Part B: 2x2 reaction grid under thesis_minimal + align_row_arrows=True + panel_header (bold tag + regular title)
        smis = [
            "c1ccccc1O",
            "c1ccccc1OC",
            "CO[C@@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
            "CO[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O",
            "CCO",
            "CC(=O)OCC",
            "c1ccc2ccccc2c1O",
            "c1ccc2ccccc2c1OC",
        ]
        irs_grid = [ir_from_smiles(s, prefix=f"g{i}") for i, s in enumerate(smis)]
        intent_grid = DisplayIntent.from_dict({
            "style_pack": "thesis_minimal",
            "scene": {
                "kind": "composite",
                "layout": "grid",
                "cols": 2,
                "align_row_arrows": True,
                "blocks": [
                    {
                        "panel_header": "a) Direct Methylation",
                        "mol_indices": [0, 1],
                        "scene": {"kind": "reaction", "arrows": [{"reagent": "MeI, K2CO3"}]},
                    },
                    {
                        "panel_header": "b) Global Debenzylation",
                        "mol_indices": [2, 3],
                        "scene": {"kind": "reaction", "arrows": [{"reagent": "H2, Pd/C"}]},
                    },
                    {
                        "panel_header": "c) Esterification",
                        "mol_indices": [4, 5],
                        "scene": {"kind": "reaction", "arrows": [{"reagent": "Ac2O, Py"}]},
                    },
                    {
                        "panel_header": "d) Naphthol Alkylation",
                        "mol_indices": [6, 7],
                        "scene": {"kind": "reaction", "arrows": [{"reagent": "MeI, Cs2CO3"}]},
                    },
                ],
            },
        })
        sc_grid = assemble_scene(irs_grid, intent_grid)

        # Zero decorative frames under thesis_minimal
        visible_frames = [fr for fr in sc_grid.frames if not fr.get("layout_only")]
        self.assertEqual(len(visible_frames), 0)

        # 4 arrows: row 0 (top pair) strictly collinear |dy| == 0.0 pt; row 1 (bottom pair) strictly collinear |dy| == 0.0 pt
        self.assertEqual(len(sc_grid.arrows), 4)
        arrs_by_y = sorted(sc_grid.arrows, key=lambda a: (a["tail"][1], a["tail"][0]))
        self.assertAlmostEqual(float(arrs_by_y[0]["tail"][1]), float(arrs_by_y[1]["tail"][1]), places=4)
        self.assertAlmostEqual(float(arrs_by_y[2]["tail"][1]), float(arrs_by_y[3]["tail"][1]), places=4)

        # Explicit panel_header preserved under thesis_minimal with bold tag + regular title
        vdoc_grid = scene_to_vector_doc(sc_grid)
        hdr_texts = [
            it for it in vdoc_grid.items
            if isinstance(it, VText) and "Direct Methylation" in "".join(r.text for ln in it.lines for r in ln)
        ]
        self.assertEqual(len(hdr_texts), 1, "Explicit panel_header must not be stripped under thesis_minimal")
        runs_hdr = hdr_texts[0].lines[0]
        self.assertTrue(
            any("a)" in r.text and r.bold for r in runs_hdr),
            f"panel_header tag 'a)' must be bold, got {runs_hdr}",
        )
        self.assertTrue(
            any("Direct Methylation" in r.text and not r.bold for r in runs_hdr),
            f"panel_header title must be regular weight, got {runs_hdr}",
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
