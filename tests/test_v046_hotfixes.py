"""Regression tests for ChemSmith v0.4.6 hotfixes (Fixes 1-5)."""

from __future__ import annotations

import math
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith import draw_from_ir, verify_file
from chemsmith.core import DisplayIntent, ir_from_smiles
from chemsmith.layout import assemble_molecule, assemble_scene


class TestV046Hotfixes(unittest.TestCase):
    # ------------------------------------------------------------------
    # Fix 1: Haworth Furanose Quaternary Anomeric C1 Strictly Vertical
    # ------------------------------------------------------------------
    def test_01_haworth_quaternary_c1_strictly_vertical_remdesivir(self) -> None:
        """Quaternary chiral C1 on Haworth furanoses stays strictly vertical (-90/+90 deg) with clean C2-BnO clearance."""
        cases = [
            (
                "remdesivir_hemiketal",
                "Nc1ncnn2c(ccc12)[C@]1(O)O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
            ),
            (
                "remdesivir_c1_cn",
                "Nc1ncnn2c(ccc12)[C@]1(C#N)O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
            ),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in cases:
                with self.subTest(case=name):
                    ir = ir_from_smiles(smi)
                    intent = DisplayIntent(style_pack="thesis_minimal")
                    asm = assemble_molecule(ir, intent=intent)
                    fur_matches = [m for m in asm.scaffold_matches if m.plugin_name == "furanose"]
                    self.assertEqual(len(fur_matches), 1, f"{name}: expected 1 furanose match")
                    m = fur_matches[0]
                    c1_id = m.atom_map["C1"]
                    c2_id = m.atom_map["C2"]
                    ring_ids = set(m.core_atom_ids)

                    p1 = (float(asm.nodes[c1_id]["x"]), float(asm.nodes[c1_id]["y"]))
                    c1_exos = [nb for nb in ir.neighbor_ids(c1_id) if nb not in ring_ids and nb in asm.nodes]
                    self.assertEqual(len(c1_exos), 2, f"{name}: expected 2 exocyclic neighbors on C1")
                    angs = []
                    for nb in c1_exos:
                        pn = (float(asm.nodes[nb]["x"]), float(asm.nodes[nb]["y"]))
                        self.assertAlmostEqual(pn[0] - p1[0], 0.0, delta=0.1, msg=f"{name}: C1->{nb} dx must be 0.0")
                        angs.append(math.degrees(math.atan2(pn[1] - p1[1], pn[0] - p1[0])))
                    angs.sort()
                    self.assertAlmostEqual(angs[0], -90.0, delta=1.0, msg=f"{name}: C1 UP must be -90 deg")
                    self.assertAlmostEqual(angs[1], +90.0, delta=1.0, msg=f"{name}: C1 DOWN must be +90 deg")

                    # C2 DOWN OBn must right-justify cleanly LEFT (BnO) away from C1 DOWN substituent
                    c2_exos = [nb for nb in ir.neighbor_ids(c2_id) if nb not in ring_ids and nb in asm.nodes]
                    self.assertEqual(len(c2_exos), 1)
                    fd_c2 = asm.nodes[c2_exos[0]].get("fragment_data") or {}
                    tl_c2 = fd_c2.get("text_layout") or {}
                    self.assertEqual(tl_c2.get("justification"), "Right")
                    self.assertTrue(tl_c2.get("reversed_visual"))

                    cdxml_p = Path(tmp) / f"{name}.cdxml"
                    res = draw_from_ir([ir], cdxml_p, intent=intent, emit_svg=False, emit_png=False)
                    self.assertTrue(res["ok"], f"{name}: draw_from_ir failed: {res}")
                    v1 = verify_file(cdxml_p, expected_smiles=smi)
                    self.assertTrue(v1["ok"], f"{name}: Gate 1 failed: {v1}")
                    g2 = res["gate2"]
                    self.assertTrue(g2["ok"], f"{name}: Gate 2 failed: {g2}")
                    self.assertEqual(g2["errors"], [], f"{name}: Gate 2 errors: {g2['errors']}")
                    self.assertEqual(g2["warnings"], [], f"{name}: Gate 2 warnings: {g2['warnings']}")

    # ------------------------------------------------------------------
    # Fix 2: Bare THP / Sugar delta-Lactone with markush_protect or chair conformer
    # ------------------------------------------------------------------
    def test_02_bare_thp_lactone_markush_and_chair_conformer(self) -> None:
        """Bare 6-ring O-heterocycles match 4C1 chair ONLY when markush_protect or explicit chair conformer is set."""
        markush_cases = [
            ("delta_lactone", "O=C1CCCCO1", True),
            ("wildcard_hemiketal", "O[C@@]1([*])CCCCO1", False),
            ("cf3_hemiketal", "O[C@@]1(CC(F)(F)F)CCCCO1", True),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi, check_smi in markush_cases:
                with self.subTest(case=name):
                    ir = ir_from_smiles(smi)
                    intent = DisplayIntent(style_pack="thesis_minimal", markush_protect="(OR)_{n}")
                    asm = assemble_molecule(ir, intent=intent)
                    pyr_ms = [m for m in asm.scaffold_matches if m.plugin_name == "pyranose"]
                    self.assertEqual(len(pyr_ms), 1, f"{name}: expected pyranose 4C1 match")
                    self.assertEqual(pyr_ms[0].params.get("conformer"), "4C1")
                    c1_id = pyr_ms[0].atom_map["C1"]
                    c4_id = pyr_ms[0].atom_map["C4"]
                    self.assertGreater(
                        float(asm.nodes[c1_id]["x"]),
                        float(asm.nodes[c4_id]["x"]),
                        f"{name}: C1 must sit on the right of C4",
                    )

                    cdxml_p = Path(tmp) / f"{name}.cdxml"
                    res = draw_from_ir([ir], cdxml_p, intent=intent, emit_svg=False, emit_png=False)
                    self.assertTrue(res["ok"], f"{name}: draw_from_ir failed: {res}")
                    v1 = verify_file(cdxml_p, expected_smiles=smi if check_smi else None)
                    self.assertTrue(v1["ok"], f"{name}: Gate 1 failed: {v1}")
                    g2 = res["gate2"]
                    self.assertTrue(g2["ok"], f"{name}: Gate 2 failed: {g2}")
                    self.assertEqual(g2["errors"], [], f"{name}: Gate 2 errors: {g2['errors']}")

            # Explicit chair_4c1 conformer without markush_protect also matches 4C1 chair
            ir_lac = ir_from_smiles("O=C1CCCCO1")
            asm_c41 = assemble_molecule(ir_lac, intent=DisplayIntent(style_pack="thesis_minimal", conformer="chair_4c1"))
            self.assertEqual(len([m for m in asm_c41.scaffold_matches if m.plugin_name == "pyranose"]), 1)

            # Explicit chair_1c4 conformer also matches 1C4 chair
            asm_c14 = assemble_molecule(ir_lac, intent=DisplayIntent(style_pack="thesis_minimal", conformer="chair_1c4"))
            self.assertEqual(len([m for m in asm_c14.scaffold_matches if m.plugin_name == "pyranose"]), 1)

            # Plain THP solvent & plain delta-valerolactone WITHOUT markush_protect or chair conformer stay untouched!
            for plain_smi in ("C1CCOCC1", "O=C1CCCCO1"):
                ir_plain = ir_from_smiles(plain_smi)
                asm_plain = assemble_molecule(ir_plain, intent=DisplayIntent(style_pack="thesis_minimal"))
                self.assertEqual(
                    asm_plain.scaffold_matches,
                    [],
                    f"Plain {plain_smi} without markush_protect/chair conformer must NOT be hijacked",
                )

    # ------------------------------------------------------------------
    # Fix 3: composite(layout="row") panel_header X-Offset (top-level & nested in col)
    # ------------------------------------------------------------------
    def test_03_composite_row_panel_header_x_offset(self) -> None:
        """Horizontal composite(layout='row') children shift panel_header by exact dx even when nested in col."""
        ir_a = ir_from_smiles("CCO")
        ir_b = ir_from_smiles("CCC(=O)O")
        ir_c = ir_from_smiles("c1ccccc1O")

        # (a) Top-level horizontal row
        intent_row = DisplayIntent(
            style_pack="thesis_minimal",
            scene={
                "kind": "composite",
                "layout": "row",
                "blocks": [
                    {"mol_indices": [0], "panel_header": "i) First pathway", "scene": {"kind": "single"}},
                    {"mol_indices": [1], "panel_header": "ii) Second pathway", "scene": {"kind": "single"}},
                ],
            },
        )
        # (b) Horizontal row nested inside vertical col with outer panel_header
        intent_nested = DisplayIntent(
            style_pack="thesis_minimal",
            scene={
                "kind": "composite",
                "layout": "col",
                "blocks": [
                    {"mol_indices": [0], "panel_header": "a) Overview", "scene": {"kind": "single"}},
                    {
                        "mol_indices": [1, 2],
                        "scene": {
                            "kind": "composite",
                            "layout": "row",
                            "blocks": [
                                {"mol_indices": [0], "panel_header": "i) Left branch", "scene": {"kind": "single"}},
                                {"mol_indices": [1], "panel_header": "ii) Right branch", "scene": {"kind": "single"}},
                            ],
                        },
                    },
                ],
            },
        )
        with tempfile.TemporaryDirectory() as tmp:
            for tag, irs_c, itn_c, t1, t2 in [
                ("top_row", [ir_a, ir_b], intent_row, "First pathway", "Second pathway"),
                ("nested_row", [ir_a, ir_b, ir_c], intent_nested, "Left branch", "Right branch"),
            ]:
                with self.subTest(case=tag):
                    sc = assemble_scene(irs_c, intent=itn_c)
                    c1 = next(c for c in sc.captions if t1 in c["text"])
                    c2 = next(c for c in sc.captions if t2 in c["text"])
                    self.assertIn("**i)**", c1["text"])
                    self.assertIn("**ii)**", c2["text"])
                    self.assertGreater(
                        float(c2["x"]) - float(c1["x"]),
                        100.0,
                        f"{tag}: second panel_header x must be separated by > 100 pt, got {c1['x']} vs {c2['x']}",
                    )
                    cdxml_p = Path(tmp) / f"{tag}.cdxml"
                    res = draw_from_ir(irs_c, cdxml_p, intent=itn_c, emit_svg=False, emit_png=False)
                    self.assertTrue(res["ok"], f"{tag}: draw_from_ir failed: {res}")
                    self.assertEqual(res["gate2"]["errors"], [], f"{tag}: Gate 2 errors: {res['gate2']['errors']}")
                    self.assertEqual(res["gate2"]["warnings"], [], f"{tag}: Gate 2 warnings: {res['gate2']['warnings']}")

    # ------------------------------------------------------------------
    # Fix 4: composite(show_divider=True) Honored Under thesis_minimal
    # ------------------------------------------------------------------
    def test_04_composite_show_divider_under_thesis_minimal(self) -> None:
        """Explicit show_divider=True draws thin pure-black dividers in col & row under thesis_minimal; omitted draws 0."""
        ir_a = ir_from_smiles("CCO")
        ir_b = ir_from_smiles("CCC(=O)O")

        with tempfile.TemporaryDirectory() as tmp:
            for lay in ("col", "row"):
                with self.subTest(layout=lay, show_divider=True):
                    itn = DisplayIntent(
                        style_pack="thesis_minimal",
                        scene={
                            "kind": "composite",
                            "layout": lay,
                            "show_divider": True,
                            "blocks": [
                                {"mol_indices": [0], "scene": {"kind": "single"}},
                                {"mol_indices": [1], "scene": {"kind": "single"}},
                            ],
                        },
                    )
                    sc = assemble_scene([ir_a, ir_b], intent=itn)
                    self.assertEqual(len(sc.dividers), 1)
                    dv = sc.dividers[0]
                    self.assertEqual(dv["color_idx"], 3)
                    self.assertGreaterEqual(dv["line_width"], 0.8)
                    self.assertLessEqual(dv["line_width"], 1.0)
                    p1, p2 = dv["p1"], dv["p2"]
                    if lay == "col":
                        self.assertAlmostEqual(p1[1], p2[1], delta=1e-3)
                        self.assertGreater(abs(p2[0] - p1[0]), 40.0)
                    else:
                        self.assertAlmostEqual(p1[0], p2[0], delta=1e-3)
                        self.assertGreater(abs(p2[1] - p1[1]), 20.0)

                    cdxml_p = Path(tmp) / f"div_{lay}.cdxml"
                    res = draw_from_ir([ir_a, ir_b], cdxml_p, intent=itn, emit_svg=True, emit_png=False)
                    self.assertTrue(res["ok"], f"div_{lay}: draw_from_ir failed: {res}")
                    self.assertEqual(res["gate2"]["errors"], [])
                    cdxml_root = ET.fromstring(cdxml_p.read_text(encoding="utf-8"))
                    line_graphics = [
                        g for g in cdxml_root.iter("graphic") if g.attrib.get("GraphicType") == "Line"
                    ]
                    self.assertGreaterEqual(len(line_graphics), 1, f"div_{lay}: missing CDXML Line divider")
                    svg_txt = Path(res["svg"]).read_text(encoding="utf-8")
                    self.assertIn('stroke="#000000"', svg_txt)
                    self.assertIn('stroke-width="0.90"', svg_txt)

                # Omitted / False emits 0 dividers under thesis_minimal
                for flag_val in (None, False):
                    sc_spec = {
                        "kind": "composite",
                        "layout": lay,
                        "blocks": [
                            {"mol_indices": [0], "scene": {"kind": "single"}},
                            {"mol_indices": [1], "scene": {"kind": "single"}},
                        ],
                    }
                    if flag_val is not None:
                        sc_spec["show_divider"] = flag_val
                    sc_off = assemble_scene([ir_a, ir_b], intent=DisplayIntent(style_pack="thesis_minimal", scene=sc_spec))
                    self.assertEqual(len(sc_off.dividers), 0)

    # ------------------------------------------------------------------
    # Fix 5: Acyclic Poly-OBn Diol C3-OBn vs C1-HO Label Clearance
    # ------------------------------------------------------------------
    def test_05_acyclic_poly_obn_diol_label_clearance(self) -> None:
        """Acyclic poly-OBn diol flips vertical C3-OBn to BnO cleanly away from C1-HO with Gate 1 & Gate 2 0 errors."""
        smi = "O[C@@H](COCc1ccccc1)[C@@H](OCc1ccccc1)[C@H](OCc1ccccc1)[C@H](OCc1ccccc1)C(O)(C)C"
        ir = ir_from_smiles(smi)
        intent = DisplayIntent(style_pack="thesis_minimal")
        with tempfile.TemporaryDirectory() as tmp:
            cdxml_p = Path(tmp) / "poly_obn_diol.cdxml"
            res = draw_from_ir([ir], cdxml_p, intent=intent, emit_svg=False, emit_png=False)
            self.assertTrue(res["ok"], f"poly-OBn diol draw_from_ir failed: {res}")
            v1 = verify_file(cdxml_p, expected_smiles=smi)
            self.assertTrue(v1["ok"], f"poly-OBn diol Gate 1 failed: {v1}")
            g2 = res["gate2"]
            self.assertTrue(g2["ok"], f"poly-OBn diol Gate 2 failed: {g2}")
            self.assertEqual(g2["errors"], [], f"poly-OBn diol Gate 2 errors: {g2['errors']}")
            self.assertEqual(g2["warnings"], [], f"poly-OBn diol Gate 2 warnings: {g2['warnings']}")


if __name__ == "__main__":
    unittest.main()
