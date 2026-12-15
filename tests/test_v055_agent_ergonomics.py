"""Regression tests for ChemSmith v0.5.5 Agent-ChemDraw ergonomics, templates, superatoms, and unified canvas protocol."""

from __future__ import annotations

import math
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith import __version__
from chemsmith.canvas.vector_doc import VLine, VRect, cdxml_to_vector_doc
from chemsmith.core.ir import ir_from_smiles
from chemsmith.core.rich_text import flip_left_chem_label
from chemsmith.mcp_server import dispatch_tool
from chemsmith.pipeline import draw_from_ir
from chemsmith.workbench import Canvas, Mol, run_workbench_ops


class TestV055AgentErgonomics(unittest.TestCase):
    def test_01_version_is_0_5_x(self) -> None:
        self.assertGreaterEqual(tuple(int(x) for x in __version__.split(".")[:2]), (0, 5))

    def test_02_workbench_sugar_truth_templates_protect_bn_and_inspect(self) -> None:
        """All sugar_truth sugars stamp directly in Workbench without SMILES typos, protect='Bn' is never misread as Markush, and inspect() reports ring stereochemistry."""
        m_neu = Mol.stamp("alpha-D-Neu5Ac", subs={"C1": "CO2Me", "C2": "SPh"}, style_pack="thesis_clean")
        ins_neu = m_neu.inspect()
        self.assertIn("2C5", ins_neu["summary"])
        self.assertIn("C1=CO2Me(up,ax)+SPh(down,eq)", ins_neu["summary"])
        self.assertIn("C5=glycerol(down,eq)", ins_neu["summary"])

        # Regression: 'Bn' ends with 'n' and must be treated as concrete benzyl protection, NOT Markush!
        m_glc = Mol.stamp("beta-D-Glcp", protect="Bn", subs={"C1": "OABz"}, style_pack="thesis_clean")
        self.assertGreaterEqual(len(m_glc._nodes), 12)
        ins_glc = m_glc.inspect()
        self.assertIn("4C1", ins_glc["summary"])
        self.assertIn("C2=OBn(down,eq)", ins_glc["summary"])
        self.assertIn("C1=OABz(up,eq)", ins_glc["summary"])

        # Stereo-typo diagnostic: C6-inverted 6-epi-Neu5Ac SMILES immediately surfaces C3/C4 axial & C5 up
        smi_epi = "COC(=O)[C@@]1(Sc2ccccc2)C[C@H](O)[C@@H](NC(C)=O)[C@H](O1)[C@H](O)[C@H](O)CO"
        ins_epi = Mol.stamp(smi_epi, style_pack="thesis_clean").inspect()
        self.assertIn("4C1", ins_epi["summary"])
        self.assertIn("C3=OH(down,ax)", ins_epi["summary"])
        self.assertIn("C5=glycerol(up,eq)", ins_epi["summary"])

        # Catalog advertises both organic workbench templates and all sugar_truth templates
        cat = dispatch_tool("chem_catalog", {"section": "templates"})
        self.assertTrue(cat.get("ok"))
        self.assertIn("estrane", cat.get("workbench_templates", []))
        self.assertIn("D-Neu5Ac", cat.get("sugar_truth_templates", {}))

    def test_03_abbreviations_nac2_so2ph_custom_dummy_oppg_and_spiro_diaziridine(self) -> None:
        """NAc2/Ac2N, SO2Ph/PhO2S, custom O-[* label=Ppg] -> OPpg/PpgO, and glyph-aware spiro diaziridine/diazirine all pass Gate 1 + Gate 2."""
        self.assertEqual(flip_left_chem_label("NAc2"), "Ac2N")
        self.assertEqual(flip_left_chem_label("NBoc2"), "Boc2N")
        self.assertEqual(flip_left_chem_label("SO2Ph"), "PhO2S")
        self.assertEqual(flip_left_chem_label("OSO2Ph"), "PhO2SO")
        self.assertEqual(flip_left_chem_label("OPpg"), "PpgO")

        with tempfile.TemporaryDirectory() as tmp:
            tdp = Path(tmp)
            # Neu5Ac donor carrying SO2Ph, NAc2, and 4x O-[* label=Ppg]
            smi_don = "COC(=O)[C@@]1(S(=O)(=O)c2ccccc2)C[C@H](O*)[C@@H](N(C(C)=O)C(C)=O)[C@H]([C@H](O*)[C@H](O*)CO*)O1"
            ir_don = ir_from_smiles(smi_don)
            for a in ir_don.atoms:
                if a.element == "*":
                    a.label = "Ppg"
            r_don = draw_from_ir(ir_don, tdp / "sia_don.cdxml", intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
            self.assertTrue(r_don["ok"], f"SIA_DON failed: {r_don}")
            self.assertEqual(r_don["gate2"]["errors"], [])
            self.assertEqual(r_don["gate2"]["warnings"], [])
            s_txt = (r_don.get("structure_summary") or [{}])[0].get("text", "")
            self.assertIn("SO2Ph", s_txt)
            self.assertIn("NAc2", s_txt)
            self.assertIn("OPpg", s_txt)

            # Glyph-aware spiro diaziridine & diazirine across thesis_clean AND compact standard_acs
            for name, smi, sp in [
                ("diaziridine_thesis", "OC[C@H]1O[C@]2(NN2)[C@H](O)[C@@H](O)[C@@H]1O", "thesis_clean"),
                ("diaziridine_acs", "OC[C@H]1O[C@]2(NN2)[C@H](O)[C@@H](O)[C@@H]1O", "standard_acs"),
                ("diazirine_acs", "OC[C@H]1O[C@]2(N=N2)[C@H](O)[C@@H](O)[C@@H]1O", "standard_acs"),
            ]:
                out_p = tdp / f"{name}.cdxml"
                res = draw_from_ir(ir_from_smiles(smi), out_p, intent={"style_pack": sp}, emit_svg=False, emit_png=False)
                self.assertTrue(res["ok"], f"{name} failed: {res}")
                self.assertEqual(res["gate2"]["errors"], [], f"{name} Gate 2 errors: {res['gate2']['errors']}")
                self.assertEqual(res["gate2"]["warnings"], [], f"{name} Gate 2 warnings: {res['gate2']['warnings']}")
                # Verify N-N edge was extended beyond raw 1.0 BL for glyph clearance
                import xml.etree.ElementTree as ET
                root = ET.fromstring(out_p.read_text(encoding="utf-8"))
                bl = float(root.attrib["BondLength"])
                n_pts = [
                    tuple(float(v) for v in n.attrib["p"].split())
                    for n in root.findall(".//fragment/n")
                    if n.attrib.get("Element") == "7"
                ]
                self.assertEqual(len(n_pts), 2)
                nn_bl = math.hypot(n_pts[0][0] - n_pts[1][0], n_pts[0][1] - n_pts[1][1]) / bl
                self.assertGreaterEqual(nn_bl, 1.24, f"{name} N-N edge too short: {nn_bl:.3f} BL")

    def test_04_flip_chair_set_label_just_swap_group_and_organic_templates(self) -> None:
        """Mol.flip_chair, Mol.set_label_just, Mol.swap_group, and organic templates preserve geometry & semantic orientation."""
        m = Mol.stamp("beta-D-Glcp", protect="Bn", subs={"C1": "OMe"}, style_pack="thesis_clean")
        old_cx, old_cy = m.ring_cx, m.ring_cy
        m.flip_chair()
        self.assertIn("1C4", m.inspect()["summary"])
        self.assertAlmostEqual(m.ring_cx, old_cx, delta=0.5)
        self.assertAlmostEqual(m.ring_cy, old_cy, delta=0.5)

        swapped = m.swap_group("OBn", "OAc")
        self.assertEqual(swapped, 4)
        lbls = [
            "".join(sp.text for sp in (nd.get("label_spans") or []))
            for nd in m._nodes.values()
            if nd.get("label_spans")
        ]
        self.assertTrue(any(t in ("OAc", "AcO") for t in lbls), f"Expected OAc/AcO after swap_group, got {lbls}")
        self.assertFalse(any(t in ("OBn", "BnO") for t in lbls))

        # Strict vertical Haworth bond preserved under set_label_just('C2', 'Right')
        m_rib = Mol.stamp("beta-D-Ribf", protect="Bn", subs={"C1": "OH"}, style_pack="thesis_clean")
        c2_id = m_rib._role_ids["C2"]
        ring_set = set(m_rib._detect_sugar_ring()["ring_set"])
        o2_id = next(nb for nb, _ in m_rib._adj_map()[c2_id] if nb not in ring_set)
        m_rib.set_label_just("C2", "Right")
        self.assertAlmostEqual(m_rib._nodes[o2_id]["x"], m_rib._nodes[c2_id]["x"], delta=1e-2)
        self.assertEqual(m_rib._nodes[o2_id]["label_just"], "Right")
        self.assertEqual("".join(sp.text for sp in m_rib._nodes[o2_id]["label_spans"]), "BnO")

        # Built-in non-sugar organic templates work directly
        for tpl in ("estrane", "mnba", "selectfluor", "piperidine", "adamantane"):
            m_org = Mol.stamp(template=tpl)
            self.assertGreater(len(m_org._nodes), 4, f"Template {tpl} produced empty molecule")

    def test_05_unified_canvas_protocol_box_layers_layout_map_from_cdxml_and_friendly_errors(self) -> None:
        """Unified anchors/endpoints/targets, explicit box layers + header clearance, layout_map + gate2, Canvas.from_cdxml bridge, and Did-you-mean hints."""
        with tempfile.TemporaryDirectory() as tmp:
            tdp = Path(tmp)
            out_wb = tdp / "wb_unified.cdxml"
            spec = {
                "canvas": {"preset": "paper"},
                "ops": [
                    {"op": "stamp", "as": "glc_bn", "template": "beta-D-Glcp", "protect": "Bn", "subs": {"C1": "OMe"}},
                    {"op": "clone", "from": "glc_bn", "as": "glc_ac"},
                    {"op": "swap_group", "mol": "glc_ac", "from": "OBn", "to": "OAc"},
                    {"op": "place", "mol": "glc_bn", "as": "h1", "at": [100, 140]},
                    {"op": "place", "mol": "glc_ac", "as": "h2", "right_of": "h1", "gap": 115},
                    {"op": "arrow", "as": "arr1", "from": "h1", "to": "h2", "above": "1) H2, Pd/C", "below": "2) Ac2O"},
                    {"op": "box", "as": "bg_card", "around": ["h1", "arr1", "h2"], "padding": 16, "fill": "#EFF6FF", "border": "#93C5FD", "layer": "background", "label": "Global PG Swap"},
                    {"op": "box", "as": "mid_pill", "at": "arr1", "width": 54, "height": 22, "fill": "#FEF3C7", "border": "#D97706", "layer": "mask", "label": "89%"},
                ],
            }
            res = run_workbench_ops(spec, out_wb, emit_cdx=False, emit_png=False, emit_doc=True)
            self.assertTrue(res["ok"])
            self.assertTrue(res["gate2"]["ok"], f"Unified workbench Gate 2 failed: {res['gate2']}")
            self.assertIn("layout_map", res)
            self.assertAlmostEqual(res["layout_map"]["mid_pill"]["cx"], res["layout_map"]["arr1"]["cx"], delta=0.2)
            self.assertAlmostEqual(res["layout_map"]["mid_pill"]["cy"], res["layout_map"]["arr1"]["cy"], delta=0.2)

            # Verify Z-order: tinted background card (z~2) < arrow (z~50) < tinted mask pill (z~62)
            vdoc = cdxml_to_vector_doc(out_wb)
            bg_rect = next(it for it in vdoc.items if isinstance(it, VRect) and (it.fill or "").upper() == "#EFF6FF")
            mask_rect = next(it for it in vdoc.items if isinstance(it, VRect) and (it.fill or "").upper() == "#FEF3C7")
            self.assertLess(bg_rect.z, 10.0)
            self.assertGreater(mask_rect.z, 55.0)

            # Byte-identical .csmith.json round-trip
            cv_rt = Canvas.from_doc(tdp / "wb_unified.csmith.json")
            self.assertEqual(cv_rt.to_cdxml_text()[0], out_wb.read_text(encoding="utf-8"))

            # Canvas.from_cdxml bridge imports chem_draw CDXML and cleanly wraps with auto-header card
            raw_cdxml = tdp / "raw_neu5ac.cdxml"
            ir_n = ir_from_smiles("COC(=O)[C@@]1(Sc2ccccc2)C[C@H](O)[C@@H](NC(C)=O)[C@H]([C@H](O)[C@H](O)CO)O1")
            r_raw = draw_from_ir(ir_n, raw_cdxml, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
            self.assertTrue(r_raw["ok"])
            out_imp = tdp / "imported_edit.cdxml"
            res_imp = run_workbench_ops(
                {
                    "load_cdxml": str(raw_cdxml),
                    "ops": [
                        {"op": "box", "as": "card", "around": "mol_1", "padding": 16, "fill": "#F0FDF4", "border": "#4ADE80", "layer": "background", "label": "Imported Neu5Ac"},
                        {"op": "text", "as": "cap", "content": "2C5 Chair", "below": "card", "gap": 8, "bold": True},
                    ],
                },
                out_imp,
                emit_cdx=False,
                emit_png=False,
            )
            self.assertTrue(res_imp["ok"])
            self.assertTrue(res_imp["gate2"]["ok"], f"from_cdxml bridge Gate 2 failed: {res_imp['gate2']}")

            # Actionable Did-you-mean error hints on misspelled template or op
            with self.assertRaises(ValueError) as ctx_t:
                Mol.stamp(template="alpha-D-Neu5A")
            self.assertIn("alpha-D-Neu5Ac", str(ctx_t.exception))

            with self.assertRaises(ValueError) as ctx_o:
                run_workbench_ops({"ops": [{"op": "arow", "from": "a", "to": "b"}]}, tdp / "bad.cdxml")
            self.assertIn("arrow", str(ctx_o.exception))


if __name__ == "__main__":
    unittest.main()
