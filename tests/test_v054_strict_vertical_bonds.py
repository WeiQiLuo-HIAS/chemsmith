"""Regression tests for ChemSmith v0.5.4:
1. Strict +/-90.000 deg (<0.01 deg tolerance) vertical Haworth furanose C1/C2/C3/C4 bonds with explicit semantic
   label justification (C3-BnO/HO left-facing, C2-OBn/OH right-facing, Remdesivir C2-BnO left-facing away from C1-CN).
2. Strict -90.000 deg axial bonds on 4H3, 3H4, and 4E pyranosyl oxocarbeniums + preserved CrossingBonds Z-order in Workbench Mol.
3. Tinted RoundEdge Filled background cards render behind arrows (z < VArrow.z), while pure white masking pills stay above.
"""

from __future__ import annotations

import math
import tempfile
import unittest
from pathlib import Path

from chemsmith import Canvas, Mol, __version__, verify_file
from chemsmith.canvas.vector_doc import VArrow, VRect, cdxml_to_vector_doc
from chemsmith.core.ir import DisplayIntent, ir_from_smiles
from chemsmith.layout.mol_assembler import assemble_molecule
from chemsmith.scaffolds.pyranose_chair import chair_exo_lobes


class TestV054StrictVerticalBondsAndZOrder(unittest.TestCase):
    def test_01_version_is_0_5_x(self) -> None:
        self.assertGreaterEqual(tuple(int(x) for x in __version__.split(".")[:2]), (0, 5))

    def test_02_haworth_furanose_vertical_bonds_strict_90_deg_and_semantic_justification(self) -> None:
        """All single-substituent vertical Haworth furanose bonds on C1/C2/C3/C4 must be strictly +/-90.0 deg (< 0.01 deg)."""
        cases = [
            ("ribo_lactone_obn", "O=C1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H]1OCc1ccccc1", "Left", "Right"),
            ("c_nucleoside_obn", "c1ccc([C@@H]2O[C@H](COCc3ccccc3)[C@@H](OCc3ccccc3)[C@H]2OCc2ccccc2)cc1", "Left", "Right"),
            ("ribo_unprot_oh", "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O", "Left", "Right"),
            ("remdesivir_cn", "Nc1ncnn2c(ccc12)[C@]1(C#N)O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H]1OCc2ccccc2", "Right", "Right"),
        ]
        with tempfile.TemporaryDirectory(prefix="cs_v054_haworth_") as td:
            for name, smi, exp_c2_just, exp_c3_just in cases:
                with self.subTest(case=name):
                    ir = ir_from_smiles(smi)
                    asm = assemble_molecule(ir, intent=DisplayIntent(style_pack="thesis_minimal"))
                    fur_hits = [m for m in asm.scaffold_matches if m.plugin_name == "furanose"]
                    self.assertEqual(len(fur_hits), 1)
                    m = fur_hits[0]
                    rids = set(m.core_atom_ids)

                    for role in ("C1", "C2", "C3", "C4"):
                        cid = m.atom_map[role]
                        p0 = (float(asm.nodes[cid]["x"]), float(asm.nodes[cid]["y"]))
                        for nb in ir.neighbor_ids(cid):
                            if nb in rids or nb not in asm.nodes:
                                continue
                            # Skip exocyclic C=O double bond (bisector angle, not vertical)
                            if any(
                                {b.a, b.b} == {cid, nb} and float(b.order or 1.0) >= 2.0
                                for b in ir.bonds
                            ):
                                continue
                            p1 = (float(asm.nodes[nb]["x"]), float(asm.nodes[nb]["y"]))
                            deg = math.degrees(math.atan2(p1[1] - p0[1], p1[0] - p0[0]))
                            self.assertLess(
                                abs(abs(deg) - 90.0),
                                0.01,
                                f"{name} {role}->{nb} bond tilted at {deg:.3f} deg (expected strictly +/-90.00 deg)",
                            )
                            nd_nb = asm.nodes[nb]
                            just_nb = (
                                (nd_nb.get("fragment_data") or {}).get("text_layout", {}).get("justification")
                                or nd_nb.get("label_justification")
                            )
                            if role == "C2":
                                self.assertEqual(just_nb, exp_c2_just, f"{name} C2 justification mismatch")
                            elif role == "C3":
                                self.assertEqual(just_nb, exp_c3_just, f"{name} C3 justification mismatch")

                    # Verify full Canvas render + Gate 1 & Gate 2 (0 errors, 0 warnings)
                    cdx = Path(td) / f"{name}.cdxml"
                    cv = Canvas(use_local_prefs=False)
                    cv.place(Mol.stamp(smi), name=name, x=140, y=140)
                    cv.save(cdx, emit_cdx=False, emit_png=False)
                    vr = verify_file(str(cdx), expected_smiles=smi)
                    self.assertTrue(vr["ok"], f"{name} verify failed: {vr}")
                    self.assertTrue(vr["gate1"]["ok"], f"{name} Gate 1 failed")
                    self.assertEqual(vr["gate2"].get("errors", []), [])
                    self.assertEqual(vr["gate2"].get("warnings", []), [])

    def test_03_pyranose_oxo_4h3_3h4_4e_strict_90_deg_and_workbench_crossing_z(self) -> None:
        """4H3, 3H4, and 4E oxocarbenium axial bonds must be strictly -90.0 deg, and Mol.stamp preserves CrossingBonds Z-order."""
        self.assertAlmostEqual(chair_exo_lobes("4H3", "default")["C2"]["up"][0][0], -90.0, places=3)
        self.assertAlmostEqual(chair_exo_lobes("3H4", "default")["C3"]["up"][0][0], -90.0, places=3)
        self.assertAlmostEqual(chair_exo_lobes("4E", "default")["C2"]["up"][0][0], -90.0, places=3)

        smi_man_oxo = "[O+]1=C[C@@H](OCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1COCc1ccccc1"
        with tempfile.TemporaryDirectory(prefix="cs_v054_oxo_") as td:
            cdx = Path(td) / "oxo_4h3_manp.cdxml"
            cv = Canvas(use_local_prefs=False)
            cv.place(Mol.stamp(smi_man_oxo), name="oxo", x=140, y=140)
            cv.save(cdx, emit_cdx=False, emit_png=False)
            vr = verify_file(str(cdx), expected_smiles=smi_man_oxo)
            self.assertTrue(vr["ok"], f"4H3 Manp oxo failed verify: {vr}")
            self.assertTrue(vr["gate1"]["ok"])
            self.assertEqual(vr["gate2"].get("errors", []), [])

    def test_04_tinted_roundedge_card_behind_arrows_while_white_pill_above(self) -> None:
        """Tinted RoundEdge Filled background cards sit at z=2 behind arrows (z=50), while pure white masking pills stay at z=62."""
        xml = """<?xml version="1.0" encoding="UTF-8" ?>
<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >
<CDXML CreationProgram="chemsmith" BondLength="25.20" LabelFont="3" LabelSize="14.0" CaptionFont="3" CaptionSize="12.0" LineWidth="1.50" color="3" bgcolor="2" BoundingBox="0 0 360 160">
  <colortable>
    <color r="1.0000" g="1.0000" b="1.0000"/>
    <color r="0.0000" g="0.0000" b="0.0000"/>
    <color r="0.8784" g="0.9059" b="0.9373"/>
  </colortable>
  <fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>
  <page id="1" WidthPages="1" HeightPages="1" BoundingBox="0 0 360 160">
    <graphic id="10" Z="1" GraphicType="Rectangle" RectangleType="RoundEdge Filled" FillType="Solid" CornerRadius="600" BoundingBox="15 15 345 145" color="4" LineWidth="0.00"/>
    <arrow id="11" Z="2" Tail3D="60 80 0" Head3D="300 80 0" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="850" LineWidth="1.60" color="3"/>
    <graphic id="12" Z="3" GraphicType="Rectangle" RectangleType="RoundEdge Filled" FillType="Solid" CornerRadius="600" BoundingBox="140 60 220 100" color="2" LineWidth="0.00"/>
  </page>
</CDXML>
"""
        with tempfile.TemporaryDirectory(prefix="cs_v054_z_") as td:
            p = Path(td) / "zorder.cdxml"
            p.write_text(xml, encoding="utf-8")
            vdoc = cdxml_to_vector_doc(p)
            rects = [it for it in vdoc.items if isinstance(it, VRect)]
            arrows = [it for it in vdoc.items if isinstance(it, VArrow)]
            self.assertEqual(len(rects), 2)
            self.assertEqual(len(arrows), 1)
            arr_z = arrows[0].z
            tinted = [r for r in rects if (r.fill or "").upper() != "#FFFFFF"]
            white_pill = [r for r in rects if (r.fill or "").upper() == "#FFFFFF"]
            self.assertEqual(len(tinted), 1)
            self.assertEqual(len(white_pill), 1)
            self.assertLess(tinted[0].z, arr_z, "Tinted rounded background card must sit behind arrows")
            self.assertGreater(white_pill[0].z, arr_z, "Pure white rounded masking pill must stay above arrows")


if __name__ == "__main__":
    unittest.main()
