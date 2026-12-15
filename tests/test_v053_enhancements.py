"""Regression tests for ChemSmith v0.5.3 enhancements:
1. Symmetric anhydride bracket2 / square shorthand in Workbench Mol.stamp & Canvas.
2. CAS 4064-06-6 1,2:3,4-di-O-isopropylidene-alpha-D-Galp flat regular hexagon projection (monomer, flip_h, disaccharides).
3. Native ChemDraw vector screening table primitive (Canvas.table + run_workbench_ops 'table' + lossless .csmith.json round-trip).
"""

from __future__ import annotations

import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from chemsmith import Canvas, Mol, __version__, run_workbench_ops, verify_file


_MNBA_SMILES = "Cc1cccc([N+](=O)[O-])c1C(=O)OC(=O)c1c(C)cccc1[N+](=O)[O-]"
_GAL_DIACETONIDE_SMI = "CC1(C)O[C@H]2O[C@H](CO)[C@@H]3OC(C)(C)O[C@@H]3[C@H]2O1"
_DISACCH_MANF_GAL_SMI = (
    "CC1(C)O[C@H]2[C@@H](O1)[C@@H](CO[C@@]1(CC(F)(F)F)O[C@H]([C@H]3COC(C)(C)O3)"
    "[C@@H]3OC(C)(C)O[C@@H]31)O[C@@H]1OC(C)(C)O[C@@H]12"
)
_DISACCH_GLC_GAL_SMI = (
    "CC1(C)O[C@H]2[C@@H](O1)[C@@H](CO[C@H]1O[C@H](COCc3ccccc3)[C@@H](OCc3ccccc3)"
    "[C@H](OCc3ccccc3)[C@H]1OCc1ccccc1)O[C@@H]1OC(C)(C)O[C@@H]12"
)


class TestV053Enhancements(unittest.TestCase):
    def test_01_version_is_0_5_x(self) -> None:
        self.assertGreaterEqual(tuple(int(x) for x in __version__.split(".")[:2]), (0, 5))

    def test_02_symmetric_anhydride_bracket2_and_square_shorthand_roundtrip(self) -> None:
        """Mol.stamp(..., anhydride_shorthand='bracket2'|'square') emits curved/square brackets + subscript 2 and round-trips losslessly."""
        with tempfile.TemporaryDirectory(prefix="cs_v053_anh_") as td:
            cdx = Path(td) / "mnba_modes.cdxml"
            cv = Canvas(use_local_prefs=False)
            h_full = cv.place(Mol.stamp(_MNBA_SMILES), name="full", x=40, y=100)
            h_rnd = cv.place(Mol.stamp(_MNBA_SMILES, anhydride_shorthand="bracket2"), name="rnd", right_of=h_full, gap=50)
            h_sq = cv.place(Mol.stamp(_MNBA_SMILES, anhydride_shorthand="square"), name="sq", right_of=h_rnd, gap=50)

            # Bit-for-bit .csmith.json round-trip
            xml_before, pw1, ph1 = cv.to_cdxml_text()
            cv2 = Canvas.from_doc(cv.to_doc())
            xml_after, pw2, ph2 = cv2.to_cdxml_text()
            self.assertEqual(xml_before, xml_after)
            self.assertAlmostEqual(pw1, pw2, places=3)
            self.assertAlmostEqual(ph1, ph2, places=3)

            cv.save(cdx, emit_cdx=True, emit_png=False)
            vr = verify_file(str(cdx))
            self.assertTrue(vr["ok"], f"MNBA shorthand modes failed verify: {vr}")

            root = ET.parse(cdx).getroot()
            brackets = root.findall(".//page/graphic[@GraphicType='Bracket']")
            btypes = sorted(b.attrib.get("BracketType", "") for b in brackets)
            self.assertEqual(btypes, ["Round", "Round", "Square", "Square"])
            repeat_twos = [
                "".join(s.text or "" for s in t.findall("s")).strip()
                for t in root.findall(".//page/t")
                if "".join(s.text or "" for s in t.findall("s")).strip() == "2"
            ]
            self.assertEqual(len(repeat_twos), 2)
            # Compact shorthand must be significantly narrower than full expanded MNBA
            self.assertLess(h_rnd.width, h_full.width * 0.72)

    def test_03_diacetonide_gal_flat_hexagon_monomer_and_flip_h(self) -> None:
        """CAS 4064-06-6 flat regular hexagon projection & 3D flip_h must preserve all 5 stereocenters (Gate 1 = True)."""
        with tempfile.TemporaryDirectory(prefix="cs_v053_gal_") as td:
            for tag, do_flip in (("flat", False), ("flat_fliph", True)):
                cdx = Path(td) / f"gal_{tag}.cdxml"
                cv = Canvas(use_local_prefs=False)
                m = Mol.stamp("diacetonide_gal_flat")
                if do_flip:
                    m.flip_h()
                cv.place(m, name=tag, x=120, y=120)

                xml1, _, _ = cv.to_cdxml_text()
                xml2, _, _ = Canvas.from_doc(cv.to_doc()).to_cdxml_text()
                self.assertEqual(xml1, xml2)

                cv.save(cdx, emit_cdx=False, emit_png=False)
                vr = verify_file(str(cdx), expected_smiles=_GAL_DIACETONIDE_SMI)
                self.assertTrue(vr["ok"], f"{tag} verify failed: {vr}")
                self.assertTrue(vr["gate1"]["ok"], f"{tag} Gate 1 stereo failed")
                self.assertEqual(vr["gate2"].get("errors", []), [])

                # All 6 ring bonds must be plain solid (no chair Bold), and 5 stereo exocyclic wedges/hashes emitted
                root = ET.parse(cdx).getroot()
                disps = [b.attrib.get("Display", "") for b in root.findall(".//page/fragment/b")]
                self.assertNotIn("Bold", disps)
                self.assertEqual(disps.count("WedgeBegin") + disps.count("WedgedHashBegin"), 5)

    def test_04_diacetonide_flat_disaccharides_selective_pyranose_and_furanose(self) -> None:
        """conformer='diacetonide_flat' draws diacetonide-Galp as flat hexagon while keeping ordinary Glcp donor in 4C1 chair."""
        with tempfile.TemporaryDirectory(prefix="cs_v053_disacch_") as td:
            for tag, smi, expect_bold in (
                ("manf_gal", _DISACCH_MANF_GAL_SMI, False),
                ("glc_gal", _DISACCH_GLC_GAL_SMI, True),
            ):
                cdx = Path(td) / f"{tag}.cdxml"
                cv = Canvas(use_local_prefs=False)
                cv.place(Mol.stamp(smi, conformer="diacetonide_flat"), name=tag, x=160, y=160)
                cv.save(cdx, emit_cdx=False, emit_png=False)

                vr = verify_file(str(cdx), expected_smiles=smi)
                self.assertTrue(vr["ok"], f"{tag} verify failed: {vr}")
                self.assertTrue(vr["gate1"]["ok"], f"{tag} Gate 1 failed")
                self.assertEqual(vr["gate2"].get("errors", []), [])

                root = ET.parse(cdx).getroot()
                disps = [b.attrib.get("Display", "") for b in root.findall(".//page/fragment/b")]
                if expect_bold:
                    self.assertIn("Bold", disps, "Normal Glcp donor should remain a 4C1 chair with Bold front bond")
                self.assertGreaterEqual(disps.count("WedgeBegin") + disps.count("WedgedHashBegin"), 5)

    def test_05_canvas_table_three_line_dual_column_ops_and_doc_roundtrip(self) -> None:
        """Canvas.table and run_workbench_ops 'table' emit native rules, shaded rects, rich scripts, dashed dual-column divider, and round-trip losslessly."""
        with tempfile.TemporaryDirectory(prefix="cs_v053_tbl_") as td:
            cdx_path = Path(td) / "opt_table.cdxml"
            rows_12 = [
                [str(i + 1), f"Ph₃PAuNTf₂ ({5 if i < 10 else 10} mol%)", f"CH₂Cl₂, -{10 + i * 2} °C", f"{60 + i * 2}% ({3 + i}:1)"]
                for i in range(12)
            ]
            spec = {
                "output": str(cdx_path),
                "preset": "thesis_a4",
                "use_local_prefs": False,
                "ops": [
                    {"op": "stamp", "as": "acc", "template": "diacetonide_gal_flat"},
                    {"op": "stamp", "as": "prod", "smiles": _DISACCH_MANF_GAL_SMI, "conformer": "diacetonide_flat"},
                    {"op": "place", "mol": "acc", "as": "h_acc", "x": 140, "y": 100},
                    {"op": "step", "from": "h_acc", "mol": "prod", "as": "h_prod", "above": "Ph₃PAuNTf₂ (5 mol%)", "below": "CH₂Cl₂, -20 °C"},
                    {"op": "group", "members": ["h_acc", "h_prod"], "as": "rxn"},
                    {
                        "op": "table",
                        "as": "tbl",
                        "below": "rxn",
                        "gap": 24,
                        "style": "shaded_header",
                        "two_column": "auto",
                        "split_after": 10,
                        "highlight_rows": [11],
                        "headers": ["Entry", "Catalyst", "Conditions", "Yield (α:β)ᵃ"],
                        "rows": rows_12,
                        "footnotes": ["ᵃ Yields determined by ¹⁹F NMR using PhCF₃ internal standard."],
                    },
                ],
            }
            res = run_workbench_ops(spec, emit_cdx=True, emit_png=False, emit_doc=True)
            self.assertTrue(res["ok"])
            self.assertTrue(Path(res["cdxml"]).is_file())
            self.assertTrue(Path(res["cdx"]).is_file())
            self.assertTrue(Path(res["doc"]).is_file())

            # Reload .csmith.json and verify bit-for-bit identical CDXML
            cv_reloaded = Canvas.load_doc(res["doc"])
            xml_orig = Path(res["cdxml"]).read_text(encoding="utf-8")
            xml_reloaded, _, _ = cv_reloaded.to_cdxml_text()
            self.assertEqual(xml_orig, xml_reloaded)

            vr = verify_file(str(cdx_path))
            self.assertTrue(vr["ok"], f"Vector screening table failed Gate 2: {vr}")

            root = ET.parse(cdx_path).getroot()
            # Header shading + highlighted row shading rectangles
            solid_rects = [
                g for g in root.findall(".//page/graphic[@GraphicType='Rectangle']")
                if g.attrib.get("FillType") == "Solid"
            ]
            self.assertGreaterEqual(len(solid_rects), 2)
            # Horizontal rules (3) + vertical dashed two-column divider (1)
            dashed_lines = [
                g for g in root.findall(".//page/graphic[@GraphicType='Line']")
                if g.attrib.get("LineType") == "Dashed"
            ]
            self.assertEqual(len(dashed_lines), 1)
            # Native CDXML subscript (32) & superscript (64) inside table cells & footnotes
            faces = {s.attrib.get("face", "") for s in root.findall(".//page/t/s")}
            self.assertIn("32", faces)
            self.assertIn("64", faces)


if __name__ == "__main__":
    unittest.main()
