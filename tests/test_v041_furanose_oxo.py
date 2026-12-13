"""Fast targeted tests for ChemSmith v0.4.1 zero-crossing [3.3.0] / 3E furanosyl oxocarbenium & flat disaccharide 2,3-acetal folding."""

from __future__ import annotations

import math
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.core import DisplayIntent, compile_sugar_spec, ir_from_smiles
from chemsmith.layout import assemble_molecule
from chemsmith.pipeline import draw_from_ir, verify_file
from chemsmith.scaffolds import FuranoseHaworthPlugin, RING_TEMPLATES


def _assert_clean_gates(tc: unittest.TestCase, res: dict, label: str) -> None:
    tc.assertTrue(res.get("ok"), f"{label}: draw_from_ir failed: {res}")
    g1 = res.get("gate1", [])
    if isinstance(g1, list):
        tc.assertTrue(all(g.get("ok") for g in g1), f"{label}: gate1 failed: {g1}")
    else:
        tc.assertTrue(g1.get("ok", True), f"{label}: gate1 failed: {g1}")
    g2 = res.get("gate2", {})
    tc.assertTrue(g2.get("ok", True), f"{label}: gate2 failed: {g2}")
    tc.assertEqual(g2.get("errors", []), [], f"{label}: gate2 errors: {g2.get('errors')}")


class TestV041FuranoseOxoAndFlatDisaccharide(unittest.TestCase):
    # ------------------------------------------------------------------
    # 1. Zero-crossing [3.3.0] bicyclic 3E furanosyl oxocarbenium geometry
    # ------------------------------------------------------------------
    def test_01_bicyclic_330_zero_crossing_3E_oxocarbenium_variants(self) -> None:
        fur = FuranoseHaworthPlugin()
        bl = 25.2

        # Verify template ring geometry directly (all 5 bonds in 0.85..1.10 BL, C4-O4 & C2-C1 strictly horizontal)
        for key in ("furanose_oxo_3E", "furanose_oxo_3E_left", "furanose_oxo_bicyclic_330"):
            tpl = RING_TEMPLATES[key]
            c = tpl.coords
            self.assertAlmostEqual(c["C4"][1], c["O4"][1], places=4, msg=f"{key}: C4-O4 must be horizontal")
            self.assertAlmostEqual(c["C2"][1], c["C1"][1], places=4, msg=f"{key}: C2-C1 must be horizontal")
            self.assertLess(c["C3"][1], c["C4"][1], f"{key}: C3 flap must sit above C4-O4")
            for k in range(5):
                p0 = c[tpl.role_order[k]]
                p1 = c[tpl.role_order[(k + 1) % 5]]
                el = math.hypot(p1[0] - p0[0], p1[1] - p0[1])
                self.assertTrue(0.85 <= el <= 1.12, f"{key} edge {k} length {el:.3f} BL out of [0.85, 1.12]")

        dmanf_cases = {
            "dmanf_330_me": "CC1(C)O[C@@H]2[C@H](O1)C(C)=[O+][C@@H]2[C@H]1COC(C)(C)O1",
            "dmanf_330_ch2cf3": "CC1(C)O[C@@H]2[C@H](O1)C(CC(F)(F)F)=[O+][C@@H]2[C@H]1COC(C)(C)O1",
            "dmanf_330_2deg": "CC1(C)O[C@@H]2[C@H](O1)C=[O+][C@@H]2[C@H]1COC(C)(C)O1",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in dmanf_cases.items():
                ir = ir_from_smiles(smi)
                fm = fur.match(ir)[0]
                lk = fur.layout_2d(ir, fm, bl, {})
                amap = fm.atom_map
                o4, c1, c2, c3, c4, c5 = amap["O4"], amap["C1"], amap["C2"], amap["C3"], amap["C4"], amap["C5"]
                rset = {o4, c1, c2, c3, c4}

                # Horizontal C4-O4+ back & C2-C1 front Bold, C3->C2 WedgeBegin, ZERO crossings
                self.assertAlmostEqual(lk.coords[c4][1], lk.coords[o4][1], delta=1e-3, msg=f"{name}: C4-O4+ not horizontal")
                self.assertAlmostEqual(lk.coords[c2][1], lk.coords[c1][1], delta=1e-3, msg=f"{name}: C2-C1 not horizontal")
                self.assertEqual(lk.bond_styles[(c2, c1)]["display"], "Bold")
                self.assertEqual(lk.bond_styles[(c3, c2)]["display"], "WedgeBegin")
                self.assertEqual(lk.extra_crossing_pairs, [], f"{name}: must have zero ring crossings")

                # 2,3-O-isopropylidene on upper-left exterior (x < x_C4)
                o2 = next(n for n in ir.neighbor_ids(c2) if n not in rset)
                o3 = next(n for n in ir.neighbor_ids(c3) if n not in rset)
                ck23 = next(iter((set(ir.neighbor_ids(o2)) & set(ir.neighbor_ids(o3))) - rset))
                self.assertLess(lk.coords[ck23][0], lk.coords[c3][0], f"{name}: Ck23 must sit left of C3")
                self.assertLess(lk.coords[o3][0], lk.coords[c4][0], f"{name}: O3 must sit left of C4")
                self.assertLess(lk.coords[o2][0], lk.coords[c2][0], f"{name}: O2 must sit left of C2")
                self.assertAlmostEqual(lk.coords[o3][0], lk.coords[c3][0], delta=1e-3, msg=f"{name}: C3->O3 straight UP")
                self.assertLess(lk.coords[o3][1], lk.coords[c3][1], f"{name}: O3 must sit above C3")

                # 5,6-O-isopropylidene standing cleanly ABOVE C4 (y_Ck56 < y_C5 < y_C4)
                c6 = amap["C6"]
                o5 = next(n for n in ir.neighbor_ids(c5) if n not in (c4, c6))
                o6 = next(n for n in ir.neighbor_ids(c6) if n != c5)
                ck56 = next(iter((set(ir.neighbor_ids(o5)) & set(ir.neighbor_ids(o6))) - {c5, c6}))
                self.assertLess(lk.coords[c5][1], lk.coords[c4][1], f"{name}: C5 must stand above C4")
                self.assertLess(lk.coords[ck56][1], lk.coords[c5][1], f"{name}: 5,6-ketal must stand above C5")

                # Full pipeline: zero CrossingBonds, inner C1=O4+ double bond, Gate 1 + Gate 2 + verify_file pass
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir, p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name)
                self.assertTrue(verify_file(p, expected_smiles=smi)["ok"], f"{name}: verify_file failed")
                txt = p.read_text(encoding="utf-8")
                self.assertNotIn("CrossingBonds=", txt, f"{name}: must emit zero CrossingBonds")

            # Also verify C4-epimer variants pass Gate 1 + Gate 2 + verify_file cleanly
            for name, smi in (
                ("epimer_330_me", "CC1=[O+][C@@H]([C@H]2OC(C)(C)OC2)[C@@H]2OC(C)(C)O[C@H]12"),
                ("epimer_330_ch2cf3", "FC(F)(F)CC1=[O+][C@@H]([C@H]2OC(C)(C)OC2)[C@@H]2OC(C)(C)O[C@H]12"),
            ):
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir_from_smiles(smi), p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name)
                self.assertTrue(verify_file(p, expected_smiles=smi)["ok"], f"{name}: verify_file failed")

    # ------------------------------------------------------------------
    # 2. Monocyclic 3E furanosyl oxocarbenium (zero-crossing 3-UP/2-DOWN & trans)
    # ------------------------------------------------------------------
    def test_02_monocyclic_3E_furanosyl_oxocarbenium(self) -> None:
        cases = {
            "mono_3E_3u2d_me": ("CC1=[O+]C[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1", {"conformer": "3E"}, True),
            "mono_3E_left_zero_cross": ("CC1=[O+]C[C@@H](OCc2ccccc2)[C@@H]1OCc1ccccc1", {"conformer": "3E", "view": "left_anomer"}, True),
            "mono_3E_left_trans": ("CC1=[O+]C[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1", {"conformer": "3E", "view": "left_anomer"}, False),
            "mono_3E_ribf": ("C1=[O+][C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@@H]1OCc1ccccc1", {"conformer": "3E"}, False),
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, (smi, ori, expect_zero_cross) in cases.items():
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(
                    ir_from_smiles(smi),
                    p,
                    intent={"style_pack": "thesis_clean", "orientations": {"fur_1": ori}},
                    emit_svg=False,
                    emit_png=False,
                )
                _assert_clean_gates(self, res, name)
                self.assertTrue(verify_file(p, expected_smiles=smi)["ok"], f"{name}: verify_file failed")
                txt = p.read_text(encoding="utf-8")
                self.assertIn('Display="Bold"', txt)
                self.assertIn('Display="WedgeBegin"', txt)
                if expect_zero_cross:
                    self.assertNotIn("CrossingBonds=", txt, f"{name}: expected zero CrossingBonds")

    # ------------------------------------------------------------------
    # 3. Disaccharide (1->6) Manf-Galp diacetonide: flat 2,3-isopropylidene strictly downward
    # ------------------------------------------------------------------
    def test_03_disaccharide_manf_galp_flat_23_isopropylidene_downward(self) -> None:
        fur = FuranoseHaworthPlugin()
        cases = {
            "manf_galp_smiles_c1r": (
                ir_from_smiles(
                    "CC1(C)O[C@@H]2[C@H](O1)[C@@](CC(F)(F)F)(OC[C@H]1O[C@@H]3OC(C)(C)O[C@@H]3[C@@H]3OC(C)(C)O[C@H]13)O[C@@H]2[C@H]1COC(C)(C)O1"
                ),
                "CC1(C)O[C@@H]2[C@H](O1)[C@@](CC(F)(F)F)(OC[C@H]1O[C@@H]3OC(C)(C)O[C@@H]3[C@@H]3OC(C)(C)O[C@H]13)O[C@@H]2[C@H]1COC(C)(C)O1",
            ),
            "manf_galp_smiles_c1s": (
                ir_from_smiles(
                    "CC1(C)O[C@@H]2[C@H](O1)[C@](CC(F)(F)F)(OC[C@H]1O[C@@H]3OC(C)(C)O[C@@H]3[C@@H]3OC(C)(C)O[C@H]13)O[C@@H]2[C@H]1COC(C)(C)O1"
                ),
                "CC1(C)O[C@@H]2[C@H](O1)[C@](CC(F)(F)F)(OC[C@H]1O[C@@H]3OC(C)(C)O[C@@H]3[C@@H]3OC(C)(C)O[C@H]13)O[C@@H]2[C@H]1COC(C)(C)O1",
            ),
            "manf_galp_sugar_spec": (
                compile_sugar_spec({
                    "residues": {
                        "d": {"sugar": "alpha-D-Manf", "acetals": [["C2", "C3"], ["C5", "C6"]], "anomeric_quat": {"beta": "CH2CF3"}},
                        "a": {"sugar": "alpha-D-Galp", "acetals": [["C1", "C2"], ["C3", "C4"]]},
                    },
                    "linkages": [{"from": "d.C1", "to": "a.C6", "anomer": "alpha"}],
                }),
                None,
            ),
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, (ir, exp_smi) in cases.items():
                asm = assemble_molecule(ir, DisplayIntent.from_dict({"style_pack": "thesis_clean"}))
                fm = fur.match(ir)[0]
                o4, c2, c3 = fm.atom_map["O4"], fm.atom_map["C2"], fm.atom_map["C3"]
                rset = set(fm.core_atom_ids)
                o2 = next(n for n in ir.neighbor_ids(c2) if n not in rset)
                o3 = next(n for n in ir.neighbor_ids(c3) if n not in rset)
                ck23 = next(iter((set(ir.neighbor_ids(o2)) & set(ir.neighbor_ids(o3))) - rset))

                # Flat pentagon: O4 sits at top, 2,3-O-isopropylidene ketal sits strictly BELOW C2-C3, zero crossings
                self.assertLess(asm.nodes[o4]["y"], min(asm.nodes[c2]["y"], asm.nodes[c3]["y"]), f"{name}: O4 must sit at top")
                self.assertGreater(
                    asm.nodes[ck23]["y"],
                    max(asm.nodes[c2]["y"], asm.nodes[c3]["y"]),
                    f"{name}: 2,3-O-isopropylidene ketal must fold cleanly downward below C3-C2",
                )

                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir, p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name)
                vf = verify_file(p, expected_smiles=exp_smi) if exp_smi else verify_file(p)
                self.assertTrue(vf["ok"], f"{name}: verify_file failed: {vf}")
                self.assertNotIn("CrossingBonds=", p.read_text(encoding="utf-8"), f"{name}: expected zero crossings")


if __name__ == "__main__":
    unittest.main(verbosity=2)
