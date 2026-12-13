"""Comprehensive fast regression tests for ChemSmith v0.3.4 geometry and stereochemistry fixes."""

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

from chemsmith.core.ir import DisplayIntent, ir_from_smiles
from chemsmith.layout.energy import seg_intersect
from chemsmith.layout.mol_assembler import assemble_molecule
from chemsmith.pipeline import draw_from_ir, verify_file
from chemsmith.scaffolds.furanose_haworth import FuranoseHaworthPlugin
from chemsmith.scaffolds.pyranose_chair import PyranoseChairPlugin


def _assert_clean_gates(tc: unittest.TestCase, res: dict, label: str) -> None:
    tc.assertTrue(res.get("ok"), f"{label}: draw failed: {res}")
    g1_list = res.get("gate1", [])
    tc.assertTrue(all(g.get("ok") for g in g1_list), f"{label}: Gate 1 failed: {g1_list}")
    g2 = res.get("gate2", {})
    tc.assertTrue(g2.get("ok"), f"{label}: Gate 2 failed: {g2}")
    tc.assertEqual(g2.get("errors", []), [], f"{label}: Gate 2 errors: {g2.get('errors')}")
    tc.assertEqual(g2.get("warnings", []), [], f"{label}: Gate 2 warnings: {g2.get('warnings')}")


def _assert_clean_verify(tc: unittest.TestCase, vf: dict, label: str) -> None:
    tc.assertTrue(vf.get("ok"), f"{label}: verify_file failed: {vf}")
    g1 = vf.get("gate1")
    if g1 is not None:
        tc.assertTrue(g1.get("ok"), f"{label}: verify_file Gate 1 failed: {g1}")
    g2 = vf.get("gate2", {})
    tc.assertTrue(g2.get("ok"), f"{label}: verify_file Gate 2 failed: {g2}")
    tc.assertEqual(g2.get("errors", []), [], f"{label}: verify_file Gate 2 errors: {g2.get('errors')}")
    tc.assertEqual(g2.get("warnings", []), [], f"{label}: verify_file Gate 2 warnings: {g2.get('warnings')}")


class TestV034Fixes(unittest.TestCase):
    # ------------------------------------------------------------------
    # 1. (1->6) Manf-Galp diacetonide bridge clearance with upright 0 deg D-Galp
    # ------------------------------------------------------------------
    def test_01_manf_galp_1_6_diacetonide_bridge_clearance_and_upright_galp(self) -> None:
        pyr = PyranoseChairPlugin()
        fur = FuranoseHaworthPlugin()
        epimers = {
            "manf_galp_c1_s": "CC1(C)O[C@@H]2[C@H](O1)[C@](CC(F)(F)F)(OC[C@H]1O[C@@H]3OC(C)(C)O[C@@H]3[C@@H]3OC(C)(C)O[C@H]13)O[C@@H]2[C@H]1COC(C)(C)O1",
            "manf_galp_c1_r": "CC1(C)O[C@@H]2[C@H](O1)[C@@](CC(F)(F)F)(OC[C@H]1O[C@@H]3OC(C)(C)O[C@@H]3[C@@H]3OC(C)(C)O[C@H]13)O[C@@H]2[C@H]1COC(C)(C)O1",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in epimers.items():
                ir = ir_from_smiles(smi)
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir, p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name)
                _assert_clean_verify(self, verify_file(p, expected_smiles=smi), name)

                asm = assemble_molecule(ir, DisplayIntent.from_dict({"style_pack": "thesis_clean"}))
                pm = pyr.match(ir)[0]
                fm = fur.match(ir)[0]
                lk0 = pyr.layout_2d(ir, pm, 25.2, {})

                # Upright strictly 0 deg D-Galp chair (O5 in upper half & C4->C1 axis matches 0 deg template)
                rids = [pm.atom_map[r] for r in ("O5", "C1", "C2", "C3", "C4", "C5")]
                yc = sum(asm.nodes[aid]["y"] for aid in rids) / 6.0
                self.assertLess(asm.nodes[pm.atom_map["O5"]]["y"], yc, f"{name}: D-Galp O5 must sit in upper half")
                c1_g, c4_g = pm.atom_map["C1"], pm.atom_map["C4"]
                ref_ang = math.degrees(math.atan2(lk0.coords[c1_g][1] - lk0.coords[c4_g][1], lk0.coords[c1_g][0] - lk0.coords[c4_g][0]))
                act_ang = math.degrees(math.atan2(asm.nodes[c1_g]["y"] - asm.nodes[c4_g]["y"], asm.nodes[c1_g]["x"] - asm.nodes[c4_g]["x"]))
                tilt_deg = abs(((act_ang - ref_ang + 180.0) % 360.0) - 180.0)
                self.assertLessEqual(tilt_deg, 2.0, f"{name}: D-Galp must remain upright at 0 deg (got {tilt_deg:.2f} deg)")

                # Verify glycosidic bridge bonds (C1_manf-O_br, O_br-C6_galp) have zero crossing with 3,4-isopropylidene
                c1_m = fm.atom_map["C1"]
                c6_g = pm.atom_map["C6"]
                o_br = next(iter(set(ir.neighbor_ids(c1_m)) & set(ir.neighbor_ids(c6_g))))
                c3_g, c4_g = pm.atom_map["C3"], pm.atom_map["C4"]
                g_ring = set(rids)
                o3_g = next(nb for nb in ir.neighbor_ids(c3_g) if nb not in g_ring and ir.atom_by_id(nb).element == "O")
                o4_g = next(nb for nb in ir.neighbor_ids(c4_g) if nb not in g_ring and ir.atom_by_id(nb).element == "O")
                ck34 = next(iter((set(ir.neighbor_ids(o3_g)) & set(ir.neighbor_ids(o4_g))) - g_ring))
                iso34_edges = [(c3_g, o3_g), (o3_g, ck34), (ck34, o4_g), (o4_g, c4_g)]
                bridge_edges = [(c1_m, o_br), (o_br, c6_g)]
                for u1, v1 in bridge_edges:
                    p1 = (asm.nodes[u1]["x"], asm.nodes[u1]["y"])
                    p2 = (asm.nodes[v1]["x"], asm.nodes[v1]["y"])
                    for u2, v2 in iso34_edges:
                        q1 = (asm.nodes[u2]["x"], asm.nodes[u2]["y"])
                        q2 = (asm.nodes[v2]["x"], asm.nodes[v2]["y"])
                        self.assertFalse(
                            seg_intersect(p1, p2, q1, q2),
                            f"{name}: glycosidic bridge ({u1}-{v1}) must not cross 3,4-isopropylidene ({u2}-{v2})",
                        )

    # ------------------------------------------------------------------
    # 2. Bulky axial-C1 aryl vs C2-OBn clearance (C-Naphthyl Ketoside alpha/beta)
    # ------------------------------------------------------------------
    def test_02_bulky_axial_c1_aryl_vs_c2_obn_clearance(self) -> None:
        pyr = PyranoseChairPlugin()
        epimers = {
            "c_naphthyl_alpha": "C[C@]1(c2c(O)ccc3ccccc23)O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
            "c_naphthyl_beta": "C[C@@]1(c2c(O)ccc3ccccc23)O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in epimers.items():
                ir = ir_from_smiles(smi)
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir, p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name)
                _assert_clean_verify(self, verify_file(p, expected_smiles=smi), name)

            # Specifically confirm proactive axial-C1 rightward deflection & C2-OBn leftward lobe on alpha-naphthyl epimer
            ir_a = ir_from_smiles(epimers["c_naphthyl_alpha"])
            pm_a = pyr.match(ir_a)[0]
            lk_a = pyr.layout_2d(ir_a, pm_a, 25.2, {})
            c1_id, c2_id = pm_a.atom_map["C1"], pm_a.atom_map["C2"]
            c1_ax_sites = [s for s in lk_a.exocyclic_sites if s.core_atom_id == c1_id and not s.is_up]
            c2_eq_sites = [s for s in lk_a.exocyclic_sites if s.core_atom_id == c2_id]
            self.assertEqual(len(c1_ax_sites), 1)
            self.assertEqual(len(c2_eq_sites), 1)
            # Bulky axial C1-naphthyl stays strictly vertical (dx == 0, +dy > 0.99) while C2-OBn locks down-left (-dx < 0)
            self.assertLess(abs(c1_ax_sites[0].dir_vec[0]), 1e-4, "Axial C1-naphthyl must stay strictly vertical (dx=0)")
            self.assertGreater(c1_ax_sites[0].dir_vec[1], 0.99, "Axial C1-naphthyl must point strictly down (+dy > 0.99)")
            self.assertLess(c2_eq_sites[0].dir_vec[0], -0.25, "C2-OBn should lean left clear of C1 axial shaft")

    # ------------------------------------------------------------------
    # 3. [3.3.0] envelope_330 zero-crossing 3E geometry (2 deg & 3 deg)
    # ------------------------------------------------------------------
    def test_03_envelope_330_canopy_elevation_2deg_and_3deg_oxocarbeniums(self) -> None:
        fur = FuranoseHaworthPlugin()
        bl = 25.2
        cases = {
            "manf_oxo_2deg": "CC1(C)O[C@@H]2[C@H](O1)C=[O+][C@@H]2[C@H]1COC(C)(C)O1",
            "manf_oxo_3deg": "CC1(C)O[C@@H]2[C@H](O1)C(CC(F)(F)F)=[O+][C@@H]2[C@H]1COC(C)(C)O1",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in cases.items():
                ir = ir_from_smiles(smi)
                fm = fur.match(ir)[0]
                lk = fur.layout_2d(ir, fm, bl, {"view": "envelope_330"})
                rset = set(fm.atom_map.values())
                o4_p = lk.coords[fm.atom_map["O4"]]
                c3_p = lk.coords[fm.atom_map["C3"]]
                c4_p = lk.coords[fm.atom_map["C4"]]
                o2 = next(nb for nb in ir.neighbor_ids(fm.atom_map["C2"]) if nb not in rset)
                o3 = next(nb for nb in ir.neighbor_ids(fm.atom_map["C3"]) if nb not in rset)
                d_o2_o4 = math.hypot(lk.coords[o2][0] - o4_p[0], lk.coords[o2][1] - o4_p[1]) / bl
                d_o3_o4 = math.hypot(lk.coords[o3][0] - o4_p[0], lk.coords[o3][1] - o4_p[1]) / bl
                self.assertGreaterEqual(d_o2_o4, 1.80, f"{name}: d(O2,O4+)={d_o2_o4:.3f} BL (expected >= 1.80 BL)")
                self.assertGreaterEqual(d_o3_o4, 1.80, f"{name}: d(O3,O4+)={d_o3_o4:.3f} BL (expected >= 1.80 BL)")
                self.assertLess(lk.coords[o3][1], c3_p[1] - 0.80 * bl, f"{name}: O3 must sit straight above C3")
                self.assertLess(lk.coords[o2][0], c4_p[0], f"{name}: O2 must sit cleanly left of C4")
                self.assertEqual(lk.extra_crossing_pairs, [], f"{name}: zero-crossing 3E [3.3.0] must have 0 crossings")

                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(
                    ir,
                    p,
                    intent={"style_pack": "thesis_clean", "orientations": {"fur_1": {"view": "envelope_330"}}},
                    emit_svg=False,
                    emit_png=False,
                )
                _assert_clean_gates(self, res, name)
                _assert_clean_verify(self, verify_file(p, expected_smiles=smi), name)

    # ------------------------------------------------------------------
    # 4. Unassigned C1 alpha/beta auto-Wavy + unspecified C=N E/Z + strict negative guards
    # ------------------------------------------------------------------
    def test_04_unassigned_c1_auto_wavy_and_unspecified_imine_ez_with_negative_guards(self) -> None:
        positive_cases = {
            "unassigned_cn_nphth": "CC(=O)OC[C@H]1OC(C#N)[C@H](N2C(=O)c3ccccc3C2=O)[C@@H](OC(C)=O)[C@@H]1OC(C)=O",
            "unassigned_imine_cno": "CC(=O)OC[C@H]1OC(C=NO)[C@H](OC(C)=O)[C@@H](OC(C)=O)[C@@H]1OC(C)=O",
            "unassigned_oh_glcp": "O[C@H]1[C@H](O)[C@@H](CO)OC(O)[C@@H]1O",
            "specE_plus_unspec_cno": "OC[C@H]1OC(/C=C/C=NO)[C@H](O)[C@@H](O)[C@@H]1O",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in positive_cases.items():
                ir = ir_from_smiles(smi)
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir, p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name)
                _assert_clean_verify(self, verify_file(p, expected_smiles=smi), name)

                root = ET.fromstring(p.read_text(encoding="utf-8"))
                wavy_bonds = [b for b in root.iter("b") if b.attrib.get("Display") == "Wavy"]
                self.assertGreaterEqual(len(wavy_bonds), 1, f"{name}: expected automatic Display='Wavy' bond at C1")

            # Negative security checks: Gate 1 MUST strictly reject mismatched explicit E/Z and wavy vs specified C1!
            neg_cases = [
                ("explicit_cn_z_vs_e", r"C/C=N\O", r"C/C=N/O"),
                ("explicit_alkene_e_plus_unspec_cno_vs_z", r"OC(/C=C/C=NO)", r"OC(/C=C\C=NO)"),
                (
                    "wavy_c1_vs_specified_c1",
                    "CC(=O)OC[C@H]1OC(C#N)[C@H](N2C(=O)c3ccccc3C2=O)[C@@H](OC(C)=O)[C@@H]1OC(C)=O",
                    "CC(=O)OC[C@H]1O[C@H](C#N)[C@H](N2C(=O)c3ccccc3C2=O)[C@@H](OC(C)=O)[C@@H]1OC(C)=O",
                ),
            ]
            for name, draw_smi, wrong_smi in neg_cases:
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir_from_smiles(draw_smi), p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, f"{name}_draw")
                _assert_clean_verify(self, verify_file(p, expected_smiles=draw_smi), f"{name}_self")

                vf_wrong = verify_file(p, expected_smiles=wrong_smi)
                self.assertFalse(vf_wrong["ok"], f"{name}: Gate 1 must reject mismatched stereo {wrong_smi!r}")
                self.assertFalse(vf_wrong["gate1"]["ok"], f"{name}: Gate 1 ok must be False for {wrong_smi!r}")

    # ------------------------------------------------------------------
    # 5. General exocyclic -CH2-X outward RIGHT zigzag preference
    # ------------------------------------------------------------------
    def test_05_exocyclic_ch2_x_outward_right_zigzag(self) -> None:
        fur = FuranoseHaworthPlugin()
        cases = [
            ("ch2_poph2_full", "CC1(C)O[C@@H]2[C@H](O1)[C@](O)(CP(=O)(c1ccccc1)c1ccccc1)O[C@@H]2[C@H]1COC(C)(C)O1", None),
            ("ch2_poph2_star", "CC1(C)O[C@@H]2[C@H](O1)[C@](O)(C[*])O[C@@H]2[C@H]1COC(C)(C)O1", "P(O)Ph2"),
            ("ch2_cf3", "CC1(C)O[C@@H]2[C@H](O1)[C@](O)(CC(F)(F)F)O[C@@H]2[C@H]1COC(C)(C)O1", None),
            ("ch2_co2me", "CC1(C)O[C@@H]2[C@H](O1)[C@](O)(CC(=O)OC)O[C@@H]2[C@H]1COC(C)(C)O1", None),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi, star_label in cases:
                ir = ir_from_smiles(smi)
                if star_label:
                    for a in ir.atoms:
                        if a.element == "*":
                            a.label = star_label
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir, p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name)
                vf = verify_file(p, expected_ir=ir) if star_label else verify_file(p, expected_smiles=smi)
                _assert_clean_verify(self, vf, name)

                asm = assemble_molecule(ir, DisplayIntent.from_dict({"style_pack": "thesis_clean"}))
                fm = fur.match(ir)[0]
                c1_id = fm.atom_map["C1"]
                rset = set(fm.atom_map.values())
                ch2_id = next(nb for nb in ir.neighbor_ids(c1_id) if nb not in rset and ir.atom_by_id(nb).element == "C")
                x_nbs = [nb for nb in ir.neighbor_ids(ch2_id) if nb != c1_id and nb in asm.nodes]
                self.assertTrue(x_nbs, f"{name}: expected non-ring substituent atom X bonded to CH2")
                for x_id in x_nbs:
                    dx = asm.nodes[x_id]["x"] - asm.nodes[ch2_id]["x"]
                    self.assertGreater(
                        dx,
                        0.0,
                        f"{name}: exocyclic CH2->X must extend outward RIGHT (dx={dx:.2f} <= 0)",
                    )


if __name__ == "__main__":
    unittest.main(verbosity=2)
