"""Regression & contract tests for ChemSmith v0.5.10 speed, discrete zero-tilt layout, and orthogonal primitives."""

from __future__ import annotations

import math
import tempfile
import time
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from chemsmith.core.ir import ir_from_smiles
from chemsmith.layout.mol_assembler import assemble_molecule, clear_assemble_cache
from chemsmith.recipe import render_recipe
from chemsmith.workbench import Canvas, Mol, run_workbench_ops


SMI_LAC_AC_EXO = (
    "C=C1O[C@H](COC(=O)C)[C@@H](O[C@@H]2O[C@H](COC(=O)C)[C@H](OC(=O)C)"
    "[C@H](OC(=O)C)[C@H]2OC(=O)C)[C@H](OC(=O)C)[C@H]1OC(=O)C"
)
SMI_LAC_TES_EXO = (
    "C=C1O[C@H](CO[Si](CC)(CC)CC)[C@@H](O[C@@H]2O[C@H](CO[Si](CC)(CC)CC)"
    "[C@H](O[Si](CC)(CC)CC)[C@H](O[Si](CC)(CC)CC)[C@H]2O[Si](CC)(CC)CC)"
    "[C@H](O[Si](CC)(CC)CC)[C@H]1O[Si](CC)(CC)CC"
)
SMI_LAC_OH_EXO = (
    "C=C1O[C@H](CO)[C@@H](O[C@@H]2O[C@H](CO)[C@H](O)[C@H](O)[C@H]2O)[C@H](O)[C@H]1O"
)
SMI_L_RHA = "CO[C@@H]1O[C@@H](C)[C@H](O)[C@@H](O)[C@@H]1O"
SMI_BT_SO2ME = "CS(=O)(=O)c1nc2ccccc2s1"
SMI_GLC_AC_OH = "O[C@H]1O[C@H](COC(=O)C)[C@@H](OC(=O)C)[C@H](OC(=O)C)[C@H]1OC(=O)C"


class TestV0510SpeedDiscretePrimitives(unittest.TestCase):
    def test_lactose_ac_and_tes_fast_zero_tilt_and_exact_c6_angles(self) -> None:
        """Both hepta-OAc and hepta-TES lactose exo-glycals stay strictly 0 deg upright, fast, and C6 = -30.0 deg."""
        clear_assemble_cache()
        for name, smi in (("lac_ac_exo", SMI_LAC_AC_EXO), ("lac_tes_exo", SMI_LAC_TES_EXO)):
            t0 = time.perf_counter()
            m1 = Mol.stamp(smiles=smi)
            dt_cold = time.perf_counter() - t0
            t1 = time.perf_counter()
            m2 = Mol.stamp(smiles=smi)
            dt_warm = time.perf_counter() - t1

            self.assertLess(dt_cold, 2.5, f"{name} cold stamp too slow: {dt_cold:.3f}s")
            self.assertLess(dt_warm, 0.3, f"{name} warm cached stamp too slow: {dt_warm:.3f}s")

            ir = ir_from_smiles(smi)
            asm = assemble_molecule(ir)
            self.assertEqual(len(asm.scaffold_matches), 2)
            for sm in asm.scaffold_matches:
                # Every C6-OPG flips outward at exact -30.00 deg on both rings
                c6 = sm.atom_map.get("C6")
                c5 = sm.atom_map.get("C5")
                self.assertIsNotNone(c6)
                x1, y1 = asm.nodes[c6]["x"], asm.nodes[c6]["y"]
                for b in asm.bonds:
                    other = b["e"] if b["b"] == c6 else (b["b"] if b["e"] == c6 else None)
                    if other and other != c5 and other in asm.nodes:
                        ang = math.degrees(math.atan2(asm.nodes[other]["y"] - y1, asm.nodes[other]["x"] - x1))
                        self.assertAlmostEqual(ang, -30.0, delta=0.5, msg=f"{name} {sm.match_id} C6 angle={ang}")

            # Verify zero near-vertical drifted axial/ring bonds on top-level fragment
            with tempfile.TemporaryDirectory() as tmp:
                out_p = Path(tmp) / f"{name}.cdxml"
                cv = Canvas(preset="paper")
                cv.place(m1, at=(200, 140))
                res = cv.save(out_p, emit_cdx=False, emit_png=False, emit_svg=False)
                self.assertTrue(res["ok"], f"{name} gate2 failed: {res.get('gate2')}")
                root = ET.fromstring(out_p.read_text(encoding="utf-8"))
                frag = root.find(".//page/fragment")
                assert frag is not None
                pts = {n.attrib["id"]: tuple(map(float, n.attrib["p"].split())) for n in frag.findall("./n") if "p" in n.attrib}
                for b in frag.findall("./b"):
                    u, v = b.attrib["B"], b.attrib["E"]
                    if u in pts and v in pts:
                        ang = math.degrees(math.atan2(pts[v][1] - pts[u][1], pts[v][0] - pts[u][0]))
                        if abs(abs(ang) - 90.0) < 10.0:
                            self.assertAlmostEqual(abs(ang), 90.0, delta=0.2, msg=f"{name} bond {u}->{v} drifted: {ang}")

    def test_terminal_carbons_and_label_bond_compensation(self) -> None:
        """Unified terminal_carbons ('all_me', 'alkene_ch2', 'all') + label_bond_compensation work in Mol & recipe."""
        # 1. Exo-glycal =CH2 label via terminal_carbons="all" + optical compensation
        m_base = Mol.stamp(smiles=SMI_LAC_TES_EXO, terminal_carbons="all", label_bond_compensation=0.0)
        m_comp = Mol.stamp(smiles=SMI_LAC_TES_EXO, terminal_carbons="all", label_bond_compensation=0.12)
        with tempfile.TemporaryDirectory() as tmp:
            p_base = Path(tmp) / "base.cdxml"
            p_comp = Path(tmp) / "comp.cdxml"
            cv1 = Canvas(preset="paper")
            cv1.place(m_base, at=(200, 140))
            r1 = cv1.save(p_base, emit_cdx=False, emit_png=False, emit_svg=False)
            cv2 = Canvas(preset="paper")
            cv2.place(m_comp, at=(200, 140))
            r2 = cv2.save(p_comp, emit_cdx=False, emit_png=False, emit_svg=False)
            self.assertTrue(r1["ok"], r1.get("gate2"))
            self.assertTrue(r2["ok"], r2.get("gate2"))
            txt_comp = p_comp.read_text(encoding="utf-8")
            self.assertIn("CH", txt_comp)
            self.assertIn('face="32">2</s>', txt_comp)

            # Check compensated terminal bond is strictly longer than uncompensated bond
            def _mean_terminal_bond_len(xml_text: str) -> float:
                rt = ET.fromstring(xml_text)
                fg = rt.find(".//page/fragment")
                assert fg is not None
                pts = {n.attrib["id"]: tuple(map(float, n.attrib["p"].split())) for n in fg.findall("./n") if "p" in n.attrib}
                deg = {}
                bnds = []
                for b in fg.findall("./b"):
                    u, v = b.attrib["B"], b.attrib["E"]
                    deg[u] = deg.get(u, 0) + 1
                    deg[v] = deg.get(v, 0) + 1
                    bnds.append((u, v))
                lens = [
                    math.hypot(pts[v][0] - pts[u][0], pts[v][1] - pts[u][1])
                    for u, v in bnds
                    if u in pts and v in pts and (deg.get(u) == 1 or deg.get(v) == 1)
                ]
                return sum(lens) / max(1, len(lens))

            self.assertGreater(_mean_terminal_bond_len(txt_comp), _mean_terminal_bond_len(p_base.read_text(encoding="utf-8")) + 1.5)

            # 2. explicit_methyl=True on 6-deoxy L-rhamnose in render_recipe
            p_rha = Path(tmp) / "rha.cdxml"
            res_rha = render_recipe(
                {
                    "output": str(p_rha),
                    "items": [{"smiles": SMI_L_RHA, "explicit_methyl": True}],
                    "scene": {"kind": "single"},
                    "emit_cdx": False,
                    "emit_png": False,
                    "emit_svg": False,
                }
            )
            self.assertTrue(res_rha["ok"], res_rha.get("gate2"))
            self.assertIn(">Me<", p_rha.read_text(encoding="utf-8"))

    def test_ms_heteroatom_only_and_abbreviate_exclude(self) -> None:
        """Carbon-attached methyl sulfones (BT-SO2Me) never falsely fold to Ms, while OMs still folds; abbreviate_exclude works."""
        with tempfile.TemporaryDirectory() as tmp:
            p_bt = Path(tmp) / "bt_so2me.cdxml"
            res_bt = render_recipe(
                {
                    "output": str(p_bt),
                    "items": [{"smiles": SMI_BT_SO2ME, "terminal_carbons": "hetero_me"}],
                    "scene": {"kind": "single"},
                    "emit_cdx": False,
                    "emit_png": False,
                    "emit_svg": False,
                }
            )
            self.assertTrue(res_bt["ok"], res_bt.get("gate2"))
            bt_xml = p_bt.read_text(encoding="utf-8")
            self.assertNotIn(">Ms<", bt_xml)
            self.assertIn(">Me<", bt_xml)

            # OMs on carbon (O-attached Ms) still folds cleanly unless excluded
            p_oms = Path(tmp) / "oms.cdxml"
            res_oms = render_recipe(
                {
                    "output": str(p_oms),
                    "items": [{"smiles": "CS(=O)(=O)OCCc1ccccc1"}],
                    "scene": {"kind": "single"},
                    "emit_cdx": False,
                    "emit_png": False,
                    "emit_svg": False,
                }
            )
            self.assertTrue(res_oms["ok"], res_oms.get("gate2"))
            oms_xml = p_oms.read_text(encoding="utf-8")
            self.assertTrue("OMs" in oms_xml or "MsO" in oms_xml, oms_xml)

            # abbreviate_exclude=["SO2Ph"] expands phenyl sulfone reliably
            p_ex = Path(tmp) / "so2ph_ex.cdxml"
            res_ex = render_recipe(
                {
                    "output": str(p_ex),
                    "items": [{"smiles": "O=S(=O)(c1ccccc1)Cc1ccccc1", "abbreviate_exclude": ["SO2Ph"]}],
                    "scene": {"kind": "single"},
                    "emit_cdx": False,
                    "emit_png": False,
                    "emit_svg": False,
                }
            )
            self.assertTrue(res_ex["ok"], res_ex.get("gate2"))
            self.assertNotIn("SO2Ph", p_ex.read_text(encoding="utf-8"))

    def test_wavy_anomeric_set_bond_and_generic_protect_r(self) -> None:
        """wavy_anomeric=True, Mol.set_bond('C1', 'wavy'), ops set_bond, and hepta-OR protect='R' all pass Gate 2 cleanly."""
        with tempfile.TemporaryDirectory() as tmp:
            # 1. render_recipe wavy_anomeric=True + protect="R" on unprotected lactose exo-glycal
            p_rec = Path(tmp) / "rec_or_wavy.cdxml"
            res = render_recipe(
                {
                    "output": str(p_rec),
                    "items": [
                        {"smiles": SMI_LAC_OH_EXO, "protect": "R", "terminal_carbons": "alkene_ch2"},
                        {"smiles": SMI_GLC_AC_OH, "wavy_anomeric": True},
                    ],
                    "scene": {"kind": "row"},
                    "emit_cdx": False,
                    "emit_png": False,
                    "emit_svg": False,
                }
            )
            self.assertTrue(res["ok"], res.get("gate2"))
            self.assertEqual(res["gate2"]["warnings"], [])
            rec_xml = p_rec.read_text(encoding="utf-8")
            self.assertIn('Display="Wavy"', rec_xml)
            self.assertIn(">OR<", rec_xml)
            self.assertIn(">RO<", rec_xml)

            # 2. Workbench Mol.stamp(..., wavy_anomeric=True) + ops set_bond + protect="R"
            p_wb = Path(tmp) / "wb_ops.cdxml"
            res_wb = run_workbench_ops(
                {
                    "ops": [
                        {"op": "stamp", "as": "lac_or", "smiles": SMI_LAC_OH_EXO, "protect": "R"},
                        {"op": "stamp", "as": "glc_w", "smiles": SMI_GLC_AC_OH},
                        {"op": "set_bond", "mol": "glc_w", "site": "C1", "style": "wavy"},
                        {"op": "place", "mol": "lac_or", "at": [180, 120]},
                        {"op": "place", "mol": "glc_w", "at": [480, 120]},
                    ]
                },
                out_cdxml=p_wb,
                emit_cdx=False,
                emit_png=False,
                emit_svg=False,
            )
            self.assertTrue(res_wb["ok"], res_wb.get("gate2"))
            wb_xml = p_wb.read_text(encoding="utf-8")
            self.assertIn('Display="Wavy"', wb_xml)
            self.assertIn(">OR<", wb_xml)


if __name__ == "__main__":
    unittest.main()
