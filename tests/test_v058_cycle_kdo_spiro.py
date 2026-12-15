"""Regression tests for ChemSmith v0.5.8:
1. Analytic catalytic-cycle circular arcs (`Canvas.arc_arrow`) + 0.00 pt coincident branching (`Canvas.branch_at`),
   `.point(t)`/`.tangent(t)`/`.normal(t)` sampling, JSON ops, and lossless `.csmith.json` round-trip.
2. 5C2 D-Kdo with axial C3-SMe/STol automatically rotates C7+ glycerol subtree away from C3-axial while
   preserving exact Gate 1 chirality and Gate 2 zero-error/zero-warning clearance.
3. Native [4.5]-spiroketals lock axial C1-O strictly at 90.000 deg (dx = 0.0) without pentagon tilt leak.
4. One-line `generic_lactone`, `generic_spiroketal`, `generic_singlet_carbene`, `generic_radical_orbital`,
   leading `=` double-bond shorthand (`c1="=O"`), and bold text width compensation for highlighted table rows.
"""

from __future__ import annotations

import math
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from chemsmith.core.ir import DisplayIntent, ir_from_smiles
from chemsmith.layout import assemble_scene
from chemsmith.pipeline import draw_from_ir
from chemsmith.workbench import Canvas, Mol, run_workbench_ops
from chemsmith.workbench.rich import measure_rich_spans, parse_workbench_text


class TestV058CycleKdoSpiroAndPolish(unittest.TestCase):
    def test_01_arc_arrow_and_branch_at_coincident_junction_and_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory(prefix="cs_v058_arc_") as tmpd:
            tdp = Path(tmpd)
            cv = Canvas(preset="paper", use_local_prefs=False)
            m_top = cv.place(Mol.stamp("generic_4h3_oxo"), align_cx=260.0, align_y=70.0, name="oxo")
            m_right = cv.place(Mol.stamp("generic_pyranose_4c1", c1="OR", c1_dir="wavy"), align_cx=420.0, align_y=210.0, name="prod")
            arc_r = cv.arc_arrow(
                m_top,
                m_right,
                bulge=0.24,
                cw=True,
                label="ROH",
                label_t=0.35,
                name="arc_right",
            )
            br_exit = cv.branch_at(arc_r, 0.45, to=(315.0, 225.0), sagitta=14.0, name="br_h")
            br_enter = cv.branch_at(arc_r, 0.25, from_pt=(410.0, 75.0), sagitta=10.0, name="br_in")

            # Verify 0.0000 pt coincidence between parent arc point(t) and branch tail/head
            px_ex, py_ex = arc_r.point(0.45)
            bx_ex, by_ex = br_exit.point(0.0)
            self.assertLess(math.hypot(px_ex - bx_ex, py_ex - by_ex), 1e-6)

            px_in, py_in = arc_r.point(0.25)
            bx_in, by_in = br_enter.point(1.0)
            self.assertLess(math.hypot(px_in - bx_in, py_in - by_in), 1e-6)

            # Entering branch defaults to headless smooth merge ("None"), exiting branch defaults to "Full"
            self.assertEqual(br_enter._item.head_type, "None")
            self.assertEqual(br_exit._item.head_type, "Full")

            # Verify anchor sampling at=(arc, t) and lossless .csmith.json round-trip
            cv.text("H^+", at=(arc_r, 0.45, -18.0, 12.0), size=12.0)
            out_cdxml = tdp / "cycle.cdxml"
            res = cv.save(out_cdxml, emit_cdx=False, emit_png=False, emit_doc=True)
            self.assertEqual(res["gate2"]["error_count"], 0, f"Cycle Gate 2 failed: {res['gate2']}")

            cv2 = Canvas.from_doc(res["doc"])
            out_cdxml2 = tdp / "cycle_rt.cdxml"
            cv2.save(out_cdxml2, emit_cdx=False, emit_png=False)
            self.assertEqual(out_cdxml.read_text(encoding="utf-8"), out_cdxml2.read_text(encoding="utf-8"))

            # Verify JSON ops path (`arc_arrow` + `branch_at` + `[arc, t]` anchor)
            ops_spec = {
                "canvas": {"preset": "paper", "use_local_prefs": False},
                "ops": [
                    {"op": "stamp", "as": "oxo", "template": "generic_4h3_oxo"},
                    {"op": "stamp", "as": "prod", "template": "generic_pyranose_4c1", "c1": "OR", "c1_dir": "wavy"},
                    {"op": "place", "mol": "oxo", "align_cx": 260, "align_y": 70, "as": "h_oxo"},
                    {"op": "place", "mol": "prod", "align_cx": 420, "align_y": 210, "as": "h_prod"},
                    {"op": "arc_arrow", "from": "h_oxo", "to": "h_prod", "bulge": 0.24, "cw": True, "label": "ROH", "as": "a_main"},
                    {"op": "branch_at", "arc": "a_main", "t": 0.42, "to": [315, 225], "sagitta": 14.0, "as": "b_out"},
                    {"op": "text", "content": "H^+", "at": ["a_main", 0.42, -16, 12], "size": 12.0},
                ],
            }
            res_ops = run_workbench_ops(ops_spec, tdp / "cycle_ops.cdxml", emit_cdx=False, emit_png=False)
            self.assertTrue(res_ops["ok"])
            self.assertEqual(res_ops["gate2"]["error_count"], 0)

    def test_02_kdo_5c2_axial_c3_sme_avoids_c7_oac_collision_preserving_chirality(self) -> None:
        smi_kdo = "COC(=O)[C@@]1(OC(C)=O)[C@@H](SC)[C@@H](OC(C)=O)[C@@H](OC(C)=O)[C@H](O1)[C@H](OC(C)=O)COC(C)=O"
        with tempfile.TemporaryDirectory(prefix="cs_v058_kdo_") as tmpd:
            out_cdxml = Path(tmpd) / "kdo_3R_sMe.cdxml"
            res = draw_from_ir(
                ir_from_smiles(smi_kdo),
                out_cdxml=out_cdxml,
                intent=DisplayIntent.from_dict({"style_pack": "thesis_minimal", "scene": {"kind": "single"}}),
                emit_png=False,
                emit_svg=False,
            )
            self.assertTrue(res["ok"], f"Kdo draw_from_ir failed: {res}")
            self.assertTrue(all(g.get("ok") for g in res["gate1"]), f"Kdo Gate 1 failed: {res['gate1']}")
            self.assertEqual(res["gate2"]["errors"], [], f"Kdo Gate 2 errors: {res['gate2']}")
            self.assertEqual(res["gate2"]["warnings"], [], f"Kdo Gate 2 warnings: {res['gate2']}")

    def test_03_spiroketal_45_locks_axial_c1_o_strictly_vertical(self) -> None:
        for smi in (
            "O[C@H]1[C@@H](O)[C@H](O)[C@@H](CO)O[C@@]12CCCO2",
            "O[C@H]1[C@@H](O)[C@H](O)[C@@H](CO)O[C@]12CCCO2",
        ):
            sc = assemble_scene([ir_from_smiles(smi)], intent=DisplayIntent.from_dict({"scene": {"kind": "single"}}))
            m = sc.molecules[0]
            sm = m.scaffold_matches[0]
            c1 = sm.atom_map["C1"]
            p_c1 = (m.nodes[c1]["x"], m.nodes[c1]["y"])
            exo_angs = []
            for bd in m.bonds:
                if bd["b"] == c1 or bd["e"] == c1:
                    nb = bd["e"] if bd["b"] == c1 else bd["b"]
                    if nb in sm.core_atom_ids:
                        continue
                    pn = (m.nodes[nb]["x"], m.nodes[nb]["y"])
                    exo_angs.append(math.degrees(math.atan2(pn[1] - p_c1[1], pn[0] - p_c1[0])))
            self.assertTrue(
                any(abs(a - 90.0) < 0.05 for a in exo_angs),
                f"Expected strictly vertical 90.0 deg axial C1 bond on [4.5]-spiroketal, got {exo_angs}",
            )

    def test_04_lactone_spiro_carbene_radical_templates_and_double_bond_shorthand(self) -> None:
        m_lac = Mol.stamp("generic_lactone")
        self.assertTrue(any(str(bd.get("order")) in ("2", "2.0") for bd in m_lac._bonds))

        # Leading '=' on c1='=O' produces a true C=O double bond instead of single-bond text '=O'
        m_eq = Mol.stamp("generic_pyranose_4c1", c1="=O")
        self.assertTrue(any(str(bd.get("order")) in ("2", "2.0") for bd in m_eq._bonds))
        for nd in m_eq._nodes.values():
            lbl = "".join(sp.text for sp in (nd.get("label_spans") or ()))
            self.assertNotEqual(lbl, "=O")

        # Textbook singlet carbene & radical orbital templates carry native Orbital + Symbol decorations
        m_sc = Mol.stamp("generic_singlet_carbene")
        sc_orbs = [d for d in m_sc._decorations if d.get("kind") == "orbital"]
        sc_syms = [d for d in m_sc._decorations if d.get("kind") == "symbol"]
        self.assertEqual(len(sc_orbs), 3)
        self.assertEqual([s.get("symbol_type") for s in sc_syms], ["LonePair"])

        m_ro = Mol.stamp("generic_radical_orbital")
        ro_orbs = [d for d in m_ro._decorations if d.get("kind") == "orbital"]
        ro_syms = [d for d in m_ro._decorations if d.get("kind") == "symbol"]
        self.assertEqual(len(ro_orbs), 2)
        self.assertEqual([s.get("symbol_type") for s in ro_syms], ["Electron"])

        m_sp = Mol.stamp("generic_spiroketal")
        with tempfile.TemporaryDirectory(prefix="cs_v058_tpls_") as tmpd:
            cv = Canvas(preset="paper", use_local_prefs=False)
            for idx, m in enumerate((m_lac, m_eq, m_sp, m_sc, m_ro)):
                cv.place(m, align_cx=140.0 + idx * 180.0, align_y=120.0)
            res = cv.save(Path(tmpd) / "v058_tpls.cdxml", emit_cdx=False, emit_png=False)
            self.assertEqual(res["gate2"]["error_count"], 0, f"v0.5.8 templates Gate 2 failed: {res['gate2']}")

    def test_05_bold_text_width_compensation_exceeds_regular_by_at_least_10_percent(self) -> None:
        sp_reg = parse_workbench_text("Ph3PAuNTf2 (5 mol%), CH2Cl2, rt", default_bold=False, default_size=14.0)
        sp_bld = parse_workbench_text("Ph3PAuNTf2 (5 mol%), CH2Cl2, rt", default_bold=True, default_size=14.0)
        w_reg, _ = measure_rich_spans(sp_reg, default_size=14.0)
        w_bld, _ = measure_rich_spans(sp_bld, default_size=14.0)
        self.assertGreaterEqual(w_bld / w_reg, 1.10)


if __name__ == "__main__":
    unittest.main()
