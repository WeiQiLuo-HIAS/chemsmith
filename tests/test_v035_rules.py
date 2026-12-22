"""Focused regression tests for ChemSmith v0.3.5 geometry, alignment, and catalytic-cycle rules."""

from __future__ import annotations

import math
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Dict, Tuple

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.core import DisplayIntent, compile_sugar_spec, ir_from_smiles
from chemsmith.layout import assemble_molecule, assemble_scene
from chemsmith.layout.scene_layout import _mol_ring_center_y
from chemsmith.layout.scene_primitives import (
    _caption_effective_bbox,
    _sample_arrow_segments,
    _seg_to_rect_signed_dist,
)
from chemsmith.packs import load_packs
from chemsmith.pipeline import draw_from_ir, verify_file
from chemsmith.core.rich_text import parse_rich_text
from chemsmith.scaffolds import PyranoseChairPlugin, RING_TEMPLATES
from chemsmith.scaffolds.pyranose_chair import chair_exo_lobes


def _assert_clean_gates(tc: unittest.TestCase, res: dict, label: str) -> None:
    tc.assertTrue(res.get("ok"), f"{label}: draw_from_ir failed: {res}")
    g1_list = res.get("gate1", [])
    if isinstance(g1_list, list):
        tc.assertTrue(all(g.get("ok") for g in g1_list), f"{label}: gate1 failed: {g1_list}")
    else:
        tc.assertTrue(g1_list.get("ok", True), f"{label}: gate1 failed: {g1_list}")
    g2 = res.get("gate2", {})
    tc.assertTrue(g2.get("ok", True), f"{label}: gate2 failed: {g2}")
    tc.assertEqual(g2.get("errors", []), [], f"{label}: gate2 errors: {g2.get('errors')}")


def _node_xy(asm, aid: str) -> Tuple[float, float]:
    return float(asm.nodes[aid]["x"]), float(asm.nodes[aid]["y"])


class TestV035Rules(unittest.TestCase):
    # ------------------------------------------------------------------
    # 1. Rule 1: Strictly vertical C1 axial shaft (C-Naphthyl / TCAI / ABz)
    # ------------------------------------------------------------------
    def test_01_rule1_c1_axial_strictly_vertical(self) -> None:
        style = load_packs(include_user_packs=False).styles["thesis_clean"]
        pyr = PyranoseChairPlugin()
        cases: Dict[str, str] = {
            "c_naphthyl_alpha": "C[C@]1(c2c(O)ccc3ccccc23)O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
            "tcai_alpha": "ClC(Cl)(Cl)C(=N)O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
            "abz_alpha": "O=C(O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1)c1ccccc1C#Cc1ccccc1",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in cases.items():
                ir = ir_from_smiles(smi)
                pm = pyr.match(ir)[0]
                lk = pyr.layout_2d(ir, pm, float(style["bond_length"]), {})
                c1_id = pm.atom_map["C1"]
                c1_ax = [s for s in lk.exocyclic_sites if s.core_atom_id == c1_id and not s.is_up]
                self.assertEqual(len(c1_ax), 1, f"{name}: expected 1 axial C1 site")
                self.assertLess(abs(c1_ax[0].dir_vec[0]), 1e-4, f"{name}: C1 axial prior dx must be 0")
                self.assertGreater(c1_ax[0].dir_vec[1], 0.99, f"{name}: C1 axial prior must point strictly down")

                asm = assemble_molecule(ir, DisplayIntent.from_dict({"style_pack": "thesis_clean"}), style)
                ax_nb = c1_ax[0].sub_atom_id
                x0, y0 = _node_xy(asm, c1_id)
                x1, y1 = _node_xy(asm, ax_nb)
                bl = math.hypot(x1 - x0, y1 - y0)
                self.assertGreater(bl, 10.0, f"{name}: degenerate C1 axial bond")
                self.assertLess(abs(x1 - x0) / bl, 1e-3, f"{name}: post-relax C1 axial bond must stay vertical")
                self.assertGreater((y1 - y0) / bl, 0.999, f"{name}: post-relax C1 axial bond must point down")

                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir, p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name)
                vr = verify_file(p, expected_smiles=smi)
                self.assertTrue(vr["ok"], f"{name}: verify_file failed: {vr}")

    # ------------------------------------------------------------------
    # 2. Rule 2: C2 equatorial down-left (~118 deg) lock across pyranoses
    # ------------------------------------------------------------------
    def test_02_rule2_c2_down_left_lock_across_pyranoses(self) -> None:
        style = load_packs(include_user_packs=False).styles["thesis_clean"]
        pyr = PyranoseChairPlugin()
        cases: Dict[str, str] = {
            "exo_glycal": "C=C1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
            "z_cf3_exo_glycal": "FC(F)(F)/C=C1\\O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
            "tertiary_radical": "FC(F)(F)C[C]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
            "oxo_4h3": "[O+]1=C[C@H](OCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1COCc1ccccc1",
            "quat_hemiketal": "C[C@]1(O)O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
        }
        for name, smi in cases.items():
            ir = ir_from_smiles(smi)
            pm = pyr.match(ir)[0]
            c2_id = pm.atom_map["C2"]
            ring_set = set(pm.atom_map.values())
            asm = assemble_molecule(ir, DisplayIntent.from_dict({"style_pack": "thesis_clean"}), style)
            o2_id = next(nb for nb in ir.neighbor_ids(c2_id) if nb not in ring_set and nb in asm.nodes)
            x0, y0 = _node_xy(asm, c2_id)
            x1, y1 = _node_xy(asm, o2_id)
            ang = math.degrees(math.atan2(y1 - y0, x1 - x0))
            self.assertTrue(
                100.0 <= ang <= 136.0,
                f"{name}: C2-eq bond angle expected down-left (~118 deg, 100..136), got {ang:.1f}",
            )
            self.assertLess(x1, x0, f"{name}: C2-eq substituent must sit strictly left of C2")

    # ------------------------------------------------------------------
    # 3. Fixed 6-ring 4H3 / 3H4 & 5-ring E3 / 3E / [3.3.0] oxocarbenium templates
    # ------------------------------------------------------------------
    def test_03_true_4h3_3h4_oxocarbenium_half_chair_geometry(self) -> None:
        t4h3 = RING_TEMPLATES["oxo_half_chair_4H3"]
        t3h4 = RING_TEMPLATES["oxo_half_chair_3H4"]
        # Authentic 60-deg-sidewall 1.000-BL pyranosyl oxocarbenium half-chair templates (W = 2.429 BL)
        for tpl in (t4h3, t3h4):
            roles = tpl.role_order
            xs_t = [tpl.coords[r][0] for r in roles]
            self.assertAlmostEqual(max(xs_t) - min(xs_t), 2.429, places=3)
            for k in range(6):
                p0, p1 = tpl.coords[roles[k]], tpl.coords[roles[(k + 1) % 6]]
                self.assertAlmostEqual(math.hypot(p1[0] - p0[0], p1[1] - p0[1]), 1.0, places=3)
        self.assertGreater(t3h4.coords["C4"][1], t3h4.coords["C3"][1], "3H4 must place C4 down-flap below C3")

        lobes_4h3 = chair_exo_lobes("4H3", "default")
        self.assertAlmostEqual(lobes_4h3["C3"]["up"][0][0], 180.0, places=1)
        self.assertAlmostEqual(lobes_4h3["C4"]["down"][0][0], 165.0, places=1)
        self.assertTrue(112.0 <= lobes_4h3["C2"]["down"][0][0] <= 118.0, f"C2 eq-DOWN expected 112..118 deg, got {lobes_4h3['C2']['down'][0][0]}")
        self.assertAlmostEqual(lobes_4h3["C5"]["up"][0][0], -118.0, places=1)
        self.assertAlmostEqual(lobes_4h3["C2"]["up"][0][0], -90.0, places=1)

        # Verify 6-ring 4H3 + 3H4 restore flush C2->C1 WedgeEnd, while 5-ring E3 + 3E + [3.3.0] keep plain C2->C1, and all pass G1+G2+vf
        oxo_cases = [
            ("oxo_4h3_glc", "[O+]1=C[C@H](OCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1COCc1ccccc1", {}, True),
            ("oxo_3h4_rha", "C[C@@H]1[O+]=C[C@H](OCc2ccccc2)[C@@H](OCc2ccccc2)[C@H]1OCc1ccccc1", {}, True),
            ("oxo_fur_E3_ribf", "C1=[O+][C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@@H]1OCc1ccccc1", {}, False),
            ("oxo_fur_3E_ribf", "C1=[O+][C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@@H]1OCc1ccccc1", {"orientations": {"fur_1": {"conformer": "3E"}}}, False),
            ("oxo_fur_330_manf", "CC1(C)O[C@@H]2[C@H](O1)C(CC(F)(F)F)=[O+][C@@H]2[C@H]1COC(C)(C)O1", {}, False),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            for tag, smi, extra, expect_wedge_end in oxo_cases:
                p = Path(tmp) / f"{tag}.cdxml"
                res = draw_from_ir(ir_from_smiles(smi), p, intent={"style_pack": "thesis_clean", **extra}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, tag)
                cdxml_txt = p.read_text(encoding="utf-8")
                self.assertIn('Display="Bold"', cdxml_txt, f"{tag} missing Bold front edge")
                self.assertIn('Display="WedgeBegin"', cdxml_txt, f"{tag} missing WedgeBegin edge")
                if expect_wedge_end:
                    self.assertIn('Display="WedgeEnd"', cdxml_txt, f"{tag} must restore flush C2->C1 WedgeEnd")
                else:
                    self.assertNotIn('Display="WedgeEnd"', cdxml_txt, f"{tag} must NOT emit WedgeEnd on C2-C1")
                self.assertTrue(verify_file(p, expected_smiles=smi)["ok"], f"{tag} verify_file failed")

    # ------------------------------------------------------------------
    # 4. Rule 3: 2-O-Diazoacetate with explicit anomeric_h=True
    # ------------------------------------------------------------------
    def test_04_rule3_2_o_diazoacetate_with_anomeric_h(self) -> None:
        smi = "CO[C@@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OC(=O)C=[N+]=[N-]"
        ir = ir_from_smiles(smi)
        intent_dict = {
            "style_pack": "thesis_clean",
            "orientations": {"pyr_1": {"anomeric_h": True}},
        }
        style = load_packs(include_user_packs=False).styles["thesis_clean"]
        asm = assemble_molecule(ir, DisplayIntent.from_dict(intent_dict), style)
        h_ids = [nid for nid in asm.nodes if nid.startswith("__h_anom_")]
        self.assertEqual(len(h_ids), 1, f"Expected explicit anomeric H node, got {h_ids}")
        pyr = PyranoseChairPlugin()
        pm = pyr.match(ir)[0]
        c1_x, c1_y = _node_xy(asm, pm.atom_map["C1"])
        hx, hy = _node_xy(asm, h_ids[0])
        self.assertLess(abs(hx - c1_x), 1.0, "Axial C1-H on beta-anomer must hang vertically below C1")
        self.assertGreater(hy, c1_y + 10.0, "Axial C1-H on beta-anomer must point strictly down")

        c2_id = pm.atom_map["C2"]
        ring_set = set(pm.atom_map.values())
        o2_id = next(nb for nb in ir.neighbor_ids(c2_id) if nb not in ring_set and nb in asm.nodes)
        self.assertLess(_node_xy(asm, o2_id)[0], _node_xy(asm, c2_id)[0], "2-O-Diazoacetate C2-O2 must lock down-left clear of C1-H")

        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "diazo_anomeric_h.cdxml"
            res = draw_from_ir(ir, p, intent=intent_dict, emit_svg=True, emit_png=False)
            _assert_clean_gates(self, res, "diazo_anomeric_h")
            self.assertTrue(verify_file(p, expected_smiles=smi)["ok"])
            svg_txt = Path(res["svg"]).read_text(encoding="utf-8")
            self.assertTrue(">N</tspan>" in svg_txt or ">N</text>" in svg_txt)
            self.assertTrue(">2</tspan>" in svg_txt or ">2</text>" in svg_txt)
            self.assertIn(">H</tspan>", svg_txt)
            cdxml_txt = p.read_text(encoding="utf-8")
            self.assertIn(">N</s>", cdxml_txt)
            self.assertIn('face="32" color="3">2</s>', cdxml_txt)

    # ------------------------------------------------------------------
    # 5. Rule 4: Reaction row sugar centerline & shared title baseline
    # ------------------------------------------------------------------
    def test_05_rule4_reaction_row_sugar_centerline_and_shared_title_baseline(self) -> None:
        m_tall = ir_from_smiles(
            "O=C(O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1)c1ccccc1C#Cc1ccccc1",
            prefix="a",
        )
        m_compact = compile_sugar_spec(
            {"sugar": "beta-D-Glcp", "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"}},
        )
        sc = assemble_scene(
            [m_tall, m_compact],
            DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "scene": {
                    "kind": "reaction",
                    "arrows": [{"reagent": "Au(I) (5 mol%)", "condition": "DCM, rt"}],
                    "titles": ["Donor 1", "Product 2"],
                    "subtitles": ["1.2 equiv", "91%"],
                },
            }),
        )
        self.assertEqual(len(sc.molecules), 2)
        cy0 = _mol_ring_center_y(sc.molecules[0])
        cy1 = _mol_ring_center_y(sc.molecules[1])
        self.assertAlmostEqual(cy0, cy1, delta=0.5, msg=f"Sugar ring centerlines drifted: {cy0:.2f} vs {cy1:.2f}")
        arr = sc.arrows[0]
        arr_y = 0.5 * (float(arr["tail"][1]) + float(arr["head"][1]))
        self.assertAlmostEqual(cy0, arr_y, delta=1.0, msg=f"Reaction arrow y={arr_y:.2f} misaligned with sugar centerline y={cy0:.2f}")

        t_caps = [c for c in sc.captions if c["text"] in ("Donor 1", "Product 2")]
        s_caps = [c for c in sc.captions if c["text"] in ("1.2 equiv", "91%")]
        self.assertEqual(len(t_caps), 2)
        self.assertEqual(len(s_caps), 2)
        self.assertAlmostEqual(t_caps[0]["y"], t_caps[1]["y"], delta=1e-4, msg="Reaction row titles must share one baseline")
        self.assertAlmostEqual(s_caps[0]["y"], s_caps[1]["y"], delta=1e-4, msg="Reaction row subtitles must share one baseline")

    # ------------------------------------------------------------------
    # 6. Rule 5 + Upgrades A & B: Compact catalytic cycle branch arrows & caption clearance
    # ------------------------------------------------------------------
    def test_06_rule5_compact_catalytic_cycle_branch_arrows_and_clearance(self) -> None:
        mols = [
            ir_from_smiles("COc1ccccc1", prefix="m0"),
            ir_from_smiles("CC(=O)c1ccccc1", prefix="m1"),
            ir_from_smiles("Cc1ccccc1Br", prefix="m2"),
            ir_from_smiles("c1ccccc1", prefix="m3"),
        ]
        intent_dict = {
            "style_pack": "thesis_clean",
            "scene": {
                "kind": "catalytic_cycle",
                "cycle_style": "clean_arc",
                "direction": "cw",
                "center_label": "Pd(0) / Pd(II)",
                "cycle_nodes": [0, 1, 2, 3],
                "titles": ["Int A", "Int B", "Int C", "Int D"],
                "steps": [
                    {"label": "Oxidative add."},
                    {"label": "Transmetalation"},
                    {"label": "Ligand exchange"},
                    {"label": "Reductive elim."},
                ],
                "tangential_io": [
                    {"step": 0, "kind": "in", "label": "R-Br"},
                    {"step": 1, "kind": "out", "label": "R-R'"},
                    {"step": 2, "kind": "in", "label": "Sub-H"},
                    {"step": 2, "kind": "out", "label": "HX"},
                ],
            },
        }
        sc = assemble_scene(mols, DisplayIntent.from_dict(intent_dict))
        # 4 main cycle arcs + 1 headless `in` (step 0) + 1 forward `out` (step 1) + 1 single kissing-arc (paired step 2)
        self.assertEqual(len(sc.arrows), 7, f"Expected 7 arrows (4 cycle + 3 literature branch arcs), got {len(sc.arrows)}")
        branch_arrows = sc.arrows[4:]
        headless = [a for a in branch_arrows if not a.get("head_type")]
        headed = [a for a in branch_arrows if a.get("head_type") == "Full"]
        self.assertEqual(len(headless), 1, f"Expected exactly 1 headless `in` merge arc, got {len(headless)}")
        self.assertEqual(len(headed), 2, f"Expected 2 headed branch arcs (1 `out` + 1 paired kissing-arc), got {len(headed)}")

        arrow_polys = [_sample_arrow_segments(arr, n_pts=36) for arr in sc.arrows]
        checked_labels = {"R-Br", "R-R'", "Sub-H", "HX", "Oxidative add.", "Transmetalation", "Ligand exchange", "Reductive elim."}
        found_checked = set()
        for cap in sc.captions:
            txt = str(cap.get("text", ""))
            if txt not in checked_labels:
                continue
            found_checked.add(txt)
            sz = float(cap.get("size", sc.style.get("label_size", 10.0)))
            fc = int(cap.get("face", 0))
            sp = parse_rich_text(txt, default_size=sz, default_face=fc, style=sc.style)
            rb = _caption_effective_bbox(sp, float(cap["x"]), float(cap["y"]), str(cap.get("justification", "Center")), sz)
            min_d = min(
                _seg_to_rect_signed_dist(p1, p2, rb)
                for segs, _ in arrow_polys
                for p1, p2 in segs
            )
            self.assertGreaterEqual(min_d, 8.8, f"Cycle caption {txt!r} clearance {min_d:.2f} pt < 8.8 pt")
        self.assertEqual(found_checked, checked_labels)

        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "cycle_v035.cdxml"
            res = draw_from_ir(mols, p, intent=intent_dict, emit_svg=True, emit_png=False)
            self.assertTrue(res["ok"], f"Catalytic cycle draw failed: {res}")
            self.assertIn("<path ", Path(res["svg"]).read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
