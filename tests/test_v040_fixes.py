"""Fast targeted regression tests for ChemSmith v0.4.0 geometry, layout, styling, and Gate 2 rules."""

from __future__ import annotations

import math
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.canvas.vector_doc import _compute_double_side_hint, scene_to_vector_doc
from chemsmith.core import DisplayIntent, compile_sugar_spec, ir_from_smiles
from chemsmith.core.ir import normalize_and_validate_scene
from chemsmith.gates import run_geometry_gate
from chemsmith.layout import assemble_molecule, assemble_scene
from chemsmith.layout.scene_layout import _mol_ring_center_y, _mol_sugar_ring_center_xy
from chemsmith.layout.scene_primitives import _mol_visual_bbox, _pt_to_rect_signed_dist
from chemsmith.mcp_server import dispatch_tool
from chemsmith.packs import load_packs
from chemsmith.pipeline import draw_from_ir, verify_file
from chemsmith.recipe import render_recipe
from chemsmith.scaffolds import RING_TEMPLATES
from chemsmith.scaffolds.pyranose_chair import chair_exo_lobes


def _assert_clean_gates(tc: unittest.TestCase, res: dict, label: str) -> None:
    tc.assertTrue(res.get("ok"), f"{label}: draw failed: {res}")
    g1_list = res.get("gate1", [])
    if isinstance(g1_list, list):
        tc.assertTrue(all(g.get("ok") for g in g1_list), f"{label}: gate1 failed: {g1_list}")
    else:
        tc.assertTrue(g1_list.get("ok", True), f"{label}: gate1 failed: {g1_list}")
    g2 = res.get("gate2", {})
    tc.assertTrue(g2.get("ok", True), f"{label}: gate2 failed: {g2}")
    tc.assertEqual(g2.get("errors", []), [], f"{label}: gate2 errors: {g2.get('errors')}")


class TestV040Fixes(unittest.TestCase):
    # ------------------------------------------------------------------
    # 1. Desktop ChemDraw DoublePosition sign, ring inner-bond lock & Gate 2 guard
    # ------------------------------------------------------------------
    def test_01_double_position_sign_ring_inside_lock_and_gate2(self) -> None:
        # Desktop ChemDraw y-down sign convention: Left -> +1.0, Right -> -1.0, Center -> 0.0
        p1, p2 = (0.0, 0.0), (10.0, 0.0)
        self.assertEqual(_compute_double_side_hint(2.0, "Left", "a", "b", p1, p2, {}, lambda _: p1), 1.0)
        self.assertEqual(_compute_double_side_hint(2.0, "Right", "a", "b", p1, p2, {}, lambda _: p1), -1.0)
        self.assertEqual(_compute_double_side_hint(2.0, "Center", "a", "b", p1, p2, {}, lambda _: p1), 0.0)

        cases = {
            "mnba": "Cc1cccc([N+](=O)[O-])c1C(=O)OC(=O)c1c(C)cccc1[N+](=O)[O-]",
            "isocoumarin": "O=c1oc(-c2ccccc2)cc2ccccc12",
            "naphthalene_ester": "COC(=O)c1ccc2ccccc2c1",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for tag, smi in cases.items():
                p = Path(tmp) / f"{tag}.cdxml"
                res = draw_from_ir(ir_from_smiles(smi), p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, tag)
                self.assertTrue(verify_file(p, expected_smiles=smi)["ok"], f"{tag}: verify_file failed")

            # Flip one ring double bond's DoublePosition to verify Gate 2 detects ring_double_bond_outside
            iso_p = Path(tmp) / "isocoumarin.cdxml"
            tree = ET.parse(iso_p)
            root = tree.getroot()
            flipped = False
            for b_el in root.findall(".//fragment/b"):
                dp = b_el.attrib.get("DoublePosition")
                if b_el.attrib.get("Order") in ("2", "2.0") and dp in ("Left", "Right"):
                    b_el.attrib["DoublePosition"] = "Right" if dp == "Left" else "Left"
                    flipped = True
                    break
            self.assertTrue(flipped, "Expected at least one ring double bond with explicit DoublePosition")
            bad_p = Path(tmp) / "isocoumarin_outside.cdxml"
            tree.write(bad_p, encoding="utf-8", xml_declaration=True)
            g2_bad = run_geometry_gate(bad_p)
            self.assertFalse(g2_bad["ok"], "Flipped ring double bond must fail Gate 2")
            codes = {e["code"] for e in g2_bad["errors"]}
            self.assertIn("ring_double_bond_outside", codes)

    # ------------------------------------------------------------------
    # 2. MNBA & Bz2O true 120-deg carbonyl geometry & upright regular benzene
    # ------------------------------------------------------------------
    def test_02_mnba_and_bz2o_120deg_carbonyl_and_regular_benzene(self) -> None:
        style = load_packs(include_user_packs=False).styles["thesis_clean"]
        bl = float(style["bond_length"])
        anhydrides = {
            "mnba": "Cc1cccc([N+](=O)[O-])c1C(=O)OC(=O)c1c(C)cccc1[N+](=O)[O-]",
            "bz2o": "O=C(OC(=O)c1ccccc1)c1ccccc1",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for tag, smi in anhydrides.items():
                ir = ir_from_smiles(smi)
                asm = assemble_molecule(ir, DisplayIntent.from_dict({"style_pack": "thesis_clean"}), style)
                # Symmetric anhydride collapse produces curved Round bracket parentheses graphics
                self.assertTrue(
                    any(g.get("kind") == "bracket" and g.get("bracket_type") == "Round" for g in asm.graphics),
                    f"{tag}: expected collapsed symmetric anhydride parentheses",
                )
                # Locate carbonyl C bonded to double-bonded O (Z=8) and bridging O (Z=8)
                adj: Dict[str, List[Tuple[str, float]]] = {}
                for bd in asm.bonds:
                    u, v, o = bd["b"], bd["e"], float(bd.get("order", 1.0))
                    adj.setdefault(u, []).append((v, o))
                    adj.setdefault(v, []).append((u, o))
                carb_c = (asm.ball_stitch_info or {}).get("symmetric_anhydride", {}).get("carbonyl_c_id")
                self.assertIsNotNone(carb_c, f"{tag}: carbonyl C not found")
                self.assertEqual(asm.nodes[carb_c]["element"], 6)
                cx, cy = float(asm.nodes[carb_c]["x"]), float(asm.nodes[carb_c]["y"])
                dirs = []
                for nb, _ in adj[carb_c]:
                    nx, ny = float(asm.nodes[nb]["x"]), float(asm.nodes[nb]["y"])
                    dirs.append(math.degrees(math.atan2(ny - cy, nx - cx)))
                dirs.sort()
                self.assertEqual(len(dirs), 3)
                gaps = [(dirs[(i + 1) % 3] - dirs[i]) % 360.0 for i in range(3)]
                for g in gaps:
                    self.assertAlmostEqual(g, 120.0, delta=2.0, msg=f"{tag}: carbonyl angle {g:.1f} != 120 deg")

                # Benzene ring edges must be regular (~1.00 BL) with upright vertical sides
                ring_bonds = [
                    bd for bd in asm.bonds
                    if asm.nodes[bd["b"]]["element"] == 6 and asm.nodes[bd["e"]]["element"] == 6
                    and bd["b"] != carb_c and bd["e"] != carb_c
                ]
                ring_lens = []
                vert_edges = 0
                for bd in ring_bonds:
                    dx_r = float(asm.nodes[bd["e"]]["x"]) - float(asm.nodes[bd["b"]]["x"])
                    dy_r = float(asm.nodes[bd["e"]]["y"]) - float(asm.nodes[bd["b"]]["y"])
                    ring_lens.append(math.hypot(dx_r, dy_r) / bl)
                    if abs(dx_r) < 0.05 * bl and abs(dy_r) > 0.90 * bl:
                        vert_edges += 1
                self.assertGreaterEqual(len(ring_lens), 6)
                self.assertGreaterEqual(vert_edges, 2, f"{tag}: expected upright regular benzene (2 vertical edges)")
                for rl in ring_lens[:6]:
                    self.assertAlmostEqual(rl, 1.0, delta=0.04, msg=f"{tag}: irregular benzene bond {rl:.3f} BL")

                p = Path(tmp) / f"{tag}.cdxml"
                res = draw_from_ir(ir, p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, tag)
                self.assertTrue(verify_file(p, expected_smiles=smi)["ok"], f"{tag}: verify_file failed")

    # ------------------------------------------------------------------
    # 3. Authentic 60-deg-sidewall 4H3 / 3H4 / 4H5 half-chairs
    # ------------------------------------------------------------------
    def test_03_60deg_sidewall_half_chairs_4h3_3h4_4h5(self) -> None:
        for key in ("oxo_half_chair_4H3", "oxo_half_chair_3H4", "half_chair_4H5", "half_chair_5H4"):
            tpl = RING_TEMPLATES[key]
            xs = [tpl.coords[r][0] for r in tpl.role_order]
            self.assertAlmostEqual(max(xs) - min(xs), 2.429, places=3, msg=f"{key}: width != 2.429 BL")
            for k in range(6):
                p0 = tpl.coords[tpl.role_order[k]]
                p1 = tpl.coords[tpl.role_order[(k + 1) % 6]]
                self.assertAlmostEqual(math.hypot(p1[0] - p0[0], p1[1] - p0[1]), 1.0, places=3, msg=f"{key} edge {k}")

        # 60-deg sidewall slope on C4->C3 and O5->C1 for 4H3
        t4h3 = RING_TEMPLATES["oxo_half_chair_4H3"]
        dx_43 = t4h3.coords["C3"][0] - t4h3.coords["C4"][0]
        dy_43 = t4h3.coords["C3"][1] - t4h3.coords["C4"][1]
        self.assertAlmostEqual(abs(math.degrees(math.atan2(dy_43, dx_43))), 60.0, delta=0.2)

        lobes = chair_exo_lobes("4H3", "default")
        self.assertAlmostEqual(lobes["C5"]["up"][0][0], -118.0, places=1)
        self.assertTrue(112.0 <= lobes["C2"]["down"][0][0] <= 118.0)

        cases = [
            ("4h3", "[O+]1=C[C@H](OCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1COCc1ccccc1", True),
            ("3h4", "C[C@@H]1[O+]=C[C@H](OCc2ccccc2)[C@@H](OCc2ccccc2)[C@H]1OCc1ccccc1", True),
            ("4h5", "OC[C@H]1OC=C[C@H](O)[C@@H]1O", False),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            for tag, smi, expect_we in cases:
                p = Path(tmp) / f"hc_{tag}.cdxml"
                res = draw_from_ir(ir_from_smiles(smi), p, intent={"style_pack": "thesis_clean"}, emit_svg=True, emit_png=False)
                _assert_clean_gates(self, res, tag)
                txt = p.read_text(encoding="utf-8")
                if expect_we:
                    self.assertIn('Display="WedgeEnd"', txt, f"{tag} missing restored C2->C1 WedgeEnd")
                    self.assertIn('Display="Bold"', txt, f"{tag} missing Bold front edge")
                self.assertTrue(verify_file(p, expected_smiles=smi)["ok"], f"{tag}: verify_file failed")

    # ------------------------------------------------------------------
    # 4. Row/Grid shared baselines, sugar alignment, center_last_row, composite left align, disaccharide centroid
    # ------------------------------------------------------------------
    def test_04_alignment_row_grid_composite_and_disaccharide_reaction(self) -> None:
        s_small = ir_from_smiles("c1ccccc1", prefix="sm")
        s_glc1 = compile_sugar_spec({"sugar": "beta-D-Glcp", "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"}})
        s_glc2 = compile_sugar_spec({"sugar": "alpha-D-Glcp", "subs": {"C1": "OMe", "C2": "OAc", "C3": "OAc", "C4": "OAc", "C6": "OAc"}})
        s_glc3 = compile_sugar_spec({"sugar": "beta-D-Galp", "subs": {"C1": "OMe", "C2": "OH", "C3": "OH", "C4": "OH", "C6": "OH"}})
        s_glc4 = compile_sugar_spec({"sugar": "alpha-D-Manp", "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"}})
        s_glc5 = compile_sugar_spec({"sugar": "beta-D-Glcp", "subs": {"C1": "OAc", "C2": "OAc", "C3": "OAc", "C4": "OAc", "C6": "OAc"}})

        # (a) Row shared title & subtitle baselines despite very different heights
        sc_row = assemble_scene(
            [s_small, s_glc1],
            DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "scene": {
                    "kind": "row",
                    "children": [
                        {"mol_indices": [0], "scene": {"kind": "single", "titles": ["RowA"], "subtitles": ["SubA"]}},
                        {"mol_indices": [1], "scene": {"kind": "single", "titles": ["RowB"], "subtitles": ["SubB"]}},
                    ],
                },
            }),
        )
        t_row = [c for c in sc_row.captions if c["text"] in ("RowA", "RowB")]
        s_row = [c for c in sc_row.captions if c["text"] in ("SubA", "SubB")]
        self.assertEqual(len(t_row), 2)
        self.assertEqual(len(s_row), 2)
        self.assertAlmostEqual(t_row[0]["y"], t_row[1]["y"], delta=1e-3)
        self.assertAlmostEqual(s_row[0]["y"], s_row[1]["y"], delta=1e-3)

        # (b) Grid: 5 sugars in 3 cols -> row sugar ring y aligned, shared row title baseline, last row centered
        sc_grid = assemble_scene(
            [s_glc1, s_glc2, s_glc3, s_glc4, s_glc5],
            DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "scene": {
                    "kind": "grid",
                    "cols": 3,
                    "center_last_row": True,
                    "children": [
                        {"mol_indices": [i], "scene": {"kind": "single", "titles": [f"G{i}"], "subtitles": [f"{80+i}%"]}}
                        for i in range(5)
                    ],
                },
            }),
        )
        # Row 0 (mols 0, 1, 2) shares sugar ring y
        r0_ys = [_mol_ring_center_y(sc_grid.molecules[i]) for i in range(3)]
        self.assertAlmostEqual(r0_ys[0], r0_ys[1], delta=0.5)
        self.assertAlmostEqual(r0_ys[1], r0_ys[2], delta=0.5)
        # Row 0 titles share y
        gt_r0 = [c for c in sc_grid.captions if c["text"] in ("G0", "G1", "G2")]
        self.assertEqual(len(gt_r0), 3)
        self.assertAlmostEqual(gt_r0[0]["y"], gt_r0[1]["y"], delta=1e-3)
        self.assertAlmostEqual(gt_r0[1]["y"], gt_r0[2]["y"], delta=1e-3)
        # Partial last row (mols 3, 4) horizontally centered under row 0
        r0_x0 = min(sc_grid.molecules[i].bbox(pad=0.0)[0] for i in range(3))
        r0_x1 = max(sc_grid.molecules[i].bbox(pad=0.0)[2] for i in range(3))
        r1_x0 = min(sc_grid.molecules[i].bbox(pad=0.0)[0] for i in (3, 4))
        r1_x1 = max(sc_grid.molecules[i].bbox(pad=0.0)[2] for i in (3, 4))
        self.assertAlmostEqual(0.5 * (r0_x0 + r0_x1), 0.5 * (r1_x0 + r1_x1), delta=25.0)
        # Verify col sugar alignment when center_last_row=False
        sc_grid_left = assemble_scene(
            [s_glc1, s_glc2, s_glc3, s_glc4, s_glc5],
            DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "scene": {
                    "kind": "grid",
                    "cols": 3,
                    "center_last_row": False,
                    "children": [{"mol_indices": [i], "scene": {"kind": "single", "titles": [f"L{i}"]}} for i in range(5)],
                },
            }),
        )
        c0_x = _mol_sugar_ring_center_xy(sc_grid_left.molecules[0])[0]
        c3_x = _mol_sugar_ring_center_xy(sc_grid_left.molecules[3])[0]
        self.assertAlmostEqual(c0_x, c3_x, delta=0.5)

        # (c) Vertical composite with panel labels defaults to align="left"
        sc_comp = assemble_scene(
            [s_glc1, s_glc2, s_small],
            DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "scene": {
                    "kind": "composite",
                    "direction": "col",
                    "blocks": [
                        {
                            "panel_label": "(a)",
                            "mol_indices": [0, 1],
                            "scene": {"kind": "reaction", "arrows": [{"reagent": "Cat."}], "titles": ["(a) A", "B"]},
                        },
                        {
                            "panel_label": "(b)",
                            "mol_indices": [2],
                            "scene": {"kind": "single", "titles": ["(b) Narrow"]},
                        },
                    ],
                },
            }),
        )
        # Narrow panel (b) left edge must align near wide panel (a) left edge (not shifted to center!)
        x_a_left = sc_comp.molecules[0].bbox(pad=0.0)[0]
        x_b_left = sc_comp.molecules[2].bbox(pad=0.0)[0]
        x_a_mid = 0.5 * (sc_comp.molecules[0].bbox(pad=0.0)[0] + sc_comp.molecules[1].bbox(pad=0.0)[2])
        self.assertLess(abs(x_b_left - x_a_left), abs(x_b_left - x_a_mid), "Vertical composite with panel labels must default to align='left'")

        # (d) Disaccharide multi-ring centroid alignment in reaction
        disacc = ir_from_smiles("OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)[C@H](O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O", prefix="di")
        sc_rxn = assemble_scene(
            [s_glc2, disacc],
            DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "scene": {"kind": "reaction", "arrows": [{"reagent": "Glycosylation"}]},
            }),
        )
        cy_mono = _mol_ring_center_y(sc_rxn.molecules[0])
        cy_di = _mol_ring_center_y(sc_rxn.molecules[1])
        arr_y = 0.5 * (float(sc_rxn.arrows[0]["tail"][1]) + float(sc_rxn.arrows[0]["head"][1]))
        self.assertAlmostEqual(cy_mono, cy_di, delta=1.0)
        self.assertAlmostEqual(cy_di, arr_y, delta=1.5)

    # ------------------------------------------------------------------
    # 5. Catalytic cycle circularity, wrapped catalyst box & boundary-anchored in_mol/out_mol
    # ------------------------------------------------------------------
    def test_05_catalytic_cycle_circular_wrapped_box_and_boundary_io(self) -> None:
        mols = [
            ir_from_smiles("COc1ccccc1", prefix="c0"),
            ir_from_smiles("CC(=O)c1ccccc1", prefix="c1"),
            ir_from_smiles("Cc1ccccc1Br", prefix="c2"),
            ir_from_smiles("c1ccccc1", prefix="c3"),
            ir_from_smiles("CCOC(=O)C", prefix="in0"),
            ir_from_smiles("CC(=O)O", prefix="out0"),
        ]
        intent_dict = {
            "style_pack": "thesis_clean",
            "scene": {
                "kind": "catalytic_cycle",
                "cycle_style": "clean_arc",
                "direction": "cw",
                "max_box_width_bl": 5.5,
                "cycle_nodes": [
                    {
                        "text": "Active Pd(0) / Phosphine Ligand Catalyst Complex",
                        "subtitle": "generated in situ from precatalyst",
                        "box": True,
                        "max_box_width_bl": 5.5,
                    },
                    0,
                    1,
                    2,
                ],
                "steps": [
                    {"label": "Oxidative add.", "in_mol": 4},
                    {"label": "Insertion"},
                    {"label": "Elimination", "out_mol": 5},
                    {"label": "Regeneration"},
                ],
            },
        }
        sc = assemble_scene(mols, DisplayIntent.from_dict(intent_dict))
        bl = float(sc.style["bond_length"])
        lsz = float(sc.style["label_size"])

        # (a) Circular aspect ratio >= 0.85 based on cycle node centers
        node_xs = [0.5 * (sc.molecules[i].bbox(pad=0.0)[0] + sc.molecules[i].bbox(pad=0.0)[2]) for i in (0, 1, 2)]
        node_ys = [0.5 * (sc.molecules[i].bbox(pad=0.0)[1] + sc.molecules[i].bbox(pad=0.0)[3]) for i in (0, 1, 2)]
        self.assertTrue(len(sc.frames) >= 1, "Expected boxed top catalyst frame")
        top_fr = sc.frames[0]
        node_xs.append(0.5 * (top_fr["x0"] + top_fr["x1"]))
        node_ys.append(0.5 * (top_fr["y0"] + top_fr["y1"]))
        span_x = max(node_xs) - min(node_xs)
        span_y = max(node_ys) - min(node_ys)
        aspect = min(span_x, span_y) / max(span_x, span_y, 1e-6)
        self.assertGreaterEqual(aspect, 0.80, f"Catalytic cycle too squashed: aspect={aspect:.3f}")

        # (b) Top catalyst box wrapped across multiple lines and width bounded
        box_w = top_fr["x1"] - top_fr["x0"]
        self.assertLessEqual(box_w, 6.2 * bl + 16.0, f"Catalyst box too wide: {box_w:.1f} pt")
        wrapped_caps = [c for c in sc.captions if "Phosphine" in c.get("text", "")]
        self.assertEqual(len(wrapped_caps), 1)
        self.assertIn("\n", wrapped_caps[0]["text"], "Long catalyst box label must wrap to multiple lines")

        # (c) Boundary-anchored in_mol (4) and out_mol (5) arrows within <= 16 pt of molecule visual bbox
        branch_arrows = sc.arrows[4:]
        self.assertGreaterEqual(len(branch_arrows), 2)
        for m_idx, end_key in ((4, "tail"), (5, "head")):
            vb = _mol_visual_bbox(sc.molecules[m_idx], 0.0, lsz)
            min_gap = min(
                _pt_to_rect_signed_dist(float(a[end_key][0]), float(a[end_key][1]), vb)
                for a in branch_arrows
            )
            self.assertLessEqual(min_gap, 16.0, f"Cycle mol {m_idx} branch arrow gap {min_gap:.2f} pt > 16 pt")

    # ------------------------------------------------------------------
    # 6. Table footnote auto-wrap, NOESY curvature < 0 outside label, failed_target, presentation, Gate 2 text overflow
    # ------------------------------------------------------------------
    def test_06_footnote_wrap_noesy_failed_target_presentation_and_page_overflow(self) -> None:
        # (a) Long optimization table footnote auto-wraps and passes Gate 2
        long_fn = (
            "Reaction conditions: donor (0.10 mmol), acceptor (0.12 mmol), catalyst (5 mol%), "
            "4 A MS (100 mg) in dry CH2Cl2 (2.0 mL) under N2 at -40 degC for 2 h; isolated yields reported."
        )
        m_ref = ir_from_smiles("COc1ccccc1", prefix="opt")
        with tempfile.TemporaryDirectory() as tmp:
            p_tbl = Path(tmp) / "opt_table.cdxml"
            res_tbl = draw_from_ir(
                [m_ref],
                p_tbl,
                intent={
                    "style_pack": "thesis_clean",
                    "scene": {
                        "kind": "condition_optimization",
                        "title": "Table 1. Screening",
                        "headers": ["Entry", "Catalyst", "Yield (%)"],
                        "rows": [["1", "AuCl", "42"], ["2", "AuNTf2", "92"]],
                        "highlight_rows": [1],
                        "footnote": long_fn,
                    },
                },
                emit_svg=False,
                emit_png=False,
            )
            _assert_clean_gates(self, res_tbl, "opt_table_footnote")
            sc_tbl = assemble_scene(
                [m_ref],
                DisplayIntent.from_dict({
                    "style_pack": "thesis_clean",
                    "scene": {
                        "kind": "condition_optimization",
                        "title": "Table 1. Screening",
                        "headers": ["Entry", "Catalyst", "Yield (%)"],
                        "rows": [["1", "AuCl", "42"], ["2", "AuNTf2", "92"]],
                        "footnote": long_fn,
                    },
                }),
            )
            fn_caps = [c for c in sc_tbl.captions if "Reaction conditions:" in c.get("text", "")]
            self.assertEqual(len(fn_caps), 1)
            self.assertIn("\n", fn_caps[0]["text"], "Long table footnote must auto-wrap across lines")

            # (b) Gate 2 text_overflows_page detection
            tree = ET.parse(p_tbl)
            root = tree.getroot()
            page = root.find("page")
            pw = float(page.attrib["Width"])
            t_el = page.find("t")
            self.assertIsNotNone(t_el)
            t_el.attrib["p"] = f"{pw + 80.0:.2f} 20.00"
            p_ovf = Path(tmp) / "opt_table_overflow.cdxml"
            tree.write(p_ovf, encoding="utf-8", xml_declaration=True)
            g2_ovf = run_geometry_gate(p_ovf)
            self.assertFalse(g2_ovf["ok"])
            self.assertIn("text_overflows_page", {e["code"] for e in g2_ovf["errors"]})

            # Implicit wide heteroatom labels (H2N / HO) stay cleanly inside tight_canvas bounds in both presets
            for spk in ("thesis_clean", "presentation"):
                for tag_h, smi_h in (("aniline", "Nc1ccccc1"), ("aminophenol", "Oc1ccc(N)cc1")):
                    p_h = Path(tmp) / f"{tag_h}_{spk}.cdxml"
                    res_h = draw_from_ir(
                        ir_from_smiles(smi_h),
                        p_h,
                        intent={"style_pack": spk},
                        emit_svg=True,
                        emit_png=False,
                    )
                    _assert_clean_gates(self, res_h, f"{tag_h}_{spk}")

            # (c) NOESY curvature < 0 outside label placement
            ir_noesy = ir_from_smiles("C1CCCCC1")
            sc_n = assemble_scene(
                [ir_noesy],
                DisplayIntent.from_dict({
                    "style_pack": "thesis_clean",
                    "annotations": [
                        {
                            "kind": "noesy",
                            "from": {"mol": 0, "atom": "a0"},
                            "to": {"mol": 0, "atom": "a3"},
                            "curvature": -0.38,
                            "label": "NOE",
                        }
                    ],
                }),
            )
            self.assertEqual(len(sc_n.arrows), 1)
            arr_n = sc_n.arrows[0]
            cap_n = next(c for c in sc_n.captions if c["text"] == "NOE")
            p0_n, p1_n = arr_n["tail"], arr_n["head"]
            mid_x, mid_y = 0.5 * (p0_n[0] + p1_n[0]), 0.5 * (p0_n[1] + p1_n[1])
            # Vector from chord midpoint to label must point strictly away from arc center (convex outside)
            cx_a, cy_a = arr_n["center"]
            d_mid_c = math.hypot(mid_x - cx_a, mid_y - cy_a)
            d_lbl_c = math.hypot(cap_n["x"] - cx_a, cap_n["y"] - cy_a)
            self.assertGreater(d_lbl_c, d_mid_c, "NOESY curvature < 0 label must sit on convex outside of arc")

            # (d) style_role="failed_target" #808080 tinting + black "N.D." subtitle via render_recipe
            p_fail = Path(tmp) / "failed_target.cdxml"
            res_fail = render_recipe(
                {
                    "style_pack": "thesis_clean",
                    "scene": {"kind": "row"},
                    "items": [
                        {"smiles": "COc1ccccc1", "title": "2a", "subtitle": "91%"},
                        {"smiles": "O=[N+]([O-])c1ccccc1", "title": "2b", "subtitle": "N.D.", "style_role": "failed_target"},
                    ],
                },
                out_cdxml=p_fail,
                emit_svg=True,
                emit_png=False,
            )
            _assert_clean_gates(self, res_fail, "failed_target_recipe")
            svg_fail = Path(res_fail["svg"]).read_text(encoding="utf-8")
            self.assertIn("#808080", svg_fail, "failed_target molecule must render in #808080 gray")
            # Confirm "N.D." caption uses black color_idx=3 (not gray)
            sc_fail = assemble_scene(
                [ir_from_smiles("O=[N+]([O-])c1ccccc1")],
                DisplayIntent.from_dict({
                    "style_pack": "thesis_clean",
                    "style_role": "failed_target",
                    "scene": {"kind": "single", "titles": ["2b"], "subtitles": ["N.D."]},
                }),
            )
            nd_cap = next(c for c in sc_fail.captions if c["text"] == "N.D.")
            self.assertEqual(int(nd_cap.get("color_idx", 3)), 3, "'N.D.' subtitle must stay crisp black")

            # (e) "presentation" style preset (DisplayIntent, draw_from_ir, MCP chem_draw, IR schema keys)
            bundle = load_packs(include_user_packs=False)
            self.assertIn("presentation", bundle.styles)
            self.assertEqual(float(bundle.styles["presentation"]["bond_length"]), 25.2)
            self.assertEqual(float(bundle.styles["presentation"]["label_size"]), 14.0)
            p_pres = Path(tmp) / "pres.cdxml"
            res_mcp = dispatch_tool(
                "chem_draw",
                {
                    "smiles": "COc1ccccc1",
                    "out_cdxml": str(p_pres),
                    "style_pack": "presentation",
                    "emit_svg": False,
                    "emit_png": False,
                },
            )
            _assert_clean_gates(self, res_mcp, "presentation_mcp")

            # (f) Strict IR schema accepts all new v0.4.0 keys cleanly
            di_v040 = DisplayIntent.from_dict({
                "style_pack": "presentation",
                "style_role": "failed_target",
                "color": "#808080",
                "scene": {
                    "kind": "composite",
                    "center_last_row": True,
                    "max_box_width_bl": 6.0,
                    "rx_bl": 4.0,
                    "ry_bl": 4.0,
                    "elliptical": False,
                    "blocks": [
                        {
                            "mol_indices": [0],
                            "style_role": "failed_target",
                            "color": "#808080",
                            "panel_label": "(a)",
                            "label": "A",
                            "title": "(a) Test",
                            "max_box_width_bl": 5.8,
                            "intent": {"style_pack": "presentation"},
                            "display_intent": {"color": "#808080"},
                            "scene": {"kind": "single"},
                        }
                    ],
                },
            })
            self.assertEqual(di_v040.style_pack, "presentation")
            self.assertTrue(di_v040.scene["center_last_row"])
            norm_sc = normalize_and_validate_scene({"kind": "catalytic_cycle", "rx_bl": 4.5, "ry_bl": 4.5, "elliptical": False, "max_box_width_bl": 5.5})
            self.assertEqual(norm_sc["max_box_width_bl"], 5.5)


if __name__ == "__main__":
    unittest.main(verbosity=2)
