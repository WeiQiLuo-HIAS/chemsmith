"""Fast comprehensive regression tests for ChemSmith v0.4.2 upgrades."""

from __future__ import annotations

import math
import sys
import tempfile
import time
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.canvas import VWavy, cdxml_to_vector_doc
from chemsmith.core import AtomIR, BondIR, ChemIR, DisplayIntent, MotifTagIR, compile_sugar_spec, ir_from_smiles, verify_ir
from chemsmith.core.rich_text import flip_left_chem_label
from chemsmith.gates.geometry_gate import run_geometry_gate
from chemsmith.layout import assemble_molecule, assemble_scene
from chemsmith.layout.scene_primitives import _mol_visual_bbox
from chemsmith.packs import load_packs
from chemsmith.pipeline import draw_from_ir, verify_file
from chemsmith.recipe import render_recipe
from chemsmith.scaffolds import FuranoseHaworthPlugin, PyranoseChairPlugin, RING_TEMPLATES


def _assert_clean_gates(tc: unittest.TestCase, res: dict, label: str, *, check_gate1: bool = True) -> None:
    tc.assertTrue(res.get("ok"), f"{label}: render failed: {res}")
    if check_gate1:
        g1 = res.get("gate1", [])
        if isinstance(g1, list):
            tc.assertTrue(all(g.get("ok") for g in g1), f"{label}: gate1 failed: {g1}")
        elif isinstance(g1, dict):
            tc.assertTrue(g1.get("ok", True), f"{label}: gate1 failed: {g1}")
    g2 = res.get("gate2", {})
    tc.assertTrue(g2.get("ok", True), f"{label}: gate2 failed: {g2}")
    tc.assertEqual(g2.get("errors", []), [], f"{label}: gate2 errors: {g2.get('errors')}")


def _colortable_hex(root: ET.Element) -> dict[str, str]:
    """Map CDXML color index string ('2', '3', ...) to uppercase '#RRGGBB'."""
    out: dict[str, str] = {}
    ct = root.find("colortable")
    if ct is None:
        return out
    for idx, col in enumerate(ct.findall("color")):
        r = int(round(float(col.attrib.get("r", "0")) * 255.0))
        g = int(round(float(col.attrib.get("g", "0")) * 255.0))
        b = int(round(float(col.attrib.get("b", "0")) * 255.0))
        out[str(idx + 2)] = f"#{r:02X}{g:02X}{b:02X}"
    return out


class TestV042Upgrades(unittest.TestCase):
    # ------------------------------------------------------------------
    # 1. Native ChemDraw sShaded substituent sphere + 5d C5-C6-OR up-right flip
    # ------------------------------------------------------------------
    def test_01_native_sshaded_sphere_and_c5_c6_up_right_flip(self) -> None:
        smi = "CO[C@H]1O[C@H](COCc2ccccc2)[C@@H](O*)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1"
        ir = ir_from_smiles(smi)
        intent_dict = {
            "style_pack": "thesis_clean",
            "substituent_spheres": [
                {
                    "label": "Man",
                    "fill": "#F5E3E3",
                    "radius_bl": 0.60,
                    "bond_color": "#6A6199",
                    "bond_style": "Bold",
                    "orbital_type": "sShaded",
                }
            ],
        }
        style = load_packs(include_user_packs=False).styles["thesis_clean"]
        bl = float(style["bond_length"])
        asm = assemble_molecule(ir, DisplayIntent.from_dict(intent_dict), style)
        pyr = PyranoseChairPlugin()
        pm = pyr.match(ir)[0]
        c5_id = pm.atom_map["C5"]
        c6_id = pm.atom_map["C6"]
        o6_id = next(nb for nb in ir.neighbor_ids(c6_id) if nb != c5_id and nb in asm.nodes)
        dx6 = asm.nodes[o6_id]["x"] - asm.nodes[c6_id]["x"]
        dy6 = asm.nodes[o6_id]["y"] - asm.nodes[c6_id]["y"]
        ang6 = math.degrees(math.atan2(dy6, dx6))
        self.assertGreater(dx6, 0.0, f"5d C5-C6-OR must flip up-right over O5, got dx={dx6:.2f}")
        self.assertLess(dy6, 0.0, f"5d C5-C6-OR must flip up-right over O5, got dy={dy6:.2f}")
        self.assertTrue(-40.0 <= ang6 <= -16.0, f"Expected C6-OR angle near -28 deg, got {ang6:.1f} deg")

        with tempfile.TemporaryDirectory() as tmp:
            cdxml_p = Path(tmp) / "sphere_5d.cdxml"
            res = draw_from_ir(ir, cdxml_p, intent=intent_dict, emit_svg=True, emit_png=False)
            _assert_clean_gates(self, res, "sphere_5d", check_gate1=False)
            root = ET.fromstring(cdxml_p.read_text(encoding="utf-8"))
            cmap = _colortable_hex(root)
            page = root.find("page")
            self.assertIsNotNone(page)

            orbitals = [
                g for g in page.findall("graphic")
                if g.attrib.get("GraphicType") == "Orbital"
                and g.attrib.get("OvalType") == "Circle Shaded"
                and g.attrib.get("OrbitalType") == "sShaded"
            ]
            self.assertEqual(len(orbitals), 1, "Expected 1 native sShaded Orbital graphic")
            orb = orbitals[0]
            self.assertEqual(cmap.get(orb.attrib.get("color", "")), "#F5E3E3")
            cx, cy, _ = [float(v) for v in orb.attrib["Center3D"].split()]
            mx, my, _ = [float(v) for v in orb.attrib["MajorAxisEnd3D"].split()]
            rad_bl = math.hypot(mx - cx, my - cy) / bl
            self.assertAlmostEqual(rad_bl, 0.60, delta=0.03)
            z_orb = int(orb.attrib["Z"])

            purple_bold = [
                b for b in page.iter("b")
                if b.attrib.get("Display") == "Bold" and cmap.get(b.attrib.get("color", "")) == "#6A6199"
            ]
            self.assertEqual(len(purple_bold), 1, "Expected 1 Bold #6A6199 sphere-link bond")
            z_bond = int(purple_bold[0].attrib["Z"])

            man_texts = [
                t for t in page.findall("t")
                if "".join(s.text or "" for s in t.findall("s")).strip() == "Man"
            ]
            self.assertEqual(len(man_texts), 1, "Expected 1 bold sphere label 'Man'")
            z_lbl = int(man_texts[0].attrib["Z"])
            self.assertTrue(
                z_bond < z_orb < z_lbl,
                f"Expected strict Z order bond ({z_bond}) < sphere ({z_orb}) < bold label ({z_lbl})",
            )
            self.assertTrue(any(s.attrib.get("face") == "1" for s in man_texts[0].findall("s")))

            svg_txt = Path(res["svg"]).read_text(encoding="utf-8")
            self.assertIn("radialGradient", svg_txt)
            self.assertIn(">Man<", svg_txt)

    # ------------------------------------------------------------------
    # 2. substituent_legend rounded frame standalone & attached to grid
    # ------------------------------------------------------------------
    def test_02_substituent_legend_standalone_and_grid_attached(self) -> None:
        donor_smi = "*[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@@H]1OCc1ccccc1"
        legend_spec = {
            "label": "Man",
            "fill": "#F5E3E3",
            "border_color": "#C7ABB9",
            "corner_radius": 600,
            "bond_color": "#6A6199",
            "bond_style": "Bold",
            "smiles": donor_smi,
        }
        standalone_recipe = {
            "style_pack": "thesis_clean",
            "scene": {"kind": "substituent_legend", **legend_spec},
        }
        grid_recipe = {
            "style_pack": "thesis_clean",
            "items": [
                {
                    "smiles": "CO[C@H]1O[C@H](COCc2ccccc2)[C@@H](O*)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
                    "title": "**5d**",
                    "substituent_spheres": [
                        {"label": "Man", "fill": "#F5E3E3", "bond_color": "#6A6199", "bond_style": "Bold"}
                    ],
                },
                {
                    "smiles": "CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O",
                    "title": "**5e**",
                },
            ],
            "scene": {
                "kind": "scope_grid",
                "per_row": 2,
                "substituent_legend": {**legend_spec, "position": "top_right"},
            },
        }

        with tempfile.TemporaryDirectory() as tmp:
            p_leg = Path(tmp) / "legend_standalone.cdxml"
            res_l = render_recipe(standalone_recipe, out_cdxml=p_leg, emit_svg=True, emit_png=False)
            _assert_clean_gates(self, res_l, "legend_standalone", check_gate1=False)
            root_l = ET.fromstring(p_leg.read_text(encoding="utf-8"))
            cmap_l = _colortable_hex(root_l)
            page_l = root_l.find("page")
            rects = [
                g for g in page_l.findall("graphic")
                if g.attrib.get("GraphicType") == "Rectangle" and g.attrib.get("CornerRadius") == "600"
            ]
            self.assertEqual(len(rects), 1, "Expected 1 rounded legend frame with CornerRadius=600")
            self.assertEqual(cmap_l.get(rects[0].attrib.get("color", "")), "#C7ABB9")
            orbs = [g for g in page_l.findall("graphic") if g.attrib.get("OrbitalType") == "sShaded"]
            self.assertEqual(len(orbs), 1)
            bold_stubs = [
                b for b in page_l.iter("b")
                if b.attrib.get("Display") == "Bold" and cmap_l.get(b.attrib.get("color", "")) == "#6A6199"
            ]
            self.assertEqual(len(bold_stubs), 1, "Expected bold #6A6199 attachment stub in legend")
            has_wavy_cut = any(
                b.attrib.get("Display") == "Wavy" for b in page_l.iter("b")
            ) or any(
                g.attrib.get("LineType") == "Wavy" for g in page_l.findall("graphic")
            )
            self.assertTrue(has_wavy_cut, "Expected perpendicular wavy scission cut on legend donor stub")

            p_grid = Path(tmp) / "grid_with_legend.cdxml"
            res_g = render_recipe(grid_recipe, out_cdxml=p_grid, emit_svg=False, emit_png=False)
            _assert_clean_gates(self, res_g, "grid_with_legend", check_gate1=False)
            root_g = ET.fromstring(p_grid.read_text(encoding="utf-8"))
            page_g = root_g.find("page")
            self.assertTrue(
                any(g.attrib.get("CornerRadius") == "600" for g in page_g.findall("graphic")),
                "Expected attached rounded legend frame in grid scene",
            )
            self.assertGreaterEqual(
                sum(1 for g in page_g.findall("graphic") if g.attrib.get("OrbitalType") == "sShaded"),
                2,
                "Expected sShaded sphere both on substrate 5d and inside attached legend",
            )

    # ------------------------------------------------------------------
    # 3. flip_left_chem_label & Gate 2 wrong_side_group_label guard
    # ------------------------------------------------------------------
    def test_03_flip_left_chem_label_and_gate2_guard(self) -> None:
        expected_pairs = {
            "CF3": "F3C",
            "AuPPh3": "Ph3PAu",
            "NO2": "O2N",
            "CO2Me": "MeO2C",
            "PPh3": "Ph3P",
            "OBn": "BnO",
            "CH2CF3": "F3CCH2",
            "NHBoc": "BocHN",
        }
        for raw, want in expected_pairs.items():
            self.assertEqual(flip_left_chem_label(raw), want, f"flip_left_chem_label({raw!r})")

        bad_cdxml = (
            '<?xml version="1.0" encoding="UTF-8" ?>'
            '<CDXML BondLength="25.20" LabelSize="14.0">'
            '<page id="1" Width="200" Height="100">'
            '<fragment id="2">'
            '<n id="10" p="100.00 50.00" Element="6"/>'
            '<n id="11" p="74.80 50.00" NodeType="GenericNickname">'
            '<t p="74.80 55.00" Justification="Right"><s font="3" size="14.0">CF3</s></t>'
            '</n>'
            '<b id="20" B="10" E="11"/>'
            '</fragment></page></CDXML>'
        )
        with tempfile.TemporaryDirectory() as tmp:
            bad_p = Path(tmp) / "bad_left_cf3.cdxml"
            bad_p.write_text(bad_cdxml, encoding="utf-8")
            g2_bad = run_geometry_gate(bad_p)
            self.assertFalse(g2_bad["ok"], "Unflipped left-attached CF3 must fail Gate 2")
            ws_errs = [e for e in g2_bad["errors"] if e.get("code") == "wrong_side_group_label"]
            self.assertEqual(len(ws_errs), 1)
            self.assertEqual(ws_errs[0].get("expected"), "F3C")

            # Real molecule with left-facing CF3 & NO2 renders cleanly with flipped labels
            p_ok = Path(tmp) / "flipped_ok.cdxml"
            res_ok = draw_from_ir(
                ir_from_smiles("FC(F)(F)c1ccc([N+](=O)[O-])cc1"),
                p_ok,
                intent={"style_pack": "thesis_clean"},
                emit_svg=False,
                emit_png=False,
            )
            _assert_clean_gates(self, res_ok, "flipped_ok")

    # ------------------------------------------------------------------
    # 4. Compact [3.3.0] 3E 5,6-isopropylidene, D-Manp C2-ax (1.44 BL), MNBA (1.20 BL)
    # ------------------------------------------------------------------
    def test_04_compact_330_manp_c2ax_and_mnba_clearance(self) -> None:
        style = load_packs(include_user_packs=False).styles["thesis_clean"]
        bl = float(style["bond_length"])

        # (a) Compact [3.3.0] 3E 5,6-isopropylidene height <= 3.20 BL & 0 crossings
        smi_330 = "CC1(C)O[C@@H]2[C@H](O1)C(C)=[O+][C@@H]2[C@H]1COC(C)(C)O1"
        ir_330 = ir_from_smiles(smi_330)
        fur = FuranoseHaworthPlugin()
        fm = fur.match(ir_330)[0]
        lk = fur.layout_2d(ir_330, fm, bl, {})
        c4_y = lk.coords[fm.atom_map["C4"]][1]
        min_y_all = min(y for _, y in lk.coords.values())
        h_56_bl = (c4_y - min_y_all) / bl
        self.assertLessEqual(h_56_bl, 3.20, f"[3.3.0] 3E height above C4 {h_56_bl:.2f} BL > 3.20 BL")
        self.assertEqual(lk.extra_crossing_pairs, [])

        # (b) D-Manp 4C1 C2-ax-up length ~ 1.44 BL
        smi_manp = "CO[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@@H]1OCc1ccccc1"
        ir_manp = ir_from_smiles(smi_manp)
        pyr = PyranoseChairPlugin()
        pm_man = pyr.match(ir_manp)[0]
        asm_man = assemble_molecule(ir_manp, DisplayIntent.from_dict({"style_pack": "thesis_clean"}), style)
        c2_id = pm_man.atom_map["C2"]
        ring_set = {pm_man.atom_map[r] for r in ("O5", "C1", "C2", "C3", "C4", "C5")}
        o2_id = next(nb for nb in ir_manp.neighbor_ids(c2_id) if nb not in ring_set and nb in asm_man.nodes)
        c2_o2_bl = math.hypot(
            asm_man.nodes[o2_id]["x"] - asm_man.nodes[c2_id]["x"],
            asm_man.nodes[o2_id]["y"] - asm_man.nodes[c2_id]["y"],
        ) / bl
        self.assertTrue(1.40 <= c2_o2_bl <= 1.48, f"D-Manp C2-ax length {c2_o2_bl:.3f} BL expected ~1.44 BL")

        # (c) MNBA 1.20 BL bridge bond & clean right-parenthesis clearance
        smi_mnba = "Cc1cccc([N+](=O)[O-])c1C(=O)OC(=O)c1c(C)cccc1[N+](=O)[O-]"
        ir_mnba = ir_from_smiles(smi_mnba)
        with tempfile.TemporaryDirectory() as tmp:
            p_330 = Path(tmp) / "c330.cdxml"
            _assert_clean_gates(self, draw_from_ir(ir_330, p_330, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False), "c330")
            p_man = Path(tmp) / "manp.cdxml"
            _assert_clean_gates(self, draw_from_ir(ir_manp, p_man, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False), "manp")
            p_mnba = Path(tmp) / "mnba.cdxml"
            res_mnba = draw_from_ir(ir_mnba, p_mnba, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
            _assert_clean_gates(self, res_mnba, "mnba")
            root_m = ET.fromstring(p_mnba.read_text(encoding="utf-8"))
            page_m = root_m.find("page")
            brackets = [
                g for g in page_m.findall("graphic")
                if g.attrib.get("GraphicType") == "Bracket" and g.attrib.get("BracketType") == "Round"
            ]
            self.assertEqual(len(brackets), 2, "Expected left & right Round brackets on collapsed MNBA")
            # Locate bridging O (Element=8, NumHydrogens=0, degree 1 in collapsed fragment)
            frag_m = page_m.find("fragment")
            fnodes = {n.attrib["id"]: n for n in frag_m.findall("n")}
            fadj: dict[str, list[str]] = {nid: [] for nid in fnodes}
            for b in frag_m.findall("b"):
                u, v = b.attrib["B"], b.attrib["E"]
                if u in fadj and v in fadj:
                    fadj[u].append(v)
                    fadj[v].append(u)
            o_br_ids = [
                nid for nid, n in fnodes.items()
                if n.attrib.get("Element") == "8" and n.attrib.get("NumHydrogens") == "0" and len(fadj[nid]) == 1
            ]
            self.assertEqual(len(o_br_ids), 1)
            oid = o_br_ids[0]
            cid = fadj[oid][0]
            ox, oy = [float(v) for v in fnodes[oid].attrib["p"].split()]
            cx, cy = [float(v) for v in fnodes[cid].attrib["p"].split()]
            br_bl = math.hypot(ox - cx, oy - cy) / bl
            self.assertTrue(1.15 <= br_bl <= 1.52, f"MNBA C-O bridge {br_bl:.3f} BL expected in [1.15, 1.52] BL")
            right_br_x = max(float(g.attrib["BoundingBox"].split()[0]) for g in brackets)
            self.assertGreater(ox - right_br_x, 8.0, "Right parenthesis must clearly separate from bridging O")

    # ------------------------------------------------------------------
    # 5. Stretched 4C1/1C4 chair (H=0.9850 BL) & all 6 oxocarbenium families
    # ------------------------------------------------------------------
    def test_05_stretched_chair_and_six_oxocarbenium_families(self) -> None:
        for key in ("chair_4C1", "chair_1C4"):
            ys = [y for _, y in RING_TEMPLATES[key].coords.values()]
            self.assertAlmostEqual(max(ys) - min(ys), 0.9850, places=4, msg=f"{key} height != 0.9850 BL")

        smi_dglc_oxo = "COC[C@H]1[O+]=C[C@H](OC)[C@@H](OC)[C@@H]1OC"
        smi_lrha_oxo = "C[C@@H]1[O+]=C[C@@H](OC)[C@H](OC)[C@@H]1OC"
        smi_46bn_oxo = "CO[C@@H]1C=[O+][C@@H]2CO[C@@H](c3ccccc3)O[C@H]2[C@@H]1OC"
        smi_fur_330 = "CC1(C)O[C@@H]2[C@H](O1)C(C)=[O+][C@@H]2[C@H]1COC(C)(C)O1"

        # Bare schematic pyranosyl oxocarbenium (<= 1 substituent on C2..C5 -> defaults to 4H3_generic)
        ir_bare_oxo = ChemIR(
            atoms=[
                AtomIR("bo_O5", "O", charge=1),
                AtomIR("bo_C1", "C"),
                AtomIR("bo_C2", "C"),
                AtomIR("bo_C3", "C"),
                AtomIR("bo_C4", "C"),
                AtomIR("bo_C5", "C"),
            ],
            bonds=[
                BondIR("bo_b1", "bo_O5", "bo_C1", order=2.0),
                BondIR("bo_b2", "bo_C1", "bo_C2"),
                BondIR("bo_b3", "bo_C2", "bo_C3"),
                BondIR("bo_b4", "bo_C3", "bo_C4"),
                BondIR("bo_b5", "bo_C4", "bo_C5"),
                BondIR("bo_b6", "bo_C5", "bo_O5"),
            ],
            motifs=[
                MotifTagIR(
                    "pyranose",
                    {"O5": "bo_O5", "C1": "bo_C1", "C2": "bo_C2", "C3": "bo_C3", "C4": "bo_C4", "C5": "bo_C5"},
                    params={"oxocarbenium": True},
                )
            ],
        )
        verify_ir(ir_bare_oxo)

        # Default conformer selection: substituted -> Chair-Direct; bare -> 4H3_generic
        pyr = PyranoseChairPlugin()
        lk_dglc = pyr.layout_2d(ir_from_smiles(smi_dglc_oxo), pyr.match(ir_from_smiles(smi_dglc_oxo))[0], 25.2, {})
        self.assertEqual(lk_dglc.meta.get("oxocarbenium_conformer"), "chair_4C1")
        lk_lrha = pyr.layout_2d(ir_from_smiles(smi_lrha_oxo), pyr.match(ir_from_smiles(smi_lrha_oxo))[0], 25.2, {})
        self.assertEqual(lk_lrha.meta.get("oxocarbenium_conformer"), "chair_1C4")
        lk_bare = pyr.layout_2d(ir_bare_oxo, pyr.match(ir_bare_oxo)[0], 25.2, {})
        self.assertEqual(lk_bare.meta.get("oxocarbenium_conformer"), "4H3_generic")

        cases = [
            ("chair_dglc_default", ir_from_smiles(smi_dglc_oxo), {"style_pack": "thesis_clean"}, True),
            ("chair_lrha_default", ir_from_smiles(smi_lrha_oxo), {"style_pack": "thesis_clean"}, True),
            ("oxo_4E", ir_from_smiles(smi_dglc_oxo), {"style_pack": "thesis_clean", "oxocarbenium_conformer": "4E"}, True),
            ("oxo_4H3_bare_default", ir_bare_oxo, {"style_pack": "thesis_clean"}, True),
            ("oxo_3H4_generic", ir_from_smiles(smi_lrha_oxo), {"style_pack": "thesis_clean", "oxocarbenium_conformer": "3H4_generic"}, True),
            ("oxo_4H3_sideon", ir_from_smiles(smi_dglc_oxo), {"style_pack": "thesis_clean", "oxocarbenium_conformer": "4H3_sideon"}, True),
            ("oxo_3H4_sideon", ir_from_smiles(smi_lrha_oxo), {"style_pack": "thesis_clean", "oxocarbenium_conformer": "3H4_sideon"}, True),
            ("oxo_B25_46bn", ir_from_smiles(smi_46bn_oxo), {"style_pack": "thesis_clean", "oxocarbenium_conformer": "B25"}, True),
            ("fur_330_oxo", ir_from_smiles(smi_fur_330), {"style_pack": "thesis_clean"}, True),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            for name, ir_c, intent_d, chk_g1 in cases:
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir_c, p, intent=intent_d, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name, check_gate1=chk_g1)

            # Family 5: generic_haworth donor & oxocarbenium
            for tag, gh_spec in (
                ("gh_donor", {"variant": "donor", "pg_label": "PGO", "anomeric_group": "OABz", "anomeric_bond": "wavy"}),
                ("gh_oxo", {"variant": "oxocarbenium", "pg_label": "PGO", "circled_charge": True, "counterion": "OTf-"}),
            ):
                p_gh = Path(tmp) / f"{tag}.cdxml"
                res_gh = render_recipe(
                    {"style_pack": "thesis_clean", "generic_haworth": gh_spec},
                    out_cdxml=p_gh,
                    emit_svg=True,
                    emit_png=False,
                )
                _assert_clean_gates(self, res_gh, tag, check_gate1=False)

    # ------------------------------------------------------------------
    # 6. Wavy heteroatom trimming, catalytic cycle symmetry & disaccharide uniformity
    # ------------------------------------------------------------------
    def test_06_wavy_trimming_cycle_symmetry_and_disaccharide_uniformity(self) -> None:
        style = load_packs(include_user_packs=False).styles["thesis_clean"]
        bl = float(style["bond_length"])

        with tempfile.TemporaryDirectory() as tmp:
            # (a) Wavy bond heteroatom trimming (C1 ~~~ OAd & C1 ~~~ OABz) -> 1.5-2.5 pt ink gap
            p_gh = Path(tmp) / "gh_wavy_oabz.cdxml"
            res_gh = render_recipe(
                {
                    "style_pack": "thesis_clean",
                    "generic_haworth": {"variant": "donor", "pg_label": "PGO", "anomeric_group": "OABz", "anomeric_bond": "wavy"},
                },
                out_cdxml=p_gh,
                emit_svg=False,
                emit_png=False,
            )
            _assert_clean_gates(self, res_gh, "gh_wavy_oabz", check_gate1=False)
            vdoc_gh = cdxml_to_vector_doc(p_gh)
            wavy_items = [it for it in vdoc_gh.items if isinstance(it, VWavy)]
            # Find the horizontal/angled anomeric wavy bond (not the vertical left scission wavy line)
            anom_wavys = [w for w in wavy_items if abs(w.x2 - w.x1) > abs(w.y2 - w.y1)]
            self.assertEqual(len(anom_wavys), 1)
            aw = anom_wavys[0]
            wavy_len = math.hypot(aw.x2 - aw.x1, aw.y2 - aw.y1)
            # Raw bond is ~25.2 pt; trimmed wavy shaft must stop cleanly short of OABz glyph (trimmed 6-12 pt)
            self.assertTrue(12.0 <= wavy_len <= 20.5, f"Anomeric wavy OABz length {wavy_len:.2f} pt not trimmed cleanly")

            # Pyranose C1 ~~~ OAd wavy trimming (unspecified anomer -> passes Gate 1 + Gate 2)
            ir_oad = ir_from_smiles("O[C@H]1[C@H](O)[C@@H](CO)OC(OC23CC4CC(CC(C4)C2)C3)[C@@H]1O")
            p_oad = Path(tmp) / "pyr_wavy.cdxml"
            res_oad = draw_from_ir(
                ir_oad,
                p_oad,
                intent={"style_pack": "thesis_clean", "orientations": {"pyr_1": {"anomeric_bond_style": "wavy"}}},
                emit_svg=False,
                emit_png=False,
            )
            _assert_clean_gates(self, res_oad, "pyr_wavy")
            vdoc_oad = cdxml_to_vector_doc(p_oad)
            oad_wavys = [it for it in vdoc_oad.items if isinstance(it, VWavy)]
            self.assertEqual(len(oad_wavys), 1)
            ow = oad_wavys[0]
            ow_len = math.hypot(ow.x2 - ow.x1, ow.y2 - ow.y1)
            self.assertTrue(12.0 <= ow_len <= 20.5, f"Pyranose C1~~~OAd wavy length {ow_len:.2f} pt not trimmed cleanly")

            # (b) Catalytic cycle left-right external I/O height symmetry (|dy| <= 1.0 pt)
            cyc_irs = [
                ir_from_smiles("c1ccccc1", prefix="c0"),
                ir_from_smiles("Cc1ccccc1", prefix="c1"),
                ir_from_smiles("CCc1ccccc1", prefix="c2"),
                ir_from_smiles("COc1ccccc1", prefix="c3"),
                ir_from_smiles("CCO", prefix="in0"),
                ir_from_smiles("CC(=O)O", prefix="out0"),
            ]
            cyc_intent = DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "scene": {
                    "kind": "catalytic_cycle",
                    "cycle_mols": [0, 1, 2, 3],
                    "center_label": "Cycle",
                    "steps": [
                        {"in_mol": 4, "reagent": "Step 1"},
                        {"reagent": "Step 2"},
                        {"reagent": "Step 3"},
                        {"out_mol": 5, "reagent": "Step 4"},
                    ],
                },
            })
            sc_cyc = assemble_scene(cyc_irs, cyc_intent)
            vb_l = _mol_visual_bbox(sc_cyc.molecules[5], 0.0, float(style["label_size"]))
            vb_r = _mol_visual_bbox(sc_cyc.molecules[4], 0.0, float(style["label_size"]))
            cy_l = 0.5 * (vb_l[1] + vb_l[3])
            cy_r = 0.5 * (vb_r[1] + vb_r[3])
            self.assertLessEqual(abs(cy_l - cy_r), 1.0, f"Catalytic cycle L/R external height drift |{cy_l - cy_r:.2f}| > 1.0 pt")

            # (c) Disaccharide glycosidic bond uniformity (lactose: 1.00 / 1.00 BL)
            smi_lactose = "OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)[C@@H](O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@H]1O"
            ir_lac = ir_from_smiles(smi_lactose)
            asm_lac = assemble_molecule(ir_lac, DisplayIntent.from_dict({"style_pack": "thesis_clean"}), style)
            pyr = PyranoseChairPlugin()
            pms = pyr.match(ir_lac)
            self.assertEqual(len(pms), 2)
            ring_sets = [{pm.atom_map[r] for r in ("O5", "C1", "C2", "C3", "C4", "C5")} for pm in pms]
            bridge_o = [
                a.id for a in ir_lac.atoms
                if a.element == "O"
                and len(ir_lac.neighbor_ids(a.id)) == 2
                and sum(1 for rs in ring_sets if any(nb in rs for nb in ir_lac.neighbor_ids(a.id))) == 2
            ]
            self.assertEqual(len(bridge_o), 1, "Expected 1 glycosidic bridging O in lactose")
            bo_id = bridge_o[0]
            for nb in ir_lac.neighbor_ids(bo_id):
                d_bl = math.hypot(
                    asm_lac.nodes[nb]["x"] - asm_lac.nodes[bo_id]["x"],
                    asm_lac.nodes[nb]["y"] - asm_lac.nodes[bo_id]["y"],
                ) / bl
                self.assertTrue(0.95 <= d_bl <= 1.05, f"Lactose glycosidic bond {d_bl:.3f} BL not uniform ~1.00 BL")
            p_lac = Path(tmp) / "lactose.cdxml"
            res_lac = draw_from_ir(ir_lac, p_lac, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
            _assert_clean_gates(self, res_lac, "lactose")
            self.assertTrue(verify_file(p_lac, expected_smiles=smi_lactose)["ok"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
