"""Comprehensive fast regression tests for ChemSmith v0.3.3 features and fixes."""

from __future__ import annotations

import math
import re
import sys
import tempfile
import time
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.canvas.vector_doc import VDot, VLine, VText, cdxml_to_vector_doc, scene_to_vector_doc
from chemsmith.core.ir import DisplayIntent, ir_from_smiles
from chemsmith.core.rich_text import estimate_spans_bbox, parse_rich_text
from chemsmith.gates.geometry_gate import _point_in_polygon_with_margin, run_geometry_gate
from chemsmith.layout.mol_assembler import assemble_molecule
from chemsmith.layout.scene_layout import assemble_scene
from chemsmith.packs import load_packs
from chemsmith.pipeline import draw_from_ir, verify_file
from chemsmith.recipe import render_recipe
from chemsmith.scaffolds.adamantane_cage import AdamantanePlugin
from chemsmith.scaffolds.furanose_haworth import FuranoseHaworthPlugin
from chemsmith.scaffolds.pyranose_chair import PyranoseChairPlugin
from chemsmith.superatom import AbbreviationRegistry


def _assert_clean_gates(tc: unittest.TestCase, res: dict, label: str) -> None:
    tc.assertTrue(res.get("ok"), f"{label}: draw failed: {res}")
    g1_list = res.get("gate1", [])
    tc.assertTrue(all(g.get("ok") for g in g1_list), f"{label}: Gate 1 failed: {g1_list}")
    g2 = res.get("gate2", {})
    tc.assertTrue(g2.get("ok"), f"{label}: Gate 2 failed: {g2}")
    tc.assertEqual(g2.get("errors", []), [], f"{label}: Gate 2 errors: {g2.get('errors')}")
    tc.assertEqual(g2.get("warnings", []), [], f"{label}: Gate 2 warnings: {g2.get('warnings')}")


def _superatom_labels(cdxml_path: Path) -> list[str]:
    root = ET.fromstring(cdxml_path.read_text(encoding="utf-8"))
    labels: list[str] = []
    for n in root.iter("n"):
        if n.attrib.get("NodeType") == "Fragment":
            t = n.find("t")
            if t is not None:
                labels.append("".join(s.text or "" for s in t.findall("s")))
    return labels


class TestV033Fixes(unittest.TestCase):
    # ------------------------------------------------------------------
    # 1. Pointed-apex Adamantane + redundant-@ bridgehead stereo guard
    # ------------------------------------------------------------------
    def test_01_pointed_apex_adamantane_and_redundant_bridgehead_stereo(self) -> None:
        adam = AdamantanePlugin()
        cases = {
            "1_adamantanol_red": "O[C@]34CC5C[C@@H](C[C@H](C5)C3)C4",
            "1_adamantyl_rad_red": "[C@]34CC5C[C@@H](C[C@H](C5)C3)C4",
            "1_adamantyl_glcp_red": "O[C@H]1[C@H](O)[C@@H](CO)O[C@@H](O[C@]34CC5C[C@@H](C[C@H](C5)C3)C4)[C@@H]1O",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in cases.items():
                t0 = time.perf_counter()
                ir = ir_from_smiles(smi)
                matches = adam.match(ir)
                self.assertEqual(len(matches), 1, f"{name}: expected 1 adamantane match")
                lk = adam.layout_2d(ir, matches[0], 25.2, {})
                amap = matches[0].atom_map
                # Official ChemDraw pointed-apex silhouette: M34 strictly lowest (largest y), M12 strictly highest (smallest y)
                ys = {role: lk.coords[aid][1] for role, aid in amap.items()}
                self.assertEqual(max(ys, key=ys.get), "M34", f"{name}: M34 must be bottom pointed apex")
                self.assertEqual(min(ys, key=ys.get), "M12", f"{name}: M12 must be top pointed apex")

                res = draw_from_ir(
                    ir,
                    Path(tmp) / f"{name}.cdxml",
                    intent={"style_pack": "thesis_clean"},
                    emit_svg=False,
                    emit_png=False,
                )
                dt = time.perf_counter() - t0
                self.assertLess(dt, 2.0, f"{name} took {dt:.2f}s (expected < 2.0s)")
                _assert_clean_gates(self, res, name)

    # ------------------------------------------------------------------
    # 2. 4H3 / 3H4 oxocarbenium C3-OBn equatorial LEFT + Kdo/Neu5Ac/ABz/Carboxamide chairs
    # ------------------------------------------------------------------
    def test_02_oxocarbenium_4h3_3h4_and_ulosonic_carboxamide_chairs(self) -> None:
        pyr = PyranoseChairPlugin()
        # (a) D-Glc 4H3 oxocarbenium (tetra-OBn): C3-OBn must point cleanly LEFT (NOT axial straight down +90 deg)
        smi_4h3 = "c1ccc(COC[C@H]2[O+]=C[C@H](OCc3ccccc3)[C@@H](OCc3ccccc3)[C@@H]2OCc2ccccc2)cc1"
        ir_4h3 = ir_from_smiles(smi_4h3)
        ms_4h3 = pyr.match(ir_4h3)
        self.assertEqual(len(ms_4h3), 1)
        self.assertEqual(ms_4h3[0].params.get("conformer"), "4H3")
        lk_4h3 = pyr.layout_2d(ir_4h3, ms_4h3[0], 25.2, {})
        c3_id = ms_4h3[0].atom_map["C3"]
        c3_sites = [s for s in lk_4h3.exocyclic_sites if s.core_atom_id == c3_id]
        self.assertEqual(len(c3_sites), 1)
        vx3, vy3 = c3_sites[0].dir_vec
        self.assertLess(vx3, -0.85, f"4H3 C3-OBn must point equatorial LEFT, got dir=({vx3:.2f}, {vy3:.2f})")
        self.assertLess(abs(vy3), 0.35, f"4H3 C3-OBn must NOT point axial down, got dir=({vx3:.2f}, {vy3:.2f})")

        # (b) Mirror L-Glc 3H4 oxocarbenium: C4 equatorial LEFT (-172 deg)
        smi_3h4 = "c1ccc(COC[C@@H]2[O+]=C[C@@H](OCc3ccccc3)[C@H](OCc3ccccc3)[C@H]2OCc2ccccc2)cc1"
        ir_3h4 = ir_from_smiles(smi_3h4)
        ms_3h4 = pyr.match(ir_3h4)
        self.assertEqual(len(ms_3h4), 1)
        self.assertEqual(ms_3h4[0].params.get("conformer"), "3H4")

        # (c) Full G1+G2 checks across 4H3, 3H4, Kdo, Neu5Ac, Neu5Ac-ABz, Kdo-ABz, beta-Glycosyl Carboxamide
        chair_cases = {
            "dglc_4h3": (smi_4h3, "4H3"),
            "lglc_3h4": (smi_3h4, "3H4"),
            "kdo_free": ("O=C(O)[C@]1(O)C[C@@H](O)[C@@H](O)[C@@H]([C@H](O)CO)O1", "4C1"),
            "neu5ac_free": ("CC(=O)N[C@@H]1[C@@H](O)C[C@@](O)(C(=O)O)O[C@H]1[C@@H](O)[C@H](O)CO", "1C4"),
            "neu5ac_abz": (
                "CC(=O)N[C@@H]1[C@@H](OC(C)=O)C[C@@](OC(=O)c2ccccc2C#CC2CC2)(C(=O)OC)O[C@H]1[C@@H](OC(C)=O)[C@H](OC(C)=O)COC(C)=O",
                "1C4",
            ),
            "kdo_abz": (
                "COC(=O)[C@]1(OC(=O)c2ccccc2C#CC2CC2)C[C@@H](OC(C)=O)[C@@H](OC(C)=O)[C@@H]([C@H](OC(C)=O)COC(C)=O)O1",
                "4C1",
            ),
            "beta_glc_carboxamide": (
                "CN(c1ccccc1Br)C(=O)[C@@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1",
                "4C1",
            ),
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, (smi, exp_conf) in chair_cases.items():
                ir = ir_from_smiles(smi)
                ms = pyr.match(ir)
                self.assertEqual(len(ms), 1, f"{name}: expected 1 pyranose match")
                self.assertEqual(ms[0].params.get("conformer"), exp_conf, f"{name}: conformer mismatch")
                res = draw_from_ir(
                    ir,
                    Path(tmp) / f"{name}.cdxml",
                    intent={"style_pack": "thesis_clean"},
                    emit_svg=False,
                    emit_png=False,
                )
                _assert_clean_gates(self, res, name)

    # ------------------------------------------------------------------
    # 3. 3 deg Anomeric Radical alpha-face dot placement & no opaque "C" label
    # ------------------------------------------------------------------
    def test_03_anomeric_radical_alpha_face_dot_and_no_opaque_c(self) -> None:
        smi = "FC(F)(F)C[C]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1"
        ir = ir_from_smiles(smi)
        pyr = PyranoseChairPlugin()
        ms = pyr.match(ir)
        self.assertEqual(len(ms), 1)
        self.assertEqual(ms[0].params.get("conformer"), "4C1")
        c1_id = ms[0].atom_map["C1"]
        lk = pyr.layout_2d(ir, ms[0], 25.2, {})
        c1_sites = [s for s in lk.exocyclic_sites if s.core_atom_id == c1_id]
        self.assertEqual(len(c1_sites), 1)
        # Kinetic anomeric effect: -CH2CF3 sits equatorial UP-RIGHT (beta-face), leaving alpha-axial open
        self.assertTrue(c1_sites[0].is_up)
        self.assertGreater(c1_sites[0].dir_vec[0], 0.5)
        self.assertLess(c1_sites[0].dir_vec[1], 0.0)

        scene = assemble_scene([ir], DisplayIntent.from_dict({"style_pack": "thesis_clean"}))
        vdoc = scene_to_vector_doc(scene)
        rad_nd = scene.molecules[0].nodes[c1_id]
        # No opaque "C" text label rendered over C1 radical vertex
        c_texts = [
            it for it in vdoc.items
            if isinstance(it, VText) and "".join(r.text for ln in it.lines for r in ln).strip() == "C"
        ]
        self.assertEqual(c_texts, [], f"Radical carbon C1 must not emit an opaque 'C' label, got {c_texts}")
        # Crisp single radical dot placed on the alpha-axial bottom face (below C1)
        dots = [it for it in vdoc.items if isinstance(it, VDot)]
        self.assertEqual(len(dots), 1, f"Expected exactly 1 crisp radical dot, got {dots}")
        # Verify Gate 1 + Gate 2 pass cleanly
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "rad.cdxml"
            res = draw_from_ir(ir, p, intent={"style_pack": "thesis_clean"}, emit_svg=True, emit_png=False)
            _assert_clean_gates(self, res, "anomeric_radical")
            # Dot sits below C1 in CDXML coordinates
            root = ET.fromstring(p.read_text(encoding="utf-8"))
            rad_n = next(n for n in root.iter("n") if n.attrib.get("Radical"))
            c1_x, c1_y = (float(v) for v in rad_n.attrib["p"].split())
            elec_g = [g for g in root.iter("graphic") if g.attrib.get("SymbolType") == "Electron"]
            self.assertEqual(len(elec_g), 1)
            ex, ey = (float(v) for v in elec_g[0].attrib["BoundingBox"].split()[:2])
            self.assertGreater(ey, c1_y + 3.0, f"Radical dot y={ey:.1f} must sit below C1 y={c1_y:.1f}")
            self.assertLess(abs(ex - c1_x), 8.0, f"Radical dot x={ex:.1f} must align axially below C1 x={c1_x:.1f}")

    # ------------------------------------------------------------------
    # 4. Compact 1,2-O-Isopropylidene D-Galp geometry (Ck12 drop <= 0.35 BL)
    # ------------------------------------------------------------------
    def test_04_compact_12_isopropylidene_galp_geometry(self) -> None:
        smi = "CC1(C)O[C@H]2[C@@H](O1)[C@@H](CO)O[C@@H]1OC(C)(C)O[C@@H]12"
        ir = ir_from_smiles(smi)
        pyr = PyranoseChairPlugin()
        ms = pyr.match(ir)
        self.assertEqual(len(ms), 1)
        self.assertEqual(ms[0].params.get("conformer"), "4C1")
        bl = 25.2
        lk = pyr.layout_2d(ir, ms[0], bl, {})
        ring_ids = set(ms[0].atom_map.values())
        c1, c2 = ms[0].atom_map["C1"], ms[0].atom_map["C2"]
        o1 = next(nb for nb in ir.neighbor_ids(c1) if nb not in ring_ids and ir.atom_by_id(nb).element == "O")
        o2 = next(nb for nb in ir.neighbor_ids(c2) if nb not in ring_ids and ir.atom_by_id(nb).element == "O")
        ck12 = next(iter((set(ir.neighbor_ids(o1)) & set(ir.neighbor_ids(o2))) - ring_ids))
        drop_bl = (lk.coords[ck12][1] - lk.coords[o1][1]) / bl
        self.assertLessEqual(drop_bl, 0.35, f"1,2-ketal Ck12 drop below O1 was {drop_bl:.3f} BL (expected <= 0.35 BL)")
        self.assertGreater(drop_bl, 0.05, f"1,2-ketal Ck12 should sit slightly below O1, got {drop_bl:.3f} BL")

        with tempfile.TemporaryDirectory() as tmp:
            res = draw_from_ir(ir, Path(tmp) / "galp_diiso.cdxml", intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
            _assert_clean_gates(self, res, "galp_diiso")

    # ------------------------------------------------------------------
    # 5. Decoyinine outward C4=CH2, Haworth quat C1 symmetry & C2/C3-OBn spacing, [3.3.0] O2/O3 clearance
    # ------------------------------------------------------------------
    def test_05_decoyinine_haworth_hemiketal_and_envelope330(self) -> None:
        fur = FuranoseHaworthPlugin()
        bl = 25.2

        # (a) Decoyinine: C4=CH2 strictly outside furanose polygon
        smi_dec = "C=C1O[C@@](CO)(n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1O"
        ir_dec = ir_from_smiles(smi_dec)
        ms_dec = fur.match(ir_dec)
        self.assertEqual(len(ms_dec), 1)
        lk_dec = fur.layout_2d(ir_dec, ms_dec[0], bl, {})
        ring_ord = [ms_dec[0].atom_map[r] for r in ("O4", "C1", "C2", "C3", "C4")]
        poly_dec = [lk_dec.coords[aid] for aid in ring_ord]
        c4_id = ms_dec[0].atom_map["C4"]
        ch2_id = next(nb for nb in ir_dec.neighbor_ids(c4_id) if nb not in set(ring_ord))
        inside_dec, _ = _point_in_polygon_with_margin(lk_dec.coords[ch2_id], poly_dec)
        self.assertFalse(inside_dec, "Decoyinine C4=CH2 must point strictly outside the furanose ring")
        self.assertLess(lk_dec.coords[ch2_id][0], lk_dec.coords[c4_id][0] - 0.5 * bl)

        # (b) 1-C-Aryl Hemiketal on 2,3,5-tri-OBn Ribf: strictly vertical -90/+90 deg C1 & spaced C3-BnO / C2-BnO
        smi_hemi = "O[C@@]1(c2ccccc2)O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H]1OCc1ccccc1"
        ir_hemi = ir_from_smiles(smi_hemi)
        ms_hemi = fur.match(ir_hemi)
        self.assertEqual(len(ms_hemi), 1)
        lk_hemi = fur.layout_2d(ir_hemi, ms_hemi[0], bl, {})
        c1_h, c2_h, c3_h = ms_hemi[0].atom_map["C1"], ms_hemi[0].atom_map["C2"], ms_hemi[0].atom_map["C3"]
        c1_angs = sorted(
            round(math.degrees(math.atan2(s.dir_vec[1], s.dir_vec[0])), 1)
            for s in lk_hemi.exocyclic_sites if s.core_atom_id == c1_h
        )
        self.assertEqual(len(c1_angs), 2)
        self.assertAlmostEqual(c1_angs[0], -90.0, delta=1.0)
        self.assertAlmostEqual(c1_angs[1], +90.0, delta=1.0)
        rset_h = set(ms_hemi[0].atom_map.values())
        o2_h = next(nb for nb in ir_hemi.neighbor_ids(c2_h) if nb not in rset_h)
        o3_h = next(nb for nb in ir_hemi.neighbor_ids(c3_h) if nb not in rset_h)
        # v0.5.4: C2/C3 single-substituent Haworth shafts are strictly vertical (+/-90 deg),
        # while semantic label_just_hints orient C2-BnO & C3-BnO leftward to clear C1-down OH cleanly.
        self.assertAlmostEqual(lk_hemi.coords[o2_h][0], lk_hemi.coords[c2_h][0], delta=1e-3)
        self.assertAlmostEqual(lk_hemi.coords[o3_h][0], lk_hemi.coords[c3_h][0], delta=1e-3)
        hints_h = lk_hemi.meta.get("label_just_hints", {})
        self.assertEqual(hints_h.get(o2_h), "Right")
        self.assertEqual(hints_h.get(o3_h), "Right")

        # (c) [3.3.0] bicyclic 2,3-O-isopropylidene D-Manf oxocarbenium envelope_330: O2/O3 clear of O4+
        smi_330 = "CC1(C)O[C@@H]2[C@H](O1)C=[O+][C@@H]2[C@H]1COC(C)(C)O1"
        ir_330 = ir_from_smiles(smi_330)
        ms_330 = fur.match(ir_330)
        self.assertEqual(len(ms_330), 1)
        lk_330 = fur.layout_2d(ir_330, ms_330[0], bl, {"view": "envelope_330"})
        rset_330 = set(ms_330[0].atom_map.values())
        o4_p = lk_330.coords[ms_330[0].atom_map["O4"]]
        o2_330 = next(nb for nb in ir_330.neighbor_ids(ms_330[0].atom_map["C2"]) if nb not in rset_330)
        o3_330 = next(nb for nb in ir_330.neighbor_ids(ms_330[0].atom_map["C3"]) if nb not in rset_330)
        d_o2_o4 = math.hypot(lk_330.coords[o2_330][0] - o4_p[0], lk_330.coords[o2_330][1] - o4_p[1]) / bl
        d_o3_o4 = math.hypot(lk_330.coords[o3_330][0] - o4_p[0], lk_330.coords[o3_330][1] - o4_p[1]) / bl
        self.assertGreaterEqual(d_o2_o4, 0.85, f"O2-O4+ separation too small: {d_o2_o4:.3f} BL")
        self.assertGreaterEqual(d_o3_o4, 0.85, f"O3-O4+ separation too small: {d_o3_o4:.3f} BL")

        with tempfile.TemporaryDirectory() as tmp:
            for name, ir_c, itn in [
                ("decoyinine", ir_dec, {"style_pack": "thesis_clean"}),
                ("ribf_hemiketal", ir_hemi, {"style_pack": "thesis_clean"}),
                ("manf_330", ir_330, {"style_pack": "thesis_clean", "orientations": {"fur_1": {"view": "envelope_330"}}}),
            ]:
                res = draw_from_ir(ir_c, Path(tmp) / f"{name}.cdxml", intent=itn, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name)

    # ------------------------------------------------------------------
    # 6. Gate 2 checks: exocyclic_inside_ring (hard ERROR) & upside_down_pyranose_chair (soft WARNING)
    # ------------------------------------------------------------------
    def test_06_gate2_hard_rejections_inside_ring_and_upside_down_chair(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            # (a) Exocyclic C=CH2 pointing strictly inside a 5-membered furanose ring
            p_in = Path(tmp) / "bad_inside_ring.cdxml"
            p_in.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="25.20" LabelSize="12.0">
  <page id="1" Width="300" Height="200">
    <fragment id="2">
      <n id="10" p="150.0 80.0" Element="8"/>
      <n id="11" p="180.0 100.0"/>
      <n id="12" p="168.0 132.0"/>
      <n id="13" p="132.0 132.0"/>
      <n id="14" p="120.0 100.0"/>
      <n id="15" p="144.0 106.0"/>
      <b id="20" B="10" E="11"/>
      <b id="21" B="11" E="12"/>
      <b id="22" B="12" E="13"/>
      <b id="23" B="13" E="14"/>
      <b id="24" B="14" E="10"/>
      <b id="25" B="14" E="15" Order="2"/>
    </fragment>
  </page>
</CDXML>
""",
                encoding="utf-8",
            )
            g2_in = run_geometry_gate(p_in)
            self.assertFalse(g2_in["ok"], "exocyclic_inside_ring must fail Gate 2")
            self.assertTrue(
                any(e["code"] == "exocyclic_inside_ring" for e in g2_in["errors"]),
                f"Expected exocyclic_inside_ring error, got {g2_in['errors']}",
            )

            # (b) 180-deg upside-down pyranose chair (O5 in lower half, y_O5 > y_center + 0.12 BL)
            ir_glc = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
            p_up = Path(tmp) / "upright_glc.cdxml"
            res_up = draw_from_ir(ir_glc, p_up, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
            _assert_clean_gates(self, res_up, "upright_glc")

            # Rotate all coordinates 180 deg around page center -> upside-down chair!
            root = ET.fromstring(p_up.read_text(encoding="utf-8"))
            all_pts = [tuple(float(v) for v in n.attrib["p"].split()) for n in root.iter("n") if "p" in n.attrib]
            cx = 0.5 * (min(p[0] for p in all_pts) + max(p[0] for p in all_pts))
            cy = 0.5 * (min(p[1] for p in all_pts) + max(p[1] for p in all_pts))
            for n in root.iter("n"):
                if "p" in n.attrib:
                    x, y = (float(v) for v in n.attrib["p"].split())
                    n.attrib["p"] = f"{2.0 * cx - x:.2f} {2.0 * cy - y:.2f}"
            p_inv = Path(tmp) / "upside_down_glc.cdxml"
            p_inv.write_text(ET.tostring(root, encoding="unicode"), encoding="utf-8")
            g2_inv = run_geometry_gate(p_inv)
            self.assertFalse(
                any(e["code"] == "upside_down_pyranose_chair" for e in g2_inv["errors"]),
                f"upside_down_pyranose_chair must be a soft warning, not a hard error: {g2_inv['errors']}",
            )
            self.assertTrue(
                any(w["code"] == "upside_down_pyranose_chair" for w in g2_inv["warnings"]),
                f"Expected upside_down_pyranose_chair warning, got {g2_inv['warnings']}",
            )

    # ------------------------------------------------------------------
    # 7. Native symmetric anhydride (R-C(=O))2O curved parentheses & roundtrip
    # ------------------------------------------------------------------
    def test_07_symmetric_anhydride_curved_parentheses_and_roundtrip(self) -> None:
        anh_cases = {
            "MNBA": "Cc1cccc([N+](=O)[O-])c1C(=O)OC(=O)c1c(C)cccc1[N+](=O)[O-]",
            "Bz2O": "O=C(OC(=O)c1ccccc1)c1ccccc1",
            "Boc2O": "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in anh_cases.items():
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(
                    ir_from_smiles(smi),
                    p,
                    intent={"style_pack": "thesis_clean"},
                    emit_svg=True,
                    emit_png=False,
                )
                _assert_clean_gates(self, res, name)

                cdx_txt = p.read_text(encoding="utf-8")
                root = ET.fromstring(cdx_txt)
                round_brs = [
                    g for g in root.iter("graphic")
                    if g.attrib.get("GraphicType") == "Bracket" and g.attrib.get("BracketType") == "Round"
                ]
                self.assertEqual(len(round_brs), 2, f"{name}: expected 2 Round brackets, got {len(round_brs)}")
                # Bridging O has NumHydrogens="0" and lies outside the right parenthesis
                nh0_os = [
                    n for n in root.iter("n")
                    if n.attrib.get("Element") == "8" and n.attrib.get("NumHydrogens") == "0"
                ]
                self.assertEqual(len(nh0_os), 1, f"{name}: expected bridging O with NumHydrogens='0'")
                br_xs = [float(g.attrib["BoundingBox"].split()[0]) for g in round_brs]
                o_x = float(nh0_os[0].attrib["p"].split()[0])
                self.assertGreater(o_x, max(br_xs), f"{name}: bridging O must sit outside right ')'")
                # SVG uses smooth cubic/quadratic Bezier curves for parentheses
                svg_txt = Path(res["svg"]).read_text(encoding="utf-8")
                self.assertRegex(svg_txt, r'<path d="M [^"]+ [CQ] [^"]+"', f"{name}: expected SVG Bezier curve")
                # Standalone verify_file() roundtrip recovers full symmetric anhydride InChIKey!
                vf = verify_file(p, expected_smiles=smi)
                self.assertTrue(vf["ok"], f"{name}: standalone verify_file() failed: {vf}")
                self.assertTrue(vf["gate1"]["ok"], f"{name}: standalone verify_file() Gate 1 failed: {vf['gate1']}")
                if name == "MNBA":
                    self.assertIn("NO2", _superatom_labels(p))

            # Opt-out expands MNBA cleanly (0 Round brackets)
            p_exp = Path(tmp) / "mnba_expanded.cdxml"
            res_exp = draw_from_ir(
                ir_from_smiles(anh_cases["MNBA"]),
                p_exp,
                intent={"style_pack": "thesis_clean", "abbreviate": {"collapse_symmetric_anhydrides": False}},
                emit_svg=False,
                emit_png=False,
            )
            _assert_clean_gates(self, res_exp, "mnba_expanded")
            root_exp = ET.fromstring(p_exp.read_text(encoding="utf-8"))
            self.assertEqual(
                [g for g in root_exp.iter("graphic") if g.attrib.get("BracketType") == "Round"],
                [],
            )

            # Small Ac2O and cyclic phthalic anhydride must stay untouched (0 Round brackets)
            for name, smi in [
                ("Ac2O", "CC(=O)OC(=O)C"),
                ("phthalic_anhydride", "O=C1OC(=O)c2ccccc12"),
            ]:
                p_nt = Path(tmp) / f"{name}.cdxml"
                res_nt = draw_from_ir(ir_from_smiles(smi), p_nt, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res_nt, name)
                root_nt = ET.fromstring(p_nt.read_text(encoding="utf-8"))
                self.assertEqual(
                    [g for g in root_nt.iter("graphic") if g.attrib.get("BracketType") == "Round"],
                    [],
                    f"{name} should not emit Round parentheses",
                )

    # ------------------------------------------------------------------
    # 8. Multi-hop superatoms (81 abbrs) & upright (1->6) / (S)-CHF disaccharides
    # ------------------------------------------------------------------
    def test_08_multihop_superatoms_and_upright_disaccharides(self) -> None:
        reg = AbbreviationRegistry(load_packs(include_user_packs=False))
        self.assertEqual(len(reg.entries), 81)
        for req in ("CCl3", "N2", "NO2", "CF3", "NHBoc", "Ph"):
            self.assertIsNotNone(reg.get(req), f"Missing built-in abbreviation {req}")

        superatom_cases = {
            "tcai": ("N=C(O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1)C(Cl)(Cl)Cl", {"CCl3", "BnO"}),
            "ptfai": (r"FC(F)(F)/C(=N\c1ccccc1)O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1", {"CF3", "Ph", "BnO"}),
            "n6_boc_adenine": ("CC(C)(C)OC(=O)Nc1ncnc2[nH]cnc12", {"NHBoc"}),
            "glycosyl_diazo": ("CCOC(=O)C(=[N+]=[N-])[C@@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc1ccccc1", {"N2", "CO2Et", "BnO"}),
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, (smi, exp_lbls) in superatom_cases.items():
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir_from_smiles(smi), p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name)
                found = set(_superatom_labels(p))
                self.assertTrue(exp_lbls.issubset(found), f"{name}: expected {exp_lbls} in {found}")

            # Upright disaccharides: (1->6) Manf-Galp & (S)-CHF linked disaccharides
            disac_cases = {
                "manf_1_6_galp": "CC1(C)O[C@@H]2[C@H](O1)[C@@](CC(F)(F)F)(OC[C@H]1O[C@@H]3OC(C)(C)O[C@@H]3[C@@H]3OC(C)(C)O[C@H]13)O[C@@H]2[C@H]1COC(C)(C)O1",
                "gal_1_4_schf_glc": "CO[C@@H]1O[C@H](CO)[C@@H]([C@H](F)[C@@H]2O[C@H](CO)[C@H](O)[C@@H](O)[C@H]2O)[C@H](O)[C@H]1O",
                "schf_gm3": "CC(=O)N[C@@H]1[C@@H](O)C[C@@]([C@H](F)[C@@H]2[C@H](O)[C@@H](CO)O[C@@H](OC)[C@H]2O)(C(=O)O)O[C@H]1[C@@H](O)[C@H](O)CO",
            }
            pyr = PyranoseChairPlugin()
            for name, smi in disac_cases.items():
                ir = ir_from_smiles(smi)
                p = Path(tmp) / f"{name}.cdxml"
                res = draw_from_ir(ir, p, intent={"style_pack": "thesis_clean"}, emit_svg=False, emit_png=False)
                _assert_clean_gates(self, res, name)
                # Confirm every pyranose chair in the assembled molecule is strictly upright (y_O5 < y_center)
                mol_asm = assemble_molecule(ir, DisplayIntent.from_dict({"style_pack": "thesis_clean"}))
                pms = pyr.match(ir)
                self.assertGreaterEqual(len(pms), 1)
                for pm in pms:
                    rids = [pm.atom_map[r] for r in ("O5", "C1", "C2", "C3", "C4", "C5")]
                    yc = sum(mol_asm.nodes[aid]["y"] for aid in rids) / 6.0
                    y_o5 = mol_asm.nodes[pm.atom_map["O5"]]["y"]
                    self.assertLess(y_o5, yc, f"{name}: pyranose chair O5 must sit in upper half (upright)")

    # ------------------------------------------------------------------
    # 9. Three-line table default centering, col_align/column_aligns headers,
    #    & failed-reaction X portable line strokes + >= 9.0 pt clearance above X
    # ------------------------------------------------------------------
    def test_09_three_line_table_alignment_and_failed_cross_clearance(self) -> None:
        base_items = [
            {"smiles": "O=C(O)c1ccccc1"},
            {"smiles": "CCOC(=O)c1ccccc1"},
        ]
        # (a) Default centering on ALL columns (headers + body cells)
        scene_def = assemble_scene(
            [ir_from_smiles(it["smiles"]) for it in base_items],
            DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "scene": {
                    "kind": "condition_optimization",
                    "connectors": [{"kind": "arrow", "reagent": "MNBA, EtOH", "condition": "DMAP, rt"}],
                    "optimization_table": {
                        "table_style": "three_line",
                        "columns": ["Entry", "Conditions", "Yield"],
                        "rows": [
                            ["1", "Bz2O, Et3N, CH2Cl2", "44%"],
                            ["2", "MNBA, DMAP, CH2Cl2", "96%"],
                        ],
                        "highlight_yield_rows": [2],
                    },
                },
            }),
        )
        tbl_texts = {"Entry", "Conditions", "Yield", "1", "2", "Bz2O, Et3N, CH2Cl2", "MNBA, DMAP, CH2Cl2", "44%", "96%"}
        tbl_caps = [c for c in scene_def.captions if c["text"] in tbl_texts]
        self.assertEqual(len(tbl_caps), len(tbl_texts))
        for cap in tbl_caps:
            self.assertEqual(cap.get("justification"), "Center", f"Default 3-line cell {cap['text']!r} must be Center")

        # (b) Headers & body cells honor both col_align and column_aligns alias
        for key_name in ("col_align", "column_aligns"):
            sc_al = assemble_scene(
                [ir_from_smiles(it["smiles"]) for it in base_items],
                DisplayIntent.from_dict({
                    "style_pack": "thesis_clean",
                    "scene": {
                        "kind": "condition_optimization",
                        "connectors": [{"kind": "arrow", "reagent": "MNBA, EtOH", "condition": "DMAP, rt"}],
                        "optimization_table": {
                            "table_style": "three_line",
                            "columns": ["Entry", "Conditions", "Yield"],
                            "rows": [["1", "MNBA, DMAP", "96%"]],
                            key_name: ["center", "left", "right"],
                        },
                    },
                }),
            )
            by_txt = {c["text"]: c.get("justification") for c in sc_al.captions}
            self.assertEqual(by_txt["Entry"], "Center", f"{key_name}: Entry header")
            self.assertEqual(by_txt["Conditions"], "Left", f"{key_name}: Conditions header")
            self.assertEqual(by_txt["Yield"], "Right", f"{key_name}: Yield header")
            self.assertEqual(by_txt["MNBA, DMAP"], "Left", f"{key_name}: body cell")
            self.assertEqual(by_txt["96%"], "Right", f"{key_name}: body yield")

        # (c) Failed-reaction arrow: portable X line strokes + >= 9.0 pt clearance above X for "+ H2O"
        rec_fail = {
            "style_pack": "thesis_clean",
            "items": [
                {"smiles": "O=C(Oc1ccccc1)c1ccccc1"},
                {"smiles": "O=C(O)c1ccccc1"},
            ],
            "scene": {
                "kind": "reaction",
                "arrows": [{"failed": True, "reagent": "+ H2O", "condition": "THF, rt, 24 h", "length_bl": 3.2}],
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            p_fail = Path(tmp) / "failed_cross.cdxml"
            res_f = render_recipe(rec_fail, out_cdxml=p_fail, emit_svg=True, emit_png=False)
            _assert_clean_gates(self, res_f, "failed_cross")

            # Verify portable crossed line strokes emitted in CDXML (<graphic GraphicType="Line">)
            root_f = ET.fromstring(p_fail.read_text(encoding="utf-8"))
            line_gs = [g for g in root_f.iter("graphic") if g.attrib.get("GraphicType") == "Line"]
            self.assertGreaterEqual(len(line_gs), 2, "Failed reaction arrow must emit 2 portable X line strokes")
            # Cross stroke bounding box y_top
            cross_ys = []
            for lg in line_gs:
                coords_lg = [float(v) for v in lg.attrib["BoundingBox"].split()]
                cross_ys.extend([coords_lg[1], coords_lg[3]])
            cross_y_top = min(cross_ys) - 0.85  # half stroke width

            # Locate "+ H2O" caption bottom and assert >= 9.0 pt clearance above X top
            h2o_t = next(
                t for t in root_f.iter("t")
                if "H2O" in "".join(s.text or "" for s in t.findall("s"))
            )
            hx, hy = (float(v) for v in h2o_t.attrib["p"].split())
            style = load_packs(include_user_packs=False).styles["thesis_clean"]
            lsz = float(style.get("label_size", 12.0))
            spans_h2o = parse_rich_text("+ H2O", default_size=lsz, style=style)
            _, _, _, cy1 = estimate_spans_bbox(spans_h2o, hx, hy, "Center", lsz)
            gap_pt = cross_y_top - cy1
            self.assertGreaterEqual(gap_pt, 9.0, f"'+ H2O' clearance above X cross was {gap_pt:.2f} pt (expected >= 9.0 pt)")

            # Roundtrip cdxml_to_vector_doc preserves portable X VLine strokes
            vdoc_f = cdxml_to_vector_doc(p_fail)
            diag_lines = [
                it for it in vdoc_f.items
                if isinstance(it, VLine) and abs(it.x2 - it.x1) > 4.0 and abs(it.y2 - it.y1) > 4.0
            ]
            self.assertGreaterEqual(len(diag_lines), 2, "cdxml_to_vector_doc must preserve portable diagonal X strokes")


if __name__ == "__main__":
    unittest.main(verbosity=2)
