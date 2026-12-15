"""Comprehensive regression suite for ChemSmith v0.6.0 top-journal primitives, 3D packs & CDX protocol."""

from __future__ import annotations

import math
import struct
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from PIL import Image

from chemsmith.io.normalizer import cdx_bytes_to_cdxml_text, cdxml_text_to_cdx_bytes
from chemsmith.render.preview import render_preview
from chemsmith.workbench import Canvas, Mol, run_workbench_ops
from chemsmith.workbench.ops import get_workbench_catalog


class TestV060TopJournalPrimitives(unittest.TestCase):
    """Verify Stage 1-3 v0.6.0 capabilities across CDXML, binary CDX, PNG, SVG, JSON & ops."""

    def test_stage1_cjk_divider_arrows_image_and_sugar_presets(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            # Create a tiny valid raster image for Canvas.image
            img_path = tmp_dir / "sample_plot.png"
            Image.new("RGB", (48, 32), (37, 99, 235)).save(img_path)

            cv = Canvas(bond_length=24.0, use_local_prefs=False)
            t_cjk = cv.text("条件筛选（收率 92%）", at=(40.0, 30.0), size=12.0, bold=True)
            m_rha = Mol.stamp("rha_23_acetonide_stol")
            m_rha.tint_skeleton("#1E3A8A")
            h_rha = cv.place(m_rha, at=(80.0, 120.0))

            m_ster = Mol.stamp("CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C")
            h_ster = cv.place(m_ster, right_of=h_rha, gap=55.0)

            cv.divider(y=200.0, x0=20.0, x1=360.0, label="反应路径对比", pill=True)
            cv.arrow((40.0, 240.0), (130.0, 240.0), style="wavy", above="hν (450 nm)")
            cv.arrow((150.0, 240.0), (240.0, 240.0), style="double_slash", above="N.R.")
            cv.arrow((260.0, 240.0), (350.0, 240.0), style="triple", above="3 steps")
            cv.image(img_path, at=(380.0, 210.0), width=64.0, caption="Inset")

            # Verify explicit C4-H and C5-H in diacetone alpha-D-Manf stay full 1.00 * BL
            m_manf = Mol.stamp("CC1(C)O[C@@H]2[C@H](O1)[C@H](O)O[C@@H]2[C@H]3OC(C)(C)OC3")
            h_lens = []
            for b in m_manf._bonds:
                na, nb = m_manf._nodes[b["b"]], m_manf._nodes[b["e"]]
                if na.get("element") == 1 or nb.get("element") == 1:
                    h_lens.append(math.hypot(na["x"] - nb["x"], na["y"] - nb["y"]))
            self.assertTrue(h_lens, "Expected explicit H stereo bonds on diacetone Manf")
            for hl in h_lens:
                self.assertAlmostEqual(hl / m_manf.bond_length, 1.0, places=2)

            out_cdxml = tmp_dir / "stage1.cdxml"
            res = cv.save(out_cdxml, emit_cdx=True, emit_png=True, emit_svg=True, emit_doc=True, width_px=1200)
            self.assertTrue(res["cdxml"] and Path(res["cdxml"]).exists())
            self.assertTrue(res["png"] and Path(res["png"]).exists())
            self.assertTrue(res["svg"] and Path(res["svg"]).exists())
            xml_txt = out_cdxml.read_text(encoding="utf-8")
            self.assertIn("GB2312", xml_txt)
            self.assertTrue(t_cjk.id and h_ster.id)

            # Verify .csmith.json round-trip
            doc_path = Path(res["doc"])
            cv_rt = Canvas.from_doc(doc_path)
            self.assertGreaterEqual(len(cv_rt._items), len(cv._items))

    def test_stage2_highlights_caps_brackets_cycles_table_box_and_alpha(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            cv = Canvas(bond_length=24.0, use_local_prefs=False)

            m = Mol.stamp("c1ccccc1O")
            sites = list(m._nodes.keys())
            m.highlight([sites[0]], mode="halo", color="#FDE68A")
            m.highlight([sites[1]], mode="ring", color="#2563EB")
            m.cap(sites[-1], shape="sphere", color="#EF4444", label="Resin")
            m.repeat_bracket([sites[0], sites[2]], subscript="n", style="round")
            h_m = cv.place(m, at=(80.0, 90.0))

            cv.arrow((150.0, 90.0), (270.0, 90.0), above="Cat.", badge="1", badge_fill="#1D4ED8")

            # Dual catalytic cycles (tangent SET bridge)
            c_left = {"nodes": [Mol.stamp("c1ccccc1"), Mol.stamp("c1ccccc1Br"), Mol.stamp("c1ccccc1O")], "radius": 68.0}
            c_right = {"nodes": [Mol.stamp("CCO"), Mol.stamp("CC=O"), Mol.stamp("CC(=O)O")], "radius": 68.0}
            dual = cv.dual_cycle(c_left, c_right, mode="tangent", center=(240.0, 280.0), gap=64.0)
            self.assertTrue(hasattr(dual, "left_cycle") and hasattr(dual, "right_cycle"))

            # Rich table with section header, embedded Mol, and heatmap cell
            tbl = cv.table(
                headers=["Entry", "Substrate", "Yield"],
                rows=[
                    {"section": "Scope Summary"},
                    ["1", {"mol": Mol.stamp("c1ccccc1Cl"), "label": "1a"}, {"text": "94%", "bg": "#DCFCE7"}],
                ],
                at=(440.0, 50.0),
            )
            cv.box(
                [h_m, tbl],
                padding=14.0,
                fill="#EFF6FF",
                fill_opacity=0.35,
                border="#3B82F6",
                header_bar="Stage 2 Summary Card",
                header_bg="#1E3A8A",
            )

            # Verify RGBA semi-transparent oval actually composites with underlying color (not solid opaque!)
            cv_alpha = Canvas(bond_length=24.0, use_local_prefs=False)
            cv_alpha.box(bounds=(10.0, 10.0, 90.0, 90.0), fill="#000000", border=None)
            cv_alpha.box(bounds=(25.0, 25.0, 75.0, 75.0), fill="#FFFFFF", fill_opacity=0.45, border=None, shape="oval", layer="foreground")
            alpha_cdxml = tmp_dir / "alpha.cdxml"
            cv_alpha.save(alpha_cdxml, emit_cdx=False, emit_png=True, width_px=400)
            im = Image.open(alpha_cdxml.with_suffix(".png")).convert("RGB")
            mid_px = im.getpixel((im.width // 2, im.height // 2))
            # True 45% white over black yields mid-gray (~115), never pure white (255) or pure black (0)
            self.assertGreater(mid_px[0], 40)
            self.assertLess(mid_px[0], 210)

            out_cdxml = tmp_dir / "stage2.cdxml"
            res = cv.save(out_cdxml, emit_cdx=True, emit_png=True, emit_svg=True, width_px=1200)
            self.assertTrue(Path(res["cdx"]).exists())
            self.assertTrue(Path(res["png"]).exists())

    def test_stage3_noe_short_long_native_3n_curve_and_binary_cdx_protocol(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            cv = Canvas(bond_length=25.2, use_local_prefs=False)
            for idx, (chord, dashed) in enumerate([(14.0, False), (16.0, False), (24.0, True), (42.0, False)]):
                cx = 60.0 + idx * 90.0
                cv.noe_arc((cx - 0.5 * chord, 70.0), (cx + 0.5 * chord, 70.0), color="#000000", dashed=dashed, double_headed=True)

            out_cdxml = tmp_dir / "noe.cdxml"
            cv.save(out_cdxml, emit_cdx=True, emit_png=True, emit_svg=True, width_px=1200)
            xml_orig = out_cdxml.read_text(encoding="utf-8")
            cdx_bytes = out_cdxml.with_suffix(".cdx").read_bytes()

            # Verify binary CDX uses native 0x8008 (Curve), 0x0A23 (CurvePoints), 0x0A37 (FillType), 0x0A39 (Closed)
            self.assertIn(struct.pack("<H", 0x8008), cdx_bytes)
            self.assertIn(struct.pack("<H", 0x0A23), cdx_bytes)
            self.assertIn(struct.pack("<H", 0x0A37), cdx_bytes)
            self.assertIn(struct.pack("<H", 0x0A39), cdx_bytes)

            # Full binary CDX -> CDXML -> PNG round-trip
            rt_xml = cdx_bytes_to_cdxml_text(cdx_bytes)
            rt_cdxml = tmp_dir / "noe_rt.cdxml"
            rt_cdxml.write_text(rt_xml, encoding="utf-8")
            render_preview(rt_cdxml, tmp_dir / "noe_rt.png", width_px=1200)
            self.assertTrue((tmp_dir / "noe_rt.png").exists())

            for label, txt in (("orig", xml_orig), ("cdx_rt", rt_xml)):
                root = ET.fromstring(txt)
                curves = list(root.iter("curve"))
                self.assertEqual(len(curves), 12, f"Expected 4 shafts + 8 arrowheads in {label}")
                for c in curves:
                    pts = c.attrib.get("CurvePoints", "").split()
                    n_pairs = len(pts) // 2
                    self.assertGreaterEqual(n_pairs, 6, f"Curve too short in {label}")
                    self.assertEqual(n_pairs % 3, 0, f"Curve must use native ChemDraw 3*N triplets in {label}")

            # Verify RotationAngle (0x0205), FadePercent (0x0303), NoGo (0x0A38) binary CDX round-trip
            proto_xml = (
                '<?xml version="1.0" encoding="UTF-8" ?>\n'
                '<CDXML BoundingBox="0 0 120 80" BondLength="25.20" LineWidth="1.50" LabelSize="14.0">\n'
                '<fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>\n'
                '<colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>\n'
                '<page id="1" BoundingBox="0 0 120 80">\n'
                '<t id="2" p="40.00 30.00" RotationAngle="37.5" Justification="Center">'
                '<s font="3" size="10.0" color="3">Rot</s></t>\n'
                '<arrow id="3" Tail3D="10 50 0" Head3D="90 50 0" ArrowheadHead="Full" NoGo="Cross" FadePercent="400"/>\n'
                '</page></CDXML>'
            )
            proto_cdx = cdxml_text_to_cdx_bytes(proto_xml)
            self.assertIn(struct.pack("<H", 0x0205), proto_cdx)
            self.assertIn(struct.pack("<H", 0x0303), proto_cdx)
            self.assertIn(struct.pack("<H", 0x0A38), proto_cdx)
            proto_rt = ET.fromstring(cdx_bytes_to_cdxml_text(proto_cdx))
            t_rt = proto_rt.find(".//t")
            a_rt = proto_rt.find(".//arrow")
            self.assertIsNotNone(t_rt)
            self.assertAlmostEqual(float(t_rt.attrib["RotationAngle"]), 37.5, places=2)
            self.assertIsNotNone(a_rt)
            self.assertEqual(a_rt.attrib.get("NoGo"), "Cross")
            self.assertEqual(a_rt.attrib.get("FadePercent"), "400")

            # Verify implicit-document CDX stream (style sheet .cds style omitting explicit 0x8000)
            header = b"VjCD0100\x04\x03\x02\x01" + b"\x00" * 10
            implicit_cdx = header + b"\x00\x00\x00\x00" + struct.pack("<HHi", 0x0805, 4, int(round(14.4 * 65536))) + b"\x00\x00"
            imp_root = ET.fromstring(cdx_bytes_to_cdxml_text(implicit_cdx))
            self.assertEqual(imp_root.tag, "CDXML")
            self.assertEqual(imp_root.attrib.get("BondLength"), "14.40")

    def test_stage3_scaffolds_trees_icons_pes_scale_bio_and_ops_json(self) -> None:
        catalog = get_workbench_catalog()
        templates_3d = catalog["rigid_3d_templates"]
        icons_list = catalog["scientific_icons"]
        self.assertGreaterEqual(len(templates_3d), 12)
        self.assertGreaterEqual(len(icons_list), 15)

        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            cv = Canvas(bond_length=24.0, use_local_prefs=False)

            # Stamp all 12 rigid 3D / organometallic scaffolds
            for idx, tpl in enumerate(templates_3d):
                m = Mol.stamp(tpl)
                self.assertGreater(len(m._nodes), 0, f"Empty nodes for {tpl}")
                if tpl == "bcp_111":
                    m = Mol.stamp(tpl, subs={"C1": "CO2Me", "C3": "Ph"})
                cv.place(m, at=(80.0 + (idx % 4) * 180.0, 80.0 + (idx // 4) * 140.0))

            # Render all 15 icons
            for idx, iname in enumerate(icons_list):
                cv.icon(iname, at=(40.0 + idx * 45.0, 520.0), size=20.0, label=iname)

            # Fork, converge, radial (verify radial clears >= 40 pt arrows)
            h_hub = Mol.stamp("c1ccccc1Br")
            rad = cv.radial(
                h_hub,
                [
                    {"mol": Mol.stamp("c1ccccc1C#N"), "above": "Pd"},
                    {"mol": Mol.stamp("c1ccccc1OC"), "above": "Cu"},
                    {"mol": Mol.stamp("c1ccccc1C(F)(F)F"), "above": "CF3"},
                    {"mol": Mol.stamp("c1ccccc1O"), "above": "OH"},
                ],
                center=(220.0, 720.0),
                radius=95.0,
            )
            for ah in rad.arrows:
                sh = ah._item.shafts[0]
                alen = math.hypot(sh["head"][0] - sh["tail"][0], sh["head"][1] - sh["tail"][1])
                self.assertGreaterEqual(alen, 40.0, "Radial spoke arrow shaft should remain >= 40 pt")

            # Energy profile + 1D scale axis
            cv.energy_profile(
                [
                    {"name": "Major", "color": "#2563EB", "states": [{"x": 0, "energy": 0.0, "label": "SM"}, {"x": 1, "energy": 14.0, "label": "TS1", "is_ts": True}, {"x": 2, "energy": -10.0, "label": "P"}]},
                    {"name": "Minor", "color": "#DC2626", "dashed": True, "states": [{"x": 0, "energy": 0.0}, {"x": 1, "energy": 19.0, "label": "TS1'", "is_ts": True}, {"x": 2, "energy": -6.0, "label": "P'"}]},
                ],
                at=(480.0, 580.0),
                width=320.0,
                height=160.0,
                callouts=[{"from": "TS1", "to": "TS1'", "label": "ΔΔG‡ = 5.0"}],
            )
            cv.scale_axis(
                entries=[
                    {"value": -1.0, "label": "A", "mol": Mol.stamp("c1ccccc1")},
                    {"value": 1.0, "label": "B", "mol": Mol.stamp("COc1ccccc1")},
                ],
                at=(480.0, 820.0),
                length=280.0,
                gradient=("#2563EB", "#DC2626"),
                title="Scale Test",
            )

            # SNFG glycan & peptide beads
            snfg = cv.snfg_chain(
                {"sugar": "GlcNAc", "children": [{"sugar": "Man", "link": "β1-4", "children": [{"sugar": "Gal", "link": "β1-4"}]}]},
                at=(80.0, 960.0),
                reducing_end_label="Asn",
            )
            cv.peptide_beads(["C", "Y", "I", "Q", "C"], right_of=snfg, align_y=snfg, gap=40.0, disulfides=[(0, 4)])

            out_cdxml = tmp_dir / "stage3_all.cdxml"
            res = cv.save(out_cdxml, emit_cdx=True, emit_png=True, emit_svg=True, emit_doc=True, width_px=1400)
            self.assertTrue(Path(res["cdx"]).exists())
            self.assertTrue(Path(res["png"]).exists())
            self.assertTrue(Path(res["svg"]).exists())

            # Test run_workbench_ops JSON driver with Stage 2/3 ops
            ops_out = tmp_dir / "ops_stage3.cdxml"
            ops_res = run_workbench_ops(
                {
                    "canvas": {"bond_length": 24.0, "use_local_prefs": False},
                    "ops": [
                        {"op": "stamp", "as": "m1", "template": "bcp_111", "subs": {"C1": "Ph"}},
                        {"op": "bridge_gap", "mol": "m1", "auto": True},
                        {"op": "place", "as": "h1", "mol": "m1", "at": [80, 80]},
                        {"op": "icon", "icon_name": "led", "right_of": "h1", "gap": 30, "label": "450 nm"},
                        {"op": "noe_arc", "src": [60, 140], "dst": [100, 140], "color": "#2563EB", "label": "NOE"},
                        {"op": "snfg_chain", "chain": ["Gal", "GlcNAc"], "at": [60, 210], "reducing_end_label": "Ser"},
                        {"op": "peptide_beads", "sequence": "CYC", "at": [260, 210], "disulfides": [[0, 2]]},
                    ],
                },
                out_cdxml=ops_out,
                emit_cdx=True,
                emit_png=True,
            )
            self.assertTrue(ops_res.get("ok"), f"run_workbench_ops failed: {ops_res}")
            self.assertTrue(ops_out.exists() and ops_out.with_suffix(".cdx").exists() and ops_out.with_suffix(".png").exists())


if __name__ == "__main__":
    unittest.main()
