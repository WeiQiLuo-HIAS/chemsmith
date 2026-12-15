"""Regression & feature tests for ChemSmith v0.5.9:
- Upright horizontal flat-pentagon furanose-pyranose disaccharide assembly (1->6 diacetonide & axial 1->2)
- Mol.truncate perpendicular wavy cut primitive (replace, keep_atom valence reduction, transforms, round-trip)
- Canvas.sphere (native sShaded 3D spheres) and Canvas.fragment_badge (with & without sphere/box)
- Multiple white-filled background boxes (fill='#FFFFFF', layer='background') never obscuring borders or molecules
"""

from __future__ import annotations

import math
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from PIL import Image

from chemsmith.core.sugar_truth import compile_sugar_spec
from chemsmith.gates.identity_gate import run_identity_gate
from chemsmith.layout.mol_assembler import assemble_molecule
from chemsmith.workbench import Canvas, Mol, run_workbench_ops


class TestV059DisaccharideBadgesSpheres(unittest.TestCase):
    def test_manf_diacetonide_disaccharides_stay_upright_flat_and_gate1_exact(self) -> None:
        cases = {
            "galp_1_6": {
                "residues": {
                    "d": {
                        "sugar": "D-Manf",
                        "anomer": "alpha",
                        "anomeric_quat": {"beta": "CH2CF3"},
                        "acetals": [
                            {"sites": ["C2", "C3"], "kind": "isopropylidene"},
                            {"sites": ["C5", "C6"], "kind": "isopropylidene"},
                        ],
                    },
                    "a": {
                        "sugar": "D-Galp",
                        "anomer": "alpha",
                        "acetals": [
                            {"sites": ["C1", "C2"], "kind": "isopropylidene"},
                            {"sites": ["C3", "C4"], "kind": "isopropylidene"},
                        ],
                    },
                },
                "linkages": [{"from": "d.C1", "to": "a.C6", "anomer": "alpha", "atom": "O"}],
            },
            "manp_1_2": {
                "residues": {
                    "d": {
                        "sugar": "D-Manf",
                        "anomer": "alpha",
                        "anomeric_quat": {"beta": "CH2CF3"},
                        "acetals": [
                            {"sites": ["C2", "C3"], "kind": "isopropylidene"},
                            {"sites": ["C5", "C6"], "kind": "isopropylidene"},
                        ],
                    },
                    "a": {
                        "sugar": "D-Manp",
                        "anomer": "alpha",
                        "pg": "Bn",
                        "protect_anomeric": False,
                        "subs": {"C1": "STol"},
                    },
                },
                "linkages": [{"from": "d.C1", "to": "a.C2", "anomer": "alpha", "atom": "O"}],
            },
            "glcp_1_4_ctrl": {
                "residues": {
                    "d": {
                        "sugar": "D-Manf",
                        "anomer": "alpha",
                        "anomeric_quat": {"beta": "CH2CF3"},
                        "acetals": [
                            {"sites": ["C2", "C3"], "kind": "isopropylidene"},
                            {"sites": ["C5", "C6"], "kind": "isopropylidene"},
                        ],
                    },
                    "a": {
                        "sugar": "D-Glcp",
                        "anomer": "alpha",
                        "pg": "Bn",
                        "protect_anomeric": False,
                        "subs": {"C1": "OMe"},
                    },
                },
                "linkages": [{"from": "d.C1", "to": "a.C4", "anomer": "alpha", "atom": "O"}],
            },
        }
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            for name, sp in cases.items():
                ir = compile_sugar_spec(sp)
                asm = assemble_molecule(ir)
                # Confirm regular pentagon C2-C3 horizontal base (not tilted 25 deg or flattened envelope_330)
                d_mt = next(mt for mt in ir.motifs if mt.plugin == "furanose")
                p_c2 = asm.nodes[d_mt.atom_map["C2"]]
                p_c3 = asm.nodes[d_mt.atom_map["C3"]]
                self.assertLess(
                    abs(p_c2["y"] - p_c3["y"]),
                    1.5,
                    f"{name}: furanose C2-C3 base should remain strictly horizontal flat pentagon",
                )
                if name == "manp_1_2":
                    a_mt = next(mt for mt in ir.motifs if mt.plugin == "pyranose")
                    c1_id = a_mt.atom_map["C1"]
                    s_id = next(a.id for a in ir.atoms if a.element == "S")
                    ang_s = math.degrees(
                        math.atan2(
                            asm.nodes[s_id]["y"] - asm.nodes[c1_id]["y"],
                            asm.nodes[s_id]["x"] - asm.nodes[c1_id]["x"],
                        )
                    )
                    self.assertAlmostEqual(ang_s, 90.0, delta=1.5)

                m = Mol.stamp(sugar_spec=sp)
                cv = Canvas()
                cv.place(m, at=(30, 30))
                out_cdxml = tdp / f"{name}.cdxml"
                rep = cv.save(str(out_cdxml), emit_cdx=False, emit_png=False)
                g2 = rep["gate2"]
                self.assertTrue(g2["ok"], f"{name} gate2 errors: {g2}")
                self.assertEqual(g2["warning_count"], 0, f"{name} gate2 warnings: {g2}")

                id_res = run_identity_gate(out_cdxml, ir)
                self.assertTrue(id_res["ok"], f"{name} gate1 failed: {id_res}")

    def test_truncate_sphere_fragment_badge_and_ops_roundtrip(self) -> None:
        man = Mol.stamp(
            sugar_spec={
                "sugar": "D-Manf",
                "anomer": "alpha",
                "anomeric_quat": {"beta": "CH2CF3", "alpha": "OH"},
                "acetals": [
                    {"sites": ["C2", "C3"], "kind": "isopropylidene"},
                    {"sites": ["C5", "C6"], "kind": "isopropylidene"},
                ],
            }
        )
        # Replacing OH preserves dashed-wedge stereo, adds wavy line, and is exempt from show_terminal_me
        m_cut = man.clone().truncate("C1", replace="OH")
        m_cut.show_terminal_me()
        tip_nodes = [nd for nd in m_cut._nodes.values() if nd.get("is_truncation_tip")]
        self.assertEqual(len(tip_nodes), 1)
        self.assertIsNone(tip_nodes[0].get("label_spans"))
        wavy_decs = [d for d in m_cut._decorations if d.get("kind") == "line" and d.get("line_type") == "Wavy"]
        self.assertEqual(len(wavy_decs), 1)

        # keep_atom=True on protic OH reduces OH -> O cleanly
        pyr = Mol.stamp("generic_pyranose_4c1", c1="OH", c1_dir="alpha")
        pyr_o = pyr.clone().truncate("C1", replace="OH", keep_atom=True)
        o_nodes = [nd for nd in pyr_o._nodes.values() if nd.get("element") == 8 and nd.get("num_h") == 0]
        self.assertGreaterEqual(len(o_nodes), 1)

        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            cv = Canvas()
            b1 = cv.fragment_badge(
                "Man",
                man,
                symbol="≡",
                at=(30, 30),
                sphere=True,
                sphere_color="#F5E3E3",
                truncate_site="C1",
                truncate_replace="OH",
                box=True,
                box_fill="#FFFFFF",
                box_border="#C7ABB9",
                name="b1",
            )
            sp = cv.sphere(right_of=b1, gap=24, label="Glc", color="#DCE9F5", radius=18.0, name="sp1")
            self.assertIsNotNone(sp.bbox)

            out_cdxml = tdp / "badge_sphere.cdxml"
            rep = cv.save(str(out_cdxml), emit_cdx=False, emit_png=True, emit_doc=True)
            self.assertTrue(rep["gate2"]["ok"])
            self.assertEqual(rep["gate2"]["warning_count"], 0)

            # Verify native sShaded Orbital carries both MajorAxisEnd3D and MinorAxisEnd3D
            root = ET.fromstring(out_cdxml.read_text(encoding="utf-8"))
            orbs = [
                g for g in root.findall(".//graphic")
                if g.attrib.get("GraphicType") == "Orbital" and g.attrib.get("OrbitalType") == "sShaded"
            ]
            self.assertEqual(len(orbs), 2)
            for orb in orbs:
                self.assertIn("MinorAxisEnd3D", orb.attrib)
                self.assertIn("MajorAxisEnd3D", orb.attrib)

            # Lossless .csmith.json round-trip
            cv2 = Canvas.from_doc(cv.to_doc())
            out_cdxml2 = tdp / "badge_sphere_rt.cdxml"
            rep2 = cv2.save(str(out_cdxml2), emit_cdx=False, emit_png=False)
            self.assertTrue(rep2["gate2"]["ok"])

            # Verify JSON ops runner supports truncate, sphere, and fragment_badge
            ops_out = tdp / "ops_demo.cdxml"
            ops_rep = run_workbench_ops(
                {
                    "output": str(ops_out),
                    "emit_cdx": False,
                    "emit_png": False,
                    "ops": [
                        {"op": "stamp", "as": "m1", "smiles": "FC(F)(F)c1ccc(Cl)cc1"},
                        {"op": "truncate", "mol": "m1", "site": "Cl"},
                        {
                            "op": "fragment_badge",
                            "as": "badge1",
                            "label": "Ar",
                            "mol": "m1",
                            "symbol": "=",
                            "sphere": True,
                            "sphere_color": "#E2F0D9",
                            "at": [30, 30],
                        },
                        {"op": "sphere", "as": "sp2", "label": "Cat", "right_of": "badge1", "color": "#F5E3E3"},
                    ],
                }
            )
            self.assertTrue(ops_rep["gate2"]["ok"])

    def test_multiple_white_background_boxes_never_obscure_molecules_or_borders(self) -> None:
        m1 = Mol.stamp("generic_pyranose_4c1", c1="OMe", c1_dir="alpha")
        m2 = Mol.stamp("generic_pyranose_4c1", c1="OH", c1_dir="beta")
        cv = Canvas()
        h1 = cv.place(m1, at=(40, 40), name="m1")
        cv.box(h1, fill="#FFFFFF", border="#C7ABB9", layer="background", name="box1")
        h2 = cv.place(m2, below=h1, gap=36, name="m2")
        cv.box(h2, fill="#FFFFFF", border="#C7ABB9", layer="background", name="box2")

        with tempfile.TemporaryDirectory() as td:
            out_cdxml = Path(td) / "multi_white_boxes.cdxml"
            rep = cv.save(str(out_cdxml), emit_cdx=False, emit_png=True)
            self.assertTrue(rep["gate2"]["ok"])

            # Verify every background rectangle Z is strictly less than every fragment Z
            root = ET.fromstring(out_cdxml.read_text(encoding="utf-8"))
            page = root.find("page")
            assert page is not None
            frag_zs = [int(f.attrib["Z"]) for f in page.findall("fragment")]
            rect_zs = [
                int(g.attrib["Z"])
                for g in page.findall("graphic")
                if g.attrib.get("GraphicType") == "Rectangle"
            ]
            self.assertEqual(len(frag_zs), 2)
            self.assertEqual(len(rect_zs), 4)
            self.assertLess(max(rect_zs), min(frag_zs))

            # Pixel check: both top half and bottom half of PNG must contain dark molecular ink
            img = Image.open(rep["png"]).convert("RGB")
            w, h = img.size
            px = img.load()
            top_dark = sum(
                1 for y in range(0, h // 2, 2) for x in range(0, w, 2)
                if px[x, y][0] < 80 and px[x, y][1] < 80 and px[x, y][2] < 80
            )
            bot_dark = sum(
                1 for y in range(h // 2, h, 2) for x in range(0, w, 2)
                if px[x, y][0] < 80 and px[x, y][1] < 80 and px[x, y][2] < 80
            )
            self.assertGreater(top_dark, 200, "Top white-box molecule ink missing")
            self.assertGreater(bot_dark, 200, "Bottom white-box molecule ink missing (white box obscured content)")

    def test_mol_decorate_sshaded_orbital_stays_circular(self) -> None:
        m = Mol.stamp("generic_pyranose_4c1", c1="OMe", c1_dir="alpha")
        m.decorate("C1", "orbital", orbital_type="sShaded", length_bl=0.65, color="#F5E3E3")
        cv = Canvas()
        cv.place(m, at=(60, 60))
        with tempfile.TemporaryDirectory() as td:
            out_cdxml = Path(td) / "sshaded_dec.cdxml"
            rep = cv.save(str(out_cdxml), emit_cdx=False, emit_png=True)
            self.assertTrue(rep["gate2"]["ok"])
            root = ET.fromstring(out_cdxml.read_text(encoding="utf-8"))
            orbs = [
                g for g in root.findall(".//graphic")
                if g.attrib.get("GraphicType") == "Orbital" and g.attrib.get("OrbitalType") == "sShaded"
            ]
            self.assertEqual(len(orbs), 1)
            self.assertIn("MinorAxisEnd3D", orbs[0].attrib)
            self.assertEqual(orbs[0].attrib.get("OvalType"), "Circle Shaded")

    def test_mnba_expanded_and_round_bracket_shorthand(self) -> None:
        m_exp = Mol.stamp("mnba")
        m_sh = Mol.stamp("mnba", anhydride_shorthand=True)
        cv = Canvas()
        h1 = cv.place(m_exp, at=(30, 30))
        cv.place(m_sh, right_of=h1, gap=36)
        with tempfile.TemporaryDirectory() as td:
            out_cdxml = Path(td) / "mnba_both.cdxml"
            rep = cv.save(str(out_cdxml), emit_cdx=False, emit_png=True, emit_svg=True)
            self.assertTrue(rep["gate2"]["ok"], f"MNBA gate2 errors: {rep['gate2']}")
            self.assertEqual(rep["gate2"]["warning_count"], 0, f"MNBA gate2 warnings: {rep['gate2']}")
            svg_txt = Path(rep["svg"]).read_text(encoding="utf-8")
            self.assertIn(" C ", svg_txt, "Round parentheses should render as smooth cubic Bezier curves")


if __name__ == "__main__":
    unittest.main()
