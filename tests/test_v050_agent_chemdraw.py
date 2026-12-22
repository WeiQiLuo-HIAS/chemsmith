"""Comprehensive deterministic test suite for ChemSmith v0.5.0 Agent-Native ChemDraw features."""

from __future__ import annotations

import asyncio
import importlib.util
import math
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from chemsmith import Canvas, Mol, draw_from_ir, render_recipe, run_workbench_ops
from chemsmith.canvas.vector_doc import VRect, cdxml_to_vector_doc
from chemsmith.core.ir import (
    AtomIR,
    BondIR,
    ChemIR,
    DisplayIntent,
    canonicalize_cyclic_oxocarbenium_rdkit,
    ir_from_smiles,
    ir_to_rdkit,
    verify_ir,
)
from chemsmith.core.sugar_truth import compile_sugar_spec
from chemsmith.gates.geometry_gate import run_geometry_gate
from chemsmith.gates.identity_gate import run_identity_gate
from chemsmith.io.normalizer import cdx_to_cdxml
from chemsmith.layout import assemble_scene
from chemsmith.layout.pose_seed import measure_core_angle_deg_30
from chemsmith.mcp_server import create_server, dispatch_tool
from chemsmith.stoich import compute_stoichiometry


def _parse_frag_graph(cdxml_path: Path):
    """Parse first CDXML <fragment> into (root, nodes, bonds) maps."""
    root = ET.fromstring(cdxml_path.read_text(encoding="utf-8"))
    frag = root.find(".//page/fragment")
    assert frag is not None, f"Missing <fragment> in {cdxml_path}"
    nodes: dict[str, dict] = {}
    for n in frag.findall("n"):
        if "p" not in n.attrib:
            continue
        x, y = (float(v) for v in n.attrib["p"].split()[:2])
        txt = "".join(s.text or "" for s in n.findall("./t/s")).strip()
        nodes[n.attrib["id"]] = {
            "x": x,
            "y": y,
            "el": int(n.attrib.get("Element", "6")),
            "type": n.attrib.get("NodeType", "Element"),
            "text": txt,
            "elem": n,
        }
    bonds: list[dict] = []
    for b in frag.findall("b"):
        bonds.append(
            {
                "b": b.attrib["B"],
                "e": b.attrib["E"],
                "order": b.attrib.get("Order", "1"),
                "display": b.attrib.get("Display", ""),
            }
        )
    return root, nodes, bonds


class TestV050Workbench(unittest.TestCase):
    def test_workbench_mol_operations_and_true_3d_flip_h(self) -> None:
        """Mol supports stamp, clone, markush, clear_site, attach, decorate, dim, show_terminal_me, and true 3D flip_h."""
        # 1. Stamp pyranose, clone, markush, clear_site, attach, decorate, dim
        base = Mol.stamp("pyranose_4c1")
        donor = base.clone().markush("(OPG)n", keep=("C1",)).clear_site("C1").attach("C1", "OTf", dir="ax")
        donor.decorate("O5", "lone_pair", color="blue")
        donor.decorate("C1", "radical", color="red")
        donor.decorate("C1", "highlight", color="blue")
        self.assertGreaterEqual(len(donor._decorations), 3)

        dimmed = donor.clone().dim("#808080")
        self.assertTrue(all(nd["color"] == "#808080" for nd in dimmed._nodes.values()))

        # 2. show_terminal_me(include_alkene_ch2=True) labels both terminal Me and alkene =CH2
        alk = Mol.stamp("CC(=C)C")
        alk.show_terminal_me(include_alkene_ch2=True)
        lbls = [
            "".join(sp.text for sp in (nd.get("label_spans") or []))
            for nd in alk._nodes.values()
        ]
        self.assertGreaterEqual(sum(1 for t in lbls if t == "Me"), 2, lbls)
        self.assertTrue(any("CH2" in t for t in lbls), lbls)

        # 3. flip_h on beta-D-Glcp-OMe performs true 3D y_flip with front-bottom Bold O5-C5
        glc_beta = Mol.stamp("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
        c1_x_before = glc_beta.site("C1")[0]
        c4_x_before = glc_beta.site("C4")[0]
        self.assertGreater(c1_x_before, c4_x_before)

        glc_beta.flip_h(preserve_stereo=True)
        self.assertLess(glc_beta.site("C1")[0], glc_beta.site("C4")[0])
        o5_id = glc_beta._role_ids.get("O5")
        c5_id = glc_beta._role_ids.get("C5")
        c2_id = glc_beta._role_ids.get("C2")
        self.assertIsNotNone(o5_id)
        self.assertIsNotNone(c5_id)
        assert o5_id and c5_id and c2_id
        # O5-C5 sits at front-bottom and carries Bold display
        self.assertGreater(glc_beta._nodes[o5_id]["y"], glc_beta._nodes[c2_id]["y"])
        o5_c5_bonds = [bd for bd in glc_beta._bonds if {bd["b"], bd["e"]} == {o5_id, c5_id}]
        self.assertEqual(len(o5_c5_bonds), 1)
        self.assertEqual(o5_c5_bonds[0].get("display"), "Bold")

    def test_workbench_canvas_step_arrows_brackets_dividers_align_slide_and_cdx(self) -> None:
        """Canvas step auto-spacing, parallel_2/dashed/no_go arrows, bracket, divider, align/distribute, for_slide, and CDX round-trip."""
        cv = Canvas(preset="paper")
        m1 = Mol.stamp("pyranose_4c1").markush("(OBn)n", keep=("C1",)).attach("C1", "OAc", dir="ax")
        m2 = Mol.stamp("oxo_4h3").markush("(OBn)n", keep=("C1",))
        m3 = Mol.stamp("pyranose_4c1").markush("(OBn)n", keep=("C1",)).attach("C1", "OMe", dir="eq")

        h1 = cv.place(m1, x=60.0, y=120.0, name="donor")
        long_cond = "TMSOTf (10 mol%), 4 A MS, CH2Cl2, -78 to -20 C"
        h2 = cv.step(
            h1,
            m2,
            name="oxo",
            above=long_cond,
            below="-AcOH",
            bracket=True,
            bracket_charge="+",
            min_arrow=82.0,
        )
        # step() auto-measures long condition text and aligns ring_cy
        self.assertGreater(h2.left - h1.right, 150.0)
        self.assertAlmostEqual(h1.ring_cy, h2.ring_cy, delta=0.5)

        h3 = cv.step(
            h2,
            m3,
            name="prod",
            style="parallel_2",
            paths=[
                {"above": "Path A: MeOH (1.5 equiv)", "color": "blue"},
                {"below": "Path B: MeOH, Et2O", "style": "dashed", "color": "ochre"},
            ],
        )

        # Second row with dashed & no_go arrows, align & distribute, and divider
        r2_a = cv.place(m1, below=h1, gap=70.0, name="r2_a")
        r2_b = cv.place(m2, right_of=r2_a, gap=90.0, y=r2_a.cy + 18.0, name="r2_b")
        r2_c = cv.place(m3, right_of=r2_b, gap=140.0, y=r2_a.cy - 12.0, name="r2_c")
        cv.align([r2_a, r2_b, r2_c], mode="ring_y")
        self.assertAlmostEqual(r2_a.ring_cy, r2_b.ring_cy, delta=0.2)
        self.assertAlmostEqual(r2_a.ring_cy, r2_c.ring_cy, delta=0.2)

        cv.distribute([r2_a, r2_b, r2_c], axis="x")
        gap_ab = r2_b.left - r2_a.right
        gap_bc = r2_c.left - r2_b.right
        self.assertAlmostEqual(gap_ab, gap_bc, delta=0.5)

        cv.arrow(r2_a, r2_b, style="dashed", above="slow")
        cv.arrow(r2_b, r2_c, style="no_go", above="N.R.")
        cv.divider(between=(cv.group([h1, h2, h3]), cv.group([r2_a, r2_b, r2_c])), orient="h", dashed=True)

        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            out_cdxml = tdp / "wb_full.cdxml"
            res = cv.save(out_cdxml, emit_cdx=True, emit_png=False, emit_svg=False)
            self.assertTrue(res["ok"], res)
            xml_txt = out_cdxml.read_text(encoding="utf-8")
            self.assertIn('LineType="Dashed"', xml_txt)
            self.assertIn("N.R.", xml_txt)
            self.assertIn("Path A", xml_txt)
            self.assertIn("Path B", xml_txt)

            # Binary .cdx magic header & clean round-trip to CDXML
            cdx_path = Path(res["cdx"])
            self.assertTrue(cdx_path.is_file())
            self.assertTrue(cdx_path.read_bytes().startswith(b"VjCD0100"))
            rt_xml = cdx_to_cdxml(cdx_path, tdp / "wb_roundtrip.cdxml")
            rt_root = ET.fromstring(rt_xml)
            self.assertEqual(rt_root.tag, "CDXML")
            self.assertGreaterEqual(len(rt_root.findall(".//fragment")), 6)

            # Canvas.for_slide preset (1056 x 594 pt)
            sl = Canvas.for_slide("Mechanism Overview", title="Glycosylation", subtitle="v0.5.0 Demo")
            sl.place(m1, x=140.0, y=260.0)
            sl_res = sl.save(tdp / "slide.cdxml", emit_cdx=False, emit_png=False, emit_svg=False)
            self.assertTrue(sl_res["ok"])
            self.assertAlmostEqual(sl_res["width_pt"], 1056.0, places=2)
            self.assertAlmostEqual(sl_res["height_pt"], 594.0, places=2)
            sl_txt = Path(sl_res["cdxml"]).read_text(encoding="utf-8")
            self.assertIn("Mechanism Overview", sl_txt)
            self.assertIn("Glycosylation", sl_txt)

            # run_workbench_ops end-to-end
            ops_res = run_workbench_ops(
                {
                    "preset": "paper",
                    "ops": [
                        {"op": "stamp", "smiles_or_template": "pyranose_4c1", "as": "m1"},
                        {"op": "markush", "mol": "m1", "label": "(OBn)n", "keep": ["C1"]},
                        {"op": "attach", "mol": "m1", "site": "C1", "group": "OTf", "dir": "ax"},
                        {"op": "clone", "from": "m1", "as": "m2"},
                        {"op": "clear_site", "mol": "m2", "site": "C1"},
                        {"op": "attach", "mol": "m2", "site": "C1", "group": "OMe", "dir": "eq"},
                        {"op": "place", "mol": "m1", "x": 80, "y": 100, "as": "h1"},
                        {"op": "step", "src": "h1", "mol": "m2", "above": "MeOH", "as": "h2"},
                    ],
                },
                tdp / "wb_ops.cdxml",
                emit_cdx=True,
                emit_png=False,
                emit_svg=False,
            )
            self.assertTrue(ops_res["ok"], ops_res)
            self.assertTrue(Path(ops_res["cdx"]).is_file())


class TestV050WhiteFrameLock(unittest.TestCase):
    def _assert_white_frame_cdxml_and_cdx(self, cdxml_path: Path, cdx_path: Path, expected_w: float) -> float:
        root = ET.fromstring(cdxml_path.read_text(encoding="utf-8"))
        page = root.find("page")
        self.assertIsNotNone(page)
        assert page is not None
        self.assertAlmostEqual(float(page.attrib["Width"]), expected_w, places=2)
        bb = [float(v) for v in root.attrib["BoundingBox"].split()]
        self.assertAlmostEqual(bb[2] - bb[0], expected_w, places=2)

        # Verify pure-white unfilled rectangle locking frame
        vdoc = cdxml_to_vector_doc(cdxml_path, pad=0.0)
        white_frames = [
            it
            for it in vdoc.items
            if isinstance(it, VRect)
            and it.fill is None
            and (it.stroke or "").upper() == "#FFFFFF"
            and abs((it.x2 - it.x1) - expected_w) < 1.0
        ]
        self.assertGreaterEqual(len(white_frames), 1, f"Missing white locking frame in {cdxml_path}")

        # Verify CDX binary round-trip preserves exact 1300.00 pt width
        self.assertTrue(cdx_path.is_file())
        self.assertTrue(cdx_path.read_bytes().startswith(b"VjCD0100"))
        rt_xml = cdx_to_cdxml(cdx_path, cdxml_path.with_name(cdxml_path.stem + "_rt.cdxml"))
        rt_root = ET.fromstring(rt_xml)
        rt_page = rt_root.find("page")
        self.assertIsNotNone(rt_page)
        assert rt_page is not None
        self.assertAlmostEqual(float(rt_page.attrib["Width"]), expected_w, places=2)
        return float(root.attrib["BondLength"])

    def test_fixed_width_white_frame_canvas_and_recipe_scale_and_overflow(self) -> None:
        """Canvas(preset='thesis_a4') and render_recipe(canvas_frame_width_pt=1300) lock width, bond scale (<1%), and warn on overflow."""
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)

            # --- Part A: Workbench Canvas(preset="thesis_a4") narrow vs wide ---
            cv_narrow = Canvas(preset="thesis_a4")
            m_a = Mol.stamp("c1ccccc1")
            cv_narrow.place(m_a, x=0.0, y=0.0)
            res_cn = cv_narrow.save(tdp / "cn.cdxml", emit_cdx=True, emit_png=True, emit_svg=False, width_px=1300)

            cv_wide = Canvas(preset="thesis_a4")
            m_b = Mol.stamp("Brc1ccccc1")
            m_c = Mol.stamp("COc1ccccc1")
            m_d = Mol.stamp("CC(=O)c1ccccc1")
            hw1 = cv_wide.place(m_a, x=0.0, y=0.0)
            hw2 = cv_wide.step(hw1, m_b, above="Br2, FeBr3")
            hw3 = cv_wide.step(hw2, m_c, above="NaOMe, CuI")
            cv_wide.step(hw3, m_d, above="AcCl, AlCl3")
            res_cw = cv_wide.save(tdp / "cw.cdxml", emit_cdx=True, emit_png=True, emit_svg=False, width_px=1300)

            bl_cn = self._assert_white_frame_cdxml_and_cdx(Path(res_cn["cdxml"]), Path(res_cn["cdx"]), 1300.0)
            bl_cw = self._assert_white_frame_cdxml_and_cdx(Path(res_cw["cdxml"]), Path(res_cw["cdx"]), 1300.0)
            with Image.open(res_cn["png"]) as im_cn, Image.open(res_cw["png"]) as im_cw:
                self.assertEqual(im_cn.width, 1300)
                self.assertEqual(im_cw.width, 1300)
                scale_cn = (bl_cn / res_cn["width_pt"]) * im_cn.width
                scale_cw = (bl_cw / res_cw["width_pt"]) * im_cw.width
                self.assertLess(abs(scale_cn - scale_cw) / max(scale_cn, 1e-6), 0.01)

            # Canvas overflow warning
            cv_ov = Canvas(preset="paper", frame_width_pt=80.0, white_frame=True)
            ho1 = cv_ov.place(m_a, x=0.0, y=0.0)
            cv_ov.step(ho1, m_b, above="Br2")
            res_cov = cv_ov.save(tdp / "cov.cdxml", emit_cdx=False, emit_png=False, emit_svg=False)
            self.assertTrue(res_cov["frame_overflow_warning"])

            # --- Part B: render_recipe(..., canvas_frame_width_pt=1300.0) narrow vs wide ---
            rec_narrow = {"smiles": "c1ccccc1", "style_pack": "thesis_minimal"}
            res_rn = render_recipe(
                rec_narrow,
                tdp / "rn.cdxml",
                canvas_frame_width_pt=1300.0,
                white_frame=True,
                emit_cdx=True,
                emit_png=True,
                emit_svg=False,
                width_px=1300,
            )
            self.assertTrue(res_rn["ok"], res_rn)

            rec_wide = {
                "style_pack": "thesis_minimal",
                "items": [
                    {"smiles": "c1ccccc1"},
                    {"smiles": "Brc1ccccc1"},
                    {"smiles": "COc1ccccc1"},
                    {"smiles": "CC(=O)c1ccccc1"},
                ],
                "scene": {
                    "kind": "reaction",
                    "arrows": [
                        {"reagent": "Br2", "condition": "FeBr3"},
                        {"reagent": "NaOMe", "condition": "CuI"},
                        {"reagent": "AcCl", "condition": "AlCl3"},
                    ],
                },
            }
            res_rw = render_recipe(
                rec_wide,
                tdp / "rw.cdxml",
                canvas_frame_width_pt=1300.0,
                white_frame=True,
                emit_cdx=True,
                emit_png=True,
                emit_svg=False,
                width_px=1300,
            )
            self.assertTrue(res_rw["ok"], res_rw)

            bl_rn = self._assert_white_frame_cdxml_and_cdx(Path(res_rn["cdxml"]), Path(res_rn["cdx"]), 1300.0)
            bl_rw = self._assert_white_frame_cdxml_and_cdx(Path(res_rw["cdxml"]), Path(res_rw["cdx"]), 1300.0)
            with Image.open(res_rn["png"]) as im_rn, Image.open(res_rw["png"]) as im_rw:
                self.assertEqual(im_rn.width, 1300)
                self.assertEqual(im_rw.width, 1300)
                scale_rn = (bl_rn / res_rn["width_pt"]) * im_rn.width
                scale_rw = (bl_rw / res_rw["width_pt"]) * im_rw.width
                self.assertLess(abs(scale_rn - scale_rw) / max(scale_rn, 1e-6), 0.01)

            # Recipe overflow warning
            res_rov = render_recipe(
                rec_wide,
                tdp / "rov.cdxml",
                canvas_frame_width_pt=80.0,
                white_frame=True,
                emit_cdx=False,
                emit_png=False,
                emit_svg=False,
            )
            self.assertTrue(res_rov["ok"], res_rov)
            self.assertTrue(res_rov.get("frame_overflow_warning"))


class TestV050SingleMoleculeInvariants(unittest.TestCase):
    def test_y_flip_rotate_180_h_on_beta_d_glcp_ome(self) -> None:
        """rotate_180_h on beta-D-Glcp-OMe passes Gate 1 & Gate 2 (0 errors) with front-bottom Bold O5-C5."""
        ir = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
        with tempfile.TemporaryDirectory() as td:
            out_p = Path(td) / "beta_glcp_yflip.cdxml"
            res = draw_from_ir(
                ir,
                out_p,
                intent={"transform": "rotate_180_h", "style_pack": "thesis_minimal"},
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res["ok"], res)
            self.assertTrue(res["gate1"][0]["ok"], res["gate1"])
            self.assertEqual(res["gate2"]["errors"], [], res["gate2"])

            _, nodes, bonds = _parse_frag_graph(out_p)
            # Identify endocyclic ring oxygen (Element=8, degree 2, both neighbors are ring carbons)
            adj: dict[str, list[str]] = {nid: [] for nid in nodes}
            for bd in bonds:
                if bd["b"] in adj and bd["e"] in adj:
                    adj[bd["b"]].append(bd["e"])
                    adj[bd["e"]].append(bd["b"])
            o5_ids = [
                nid
                for nid, nd in nodes.items()
                if nd["el"] == 8 and len(adj[nid]) == 2 and all(nodes[nb]["el"] == 6 for nb in adj[nid])
            ]
            self.assertEqual(len(o5_ids), 1)
            o5 = o5_ids[0]
            # O5 must participate in the front-bottom Bold O5-C5 bond
            o5_bold = [bd for bd in bonds if o5 in (bd["b"], bd["e"]) and bd["display"] == "Bold"]
            self.assertEqual(len(o5_bold), 1, f"Expected front-bottom Bold O5-C5 bond, got {bonds}")
            # O5 is near the bottom of the ring (y > mean ring y)
            mean_y = sum(nd["y"] for nd in nodes.values()) / len(nodes)
            self.assertGreater(nodes[o5]["y"], mean_y)

    def test_norbornane_exo_endo_plain_cage_and_bicyclo_222_dabco(self) -> None:
        """exo/endo-norborneol use plain solid cage (0 wedges on C1-C7/C4-C7) + lift_3d; DABCO uses bicyclo_222 cleanly."""
        exo_smi = "O[C@@H]1C[C@H]2CC[C@@H]1C2"
        endo_smi = "O[C@H]1C[C@H]2CC[C@@H]1C2"
        dabco_smi = "C1CN2CCN1CC2"

        exo_ik = Chem.MolToInchiKey(Chem.MolFromSmiles(exo_smi))
        endo_ik = Chem.MolToInchiKey(Chem.MolFromSmiles(endo_smi))
        self.assertNotEqual(exo_ik, endo_ik)

        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            for tag, smi in (("exo", exo_smi), ("endo", endo_smi)):
                ir = ir_from_smiles(smi)
                out_p = tdp / f"{tag}_norborneol.cdxml"
                res = draw_from_ir(ir, out_p, emit_svg=False, emit_png=False)
                self.assertTrue(res["ok"], f"{tag}-norborneol failed: {res}")
                self.assertTrue(res["gate1"][0]["ok"], res["gate1"])
                self.assertEqual(res["gate2"]["errors"], [], res["gate2"])

                _, nodes, bonds = _parse_frag_graph(out_p)
                wedge_displays = {"WedgeBegin", "WedgedHashBegin", "WedgeEnd", "WedgedHashEnd"}
                # Zero wedges on any cage bond (including C1-C7 / C4-C7)
                cage_wedges = [
                    bd
                    for bd in bonds
                    if bd["display"] in wedge_displays
                    and nodes[bd["b"]]["el"] == 6
                    and nodes[bd["e"]]["el"] == 6
                ]
                self.assertEqual(cage_wedges, [], f"Unexpected cage wedges on {tag}-norborneol: {cage_wedges}")

            # bicyclo[2.2.2]octane family: DABCO
            ir_dabco = ir_from_smiles(dabco_smi)
            out_dabco = tdp / "dabco.cdxml"
            res_dabco = draw_from_ir(ir_dabco, out_dabco, emit_svg=False, emit_png=False)
            self.assertTrue(res_dabco["ok"], res_dabco)
            self.assertTrue(res_dabco["gate1"][0]["ok"], res_dabco["gate1"])
            self.assertEqual(res_dabco["gate2"]["errors"], [], res_dabco["gate2"])

    def test_46_o_benzylidene_alpha_d_glcp_ome_plain_solid_c7_ph(self) -> None:
        """4,6-O-benzylidene-alpha-D-Glcp-OMe draws plain solid equatorial C7-Ph (0 wedges) and passes Gate 1 + Gate 2."""
        ir = compile_sugar_spec(
            {
                "sugar": "alpha-D-Glcp",
                "subs": {"C1": "OMe"},
                "acetals": [{"sites": ["C4", "C6"], "kind": "benzylidene"}],
            }
        )
        with tempfile.TemporaryDirectory() as td:
            out_p = Path(td) / "benz_glcp.cdxml"
            res = draw_from_ir(ir, out_p, emit_svg=False, emit_png=False)
            self.assertTrue(res["ok"], res)
            self.assertTrue(res["gate1"][0]["ok"], res["gate1"])
            self.assertEqual(res["gate2"]["errors"], [], res["gate2"])

            _, nodes, bonds = _parse_frag_graph(out_p)
            adj: dict[str, list[str]] = {nid: [] for nid in nodes}
            for bd in bonds:
                if bd["b"] in adj and bd["e"] in adj:
                    adj[bd["b"]].append(bd["e"])
                    adj[bd["e"]].append(bd["b"])

            # Locate acetal C7: carbon bonded to 2 oxygens and 1 Ph substituent (folded Fragment 'Ph' or expanded phenyl)
            dbl_atoms = {bd["b"] for bd in bonds if bd["order"] == "2"} | {bd["e"] for bd in bonds if bd["order"] == "2"}
            c7_ph_bonds = []
            for nid, nd in nodes.items():
                if nd["el"] != 6:
                    continue
                o_nbs = [nb for nb in adj[nid] if nodes[nb]["el"] == 8]
                ph_nbs = [
                    nb
                    for nb in adj[nid]
                    if (nodes[nb]["type"] == "Fragment" and "Ph" in nodes[nb]["text"])
                    or (nodes[nb]["el"] == 6 and nb in dbl_atoms)
                ]
                if len(o_nbs) == 2 and len(ph_nbs) == 1:
                    for bd in bonds:
                        if {bd["b"], bd["e"]} == {nid, ph_nbs[0]}:
                            c7_ph_bonds.append(bd)
            self.assertEqual(len(c7_ph_bonds), 1, "Could not locate C7-Ph bond")
            self.assertNotIn(
                c7_ph_bonds[0]["display"],
                {"WedgeBegin", "WedgedHashBegin", "WedgeEnd", "WedgedHashEnd"},
                f"C7-Ph must be plain solid, got {c7_ph_bonds[0]}",
            )

            # Also verify expanded Ph (auto_fold=False) keeps plain solid equatorial C7-Ph + Gate 1 & 2 OK
            out_exp = Path(td) / "benz_glcp_exp.cdxml"
            res_exp = draw_from_ir(
                ir,
                out_exp,
                intent={"abbreviate": {"auto_fold": False}},
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res_exp["ok"], res_exp)
            self.assertTrue(res_exp["gate1"][0]["ok"], res_exp["gate1"])
            self.assertEqual(res_exp["gate2"]["errors"], [], res_exp["gate2"])
            _, nodes_e, bonds_e = _parse_frag_graph(out_exp)
            adj_e: dict[str, list[str]] = {nid: [] for nid in nodes_e}
            for bd in bonds_e:
                if bd["b"] in adj_e and bd["e"] in adj_e:
                    adj_e[bd["b"]].append(bd["e"])
                    adj_e[bd["e"]].append(bd["b"])
            dbl_e = {bd["b"] for bd in bonds_e if bd["order"] == "2"} | {bd["e"] for bd in bonds_e if bd["order"] == "2"}
            c7_ph_e = [
                bd
                for nid, nd in nodes_e.items()
                if nd["el"] == 6 and len([nb for nb in adj_e[nid] if nodes_e[nb]["el"] == 8]) == 2
                for nb in adj_e[nid]
                if nodes_e[nb]["el"] == 6 and nb in dbl_e
                for bd in bonds_e
                if {bd["b"], bd["e"]} == {nid, nb}
            ]
            self.assertEqual(len(c7_ph_e), 1, "Could not locate expanded C7-Ph bond")
            self.assertNotIn(
                c7_ph_e[0]["display"],
                {"WedgeBegin", "WedgedHashBegin", "WedgeEnd", "WedgedHashEnd"},
                f"Expanded C7-Ph must be plain solid, got {c7_ph_e[0]}",
            )

    def test_cyclic_alpha_oxy_carbocation_resonance_canonicalization(self) -> None:
        """Cyclic alpha-oxy [C+]-O canonicalizes cleanly to C=[O+] with zero AtomValenceException and Gate 1 OK."""
        smi_carbocation = "[CH+]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"
        raw_mol = Chem.MolFromSmiles(smi_carbocation)
        self.assertIsNotNone(raw_mol)
        assert raw_mol is not None
        canon_mol = canonicalize_cyclic_oxocarbenium_rdkit(raw_mol)
        # No AtomValenceException on sanitization and O carries +1 with double bond
        Chem.SanitizeMol(canon_mol)
        self.assertTrue(any(a.GetAtomicNum() == 8 and a.GetFormalCharge() == 1 for a in canon_mol.GetAtoms()))

        ir = ir_from_smiles(smi_carbocation)
        with tempfile.TemporaryDirectory() as td:
            out_p = Path(td) / "oxo_res.cdxml"
            res = draw_from_ir(ir, out_p, emit_svg=False, emit_png=False)
            self.assertTrue(res["ok"], res)
            self.assertTrue(res["gate1"][0]["ok"], res["gate1"])
            self.assertEqual(res["gate2"]["errors"], [], res["gate2"])

            # Also verify manually-built [C+]-O ChemIR matches the rendered C=[O+] CDXML in Gate 1
            ir_manual = ChemIR(
                atoms=[
                    AtomIR("c1", "C", charge=1, explicit_h=1),
                    AtomIR("o5", "O", charge=0, explicit_h=0),
                    AtomIR("c5", "C"),
                    AtomIR("c4", "C"),
                    AtomIR("c3", "C"),
                    AtomIR("c2", "C"),
                ],
                bonds=[
                    BondIR("b1", "c1", "o5", order=1),
                    BondIR("b2", "o5", "c5", order=1),
                    BondIR("b3", "c5", "c4", order=1),
                    BondIR("b4", "c4", "c3", order=1),
                    BondIR("b5", "c3", "c2", order=1),
                    BondIR("b6", "c2", "c1", order=1),
                ],
            )
            verify_ir(ir_manual)
            ir_canon = ir_from_smiles("[CH+]1OCCCC1")
            out_m = Path(td) / "thp_oxo.cdxml"
            res_m = draw_from_ir(ir_canon, out_m, emit_svg=False, emit_png=False)
            self.assertTrue(res_m["ok"], res_m)
            g1_equiv = run_identity_gate(out_m, ir_manual)
            self.assertTrue(g1_equiv["ok"], f"[C+]-O <-> C=[O+] equivalence failed: {g1_equiv}")

    def test_aupph3_compact_tails_vertical_c4_explicit_me_and_fishhook(self) -> None:
        """Verify AuPPh3 superatom, compact axial O-CH2-CF3, downward-right C1-CH2-C(=O)Ph, vertical C4, explicit Me, and fishhook standoff."""
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)

            # 1. AuPPh3 compact superatom
            ir_au = ir_from_smiles("CC#C[Au]P(c1ccccc1)(c1ccccc1)c1ccccc1")
            p_au = tdp / "aupph3.cdxml"
            res_au = draw_from_ir(ir_au, p_au, emit_svg=False, emit_png=False)
            self.assertTrue(res_au["ok"], res_au)
            self.assertTrue(res_au["gate1"][0]["ok"], res_au["gate1"])
            self.assertEqual(res_au["gate2"]["errors"], [], res_au["gate2"])
            au_xml = p_au.read_text(encoding="utf-8")
            self.assertTrue("AuPPh" in au_xml or "Ph3PAu" in au_xml or "PAu" in au_xml, au_xml)

            # 2. Compact axial O-CH2-CF3 on alpha-D-Glcp
            ir_tfe = ir_from_smiles("FC(F)(F)CO[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
            p_tfe = tdp / "axial_tfe.cdxml"
            res_tfe = draw_from_ir(ir_tfe, p_tfe, emit_svg=False, emit_png=False)
            self.assertTrue(res_tfe["ok"], res_tfe)
            self.assertTrue(res_tfe["gate1"][0]["ok"], res_tfe["gate1"])
            self.assertEqual(res_tfe["gate2"]["errors"], [], res_tfe["gate2"])
            root_tfe, nodes_tfe, bonds_tfe = _parse_frag_graph(p_tfe)
            bl_tfe = float(root_tfe.attrib["BondLength"])
            cf3_nodes = [nid for nid, nd in nodes_tfe.items() if "CF" in nd["text"] or "F3C" in nd["text"]]
            self.assertEqual(len(cf3_nodes), 1, nodes_tfe)
            # Walk CF3 -> CH2 -> O1 and confirm compact horizontal zigzag (y(CF3) == y(O1))
            adj_tfe: dict[str, list[str]] = {nid: [] for nid in nodes_tfe}
            for bd in bonds_tfe:
                if bd["b"] in adj_tfe and bd["e"] in adj_tfe:
                    adj_tfe[bd["b"]].append(bd["e"])
                    adj_tfe[bd["e"]].append(bd["b"])
            cf3_id = cf3_nodes[0]
            ch2_id = adj_tfe[cf3_id][0]
            o1_id = [nb for nb in adj_tfe[ch2_id] if nb != cf3_id][0]
            self.assertAlmostEqual(nodes_tfe[cf3_id]["y"], nodes_tfe[o1_id]["y"], delta=0.25 * bl_tfe)
            self.assertGreater(nodes_tfe[cf3_id]["x"], nodes_tfe[o1_id]["x"] + 1.2 * bl_tfe)

            # 3. Downward-right C1-CH2-C(=O)-Ph on alpha-D-Glcp
            ir_phen = ir_from_smiles("O=C(C[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O)c1ccccc1")
            p_phen = tdp / "phenacyl.cdxml"
            res_phen = draw_from_ir(ir_phen, p_phen, emit_svg=False, emit_png=False)
            self.assertTrue(res_phen["ok"], res_phen)
            self.assertTrue(res_phen["gate1"][0]["ok"], res_phen["gate1"])
            self.assertEqual(res_phen["gate2"]["errors"], [], res_phen["gate2"])
            _, nodes_ph, bonds_ph = _parse_frag_graph(p_phen)
            adj_ph: dict[str, list[str]] = {nid: [] for nid in nodes_ph}
            for bd in bonds_ph:
                if bd["b"] in adj_ph and bd["e"] in adj_ph:
                    adj_ph[bd["b"]].append(bd["e"])
                    adj_ph[bd["e"]].append(bd["b"])
            # Find carbonyl carbon (bonded by Order=2 to terminal O)
            co_c = None
            for bd in bonds_ph:
                if bd["order"] == "2":
                    u, v = bd["b"], bd["e"]
                    if nodes_ph[u]["el"] == 6 and nodes_ph[v]["el"] == 8 and len(adj_ph[v]) == 1:
                        co_c = u
                    elif nodes_ph[v]["el"] == 6 and nodes_ph[u]["el"] == 8 and len(adj_ph[u]) == 1:
                        co_c = v
            self.assertIsNotNone(co_c)
            assert co_c is not None
            # CH2 neighbor of carbonyl C (degree 2 carbon)
            ch2_ph = [nb for nb in adj_ph[co_c] if nodes_ph[nb]["el"] == 6 and len(adj_ph[nb]) == 2][0]
            self.assertGreater(nodes_ph[co_c]["x"], nodes_ph[ch2_ph]["x"])
            self.assertGreaterEqual(nodes_ph[co_c]["y"], nodes_ph[ch2_ph]["y"] - 2.0)

            # 4. Strict vertical C4 axial (dx == 0) on alpha-D-Galp-OMe
            ir_gal = ir_from_smiles("CO[C@H]1O[C@H](CO)[C@H](O)[C@H](O)[C@H]1O")
            p_gal = tdp / "galp_c4.cdxml"
            res_gal = draw_from_ir(ir_gal, p_gal, emit_svg=False, emit_png=False)
            self.assertTrue(res_gal["ok"], res_gal)
            self.assertTrue(res_gal["gate1"][0]["ok"], res_gal["gate1"])
            self.assertEqual(res_gal["gate2"]["errors"], [], res_gal["gate2"])
            _, nodes_gal, bonds_gal = _parse_frag_graph(p_gal)
            # Every axial C-O bond going straight UP (C4-OH in 4C1 Galp) must have |dx| < 0.1 pt
            up_oh_dxs = [
                abs(nodes_gal[bd["e"]]["x"] - nodes_gal[bd["b"]]["x"])
                for bd in bonds_gal
                if {nodes_gal[bd["b"]]["el"], nodes_gal[bd["e"]]["el"]} == {6, 8}
                and (
                    (nodes_gal[bd["e"]]["el"] == 8 and nodes_gal[bd["e"]]["y"] < nodes_gal[bd["b"]]["y"] - 15.0)
                    or (nodes_gal[bd["b"]]["el"] == 8 and nodes_gal[bd["b"]]["y"] < nodes_gal[bd["e"]]["y"] - 15.0)
                )
            ]
            self.assertTrue(up_oh_dxs, "Expected an axial UP C4-OH bond on alpha-D-Galp")
            self.assertLess(min(up_oh_dxs), 0.1, f"C4 axial bond drifted from vertical: {up_oh_dxs}")

            # 5. explicit_heteroatom_me=True displays explicit Me labels on N-methyls
            ir_dma = ir_from_smiles("CN(C)c1ccccc1")
            p_dma = tdp / "dma_me.cdxml"
            res_dma = draw_from_ir(
                ir_dma,
                p_dma,
                intent={"explicit_heteroatom_me": True},
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res_dma["ok"], res_dma)
            self.assertTrue(res_dma["gate1"][0]["ok"], res_dma["gate1"])
            self.assertEqual(res_dma["gate2"]["errors"], [], res_dma["gate2"])
            _, nodes_dma, _ = _parse_frag_graph(p_dma)
            me_count = sum(1 for nd in nodes_dma.values() if nd["text"] == "Me")
            self.assertEqual(me_count, 2, f"Expected 2 explicit Me labels on NMe2, got {me_count}")

            # 6. fishhook curved arrow standoff
            ir_br = ir_from_smiles("CCBr")
            p_fh = tdp / "fishhook.cdxml"
            res_fh = draw_from_ir(
                ir_br,
                p_fh,
                intent={
                    "annotations": [
                        {
                            "kind": "fishhook",
                            "from_atom": "a1",
                            "to_atom": "a2",
                            "curvature": 0.4,
                        }
                    ]
                },
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res_fh["ok"], res_fh)
            root_fh, nodes_fh, _ = _parse_frag_graph(p_fh)
            bl_fh = float(root_fh.attrib["BondLength"])
            arrows_fh = root_fh.findall(".//arrow")
            self.assertEqual(len(arrows_fh), 1)
            arr_el = arrows_fh[0]
            self.assertIn(arr_el.attrib.get("ArrowheadHead"), ("HalfLeft", "HalfRight"))
            tx, ty = (float(v) for v in arr_el.attrib["Tail3D"].split()[:2])
            hx, hy = (float(v) for v in arr_el.attrib["Head3D"].split()[:2])
            # Tail and Head must stand off from all atom coordinates by >= 0.20 * BL
            min_tail_d = min(math.hypot(tx - nd["x"], ty - nd["y"]) for nd in nodes_fh.values())
            min_head_d = min(math.hypot(hx - nd["x"], hy - nd["y"]) for nd in nodes_fh.values())
            self.assertGreaterEqual(min_tail_d, 0.20 * bl_fh)
            self.assertGreaterEqual(min_head_d, 0.20 * bl_fh)


class TestV050PoseSeedStoichAndMcpWorkbench(unittest.TestCase):
    def test_pose_seed_reaction_chain_zero_drift(self) -> None:
        """PoseSeed locks reaction-chain pose across donor -> oxocarbenium -> product with 0-deg core drift."""
        donor = ir_from_smiles("CO[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="d")
        oxo = ir_from_smiles("C1=[O+][C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="o")
        prod = ir_from_smiles("CCO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="p")
        intent = DisplayIntent.from_dict(
            {
                "style_pack": "thesis_minimal",
                "inherit_pose": True,
                "scene": {
                    "kind": "reaction",
                    "arrows": [
                        {"reagent": "TfOH"},
                        {"reagent": "EtOH"},
                    ],
                },
            }
        )
        scene = assemble_scene([donor, oxo, prod], intent)
        self.assertEqual(len(scene.molecules), 3)
        angles = [measure_core_angle_deg_30(m.nodes, m.bonds) for m in scene.molecules]
        self.assertTrue(all(a is not None for a in angles), angles)
        self.assertEqual(angles[0], angles[1], f"Donor -> oxo pose drifted: {angles}")
        self.assertEqual(angles[0], angles[2], f"Donor -> product pose drifted: {angles}")

        with tempfile.TemporaryDirectory() as td:
            out_p = Path(td) / "pose_chain.cdxml"
            res = draw_from_ir([donor, oxo, prod], out_p, intent=intent, emit_svg=False, emit_png=False)
            self.assertTrue(res["ok"], res)
            self.assertTrue(all(g["ok"] for g in res["gate1"]), res["gate1"])
            self.assertEqual(res["gate2"]["errors"], [], res["gate2"])

    def test_chem_stoich_exact_mass_and_4dec_hrms_adducts(self) -> None:
        """chem_stoich returns exact_mass and 4-decimal HRMS adducts ([M+H]+, [M+Na]+, [M+NH4]+, [M-H]-, [M+Cl]-)."""
        aspirin_smi = "CC(=O)Oc1ccccc1C(=O)O"
        res = compute_stoichiometry(
            [{"name": "Aspirin", "role": "limiting", "smiles": aspirin_smi, "mmol": 1.0}]
        )
        self.assertTrue(res["ok"], res)
        entry = res["entries"][0]
        mol = Chem.MolFromSmiles(aspirin_smi)
        assert mol is not None
        raw_exact = float(rdMolDescriptors.CalcExactMolWt(mol))
        e_mass = 0.00054858
        self.assertAlmostEqual(entry["exact_mass"], round(raw_exact, 4), places=4)
        hrms = entry["hrms"]
        self.assertIsInstance(hrms, dict)
        expected = {
            "[M+H]+": round(raw_exact + 1.007825032 - e_mass, 4),
            "[M+Na]+": round(raw_exact + 22.98976928 - e_mass, 4),
            "[M+NH4]+": round(raw_exact + 14.003074005 + 4.0 * 1.007825032 - e_mass, 4),
            "[M-H]-": round(raw_exact - (1.007825032 - e_mass), 4),
            "[M+Cl]-": round(raw_exact + 34.96885268 + e_mass, 4),
        }
        self.assertEqual(set(hrms.keys()), set(expected.keys()))
        for k, exp_v in expected.items():
            self.assertAlmostEqual(hrms[k], exp_v, places=4, msg=f"HRMS mismatch for {k}")

    def test_mcp_draw_workbench_schema_and_dispatch(self) -> None:
        """MCP draw_workbench advertises auto/custom presets, executes ops cleanly, and rejects bogus params."""
        if importlib.util.find_spec("mcp") is not None:
            from mcp.types import ListToolsRequest

            srv = create_server()
            handler = srv.request_handlers[ListToolsRequest]
            res_tools = asyncio.run(handler(ListToolsRequest(method="tools/list")))
            names = {t.name: t for t in res_tools.root.tools}
            self.assertGreaterEqual(len(names), 7)
            self.assertIn("draw_workbench", names)
            props = names["draw_workbench"].inputSchema["properties"]
            self.assertEqual(props["preset"]["enum"][0], "auto")
            self.assertEqual(props["preset"]["enum"][-1], "custom")

        with tempfile.TemporaryDirectory() as td:
            out_p = Path(td) / "mcp_wb.cdxml"
            res = dispatch_tool(
                "draw_workbench",
                {
                    "preset": "thesis_a4",
                    "out_cdxml": str(out_p),
                    "emit_cdx": True,
                    "emit_png": True,
                    "emit_svg": False,
                    "ops": [
                        {"op": "stamp", "smiles_or_template": "c1ccccc1", "as": "a"},
                        {"op": "stamp", "smiles_or_template": "Brc1ccccc1", "as": "b"},
                        {"op": "place", "mol": "a", "x": 0, "y": 0, "as": "ha"},
                        {"op": "step", "src": "ha", "mol": "b", "above": "Br2", "as": "hb"},
                    ],
                },
            )
            self.assertTrue(res["ok"], res)
            self.assertAlmostEqual(res["width_pt"], 1300.0, places=2)
            self.assertTrue(Path(res["cdxml"]).is_file())
            self.assertTrue(Path(res["cdx"]).is_file())
            self.assertTrue(Path(res["png"]).is_file())

        bad_preset = dispatch_tool("draw_workbench", {"preset": "nonexistent", "ops": [{"op": "stamp", "smiles": "CCO"}]})
        self.assertFalse(bad_preset["ok"])
        bad_key = dispatch_tool("draw_workbench", {"bogus": True})
        self.assertFalse(bad_key["ok"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
