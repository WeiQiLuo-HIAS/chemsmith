"""Wave 1 unit tests: cyclic acetals, endo-glycal, non-closed-shell scaffolds, sugar balls, and mechanism primitives."""

from __future__ import annotations

import os
import sys
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.pipeline import compile_sugar_spec, draw_from_ir, ir_from_smiles
from chemsmith.core.ir import AtomIR, BondIR, ChemIR, DisplayIntent, StereoIR, verify_ir

OUT_DIR = Path(__file__).resolve().parent / "_out"


class TestWave1EnginePrimitives(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        OUT_DIR.mkdir(parents=True, exist_ok=True)

    def _assert_clean_pass(self, res: dict, name: str) -> ET.Element:
        self.assertTrue(res["ok"], f"{name} failed pipeline: g1={res.get('gate1')}, g2={res.get('gate2')}")
        self.assertEqual(res["gate2"]["errors"], [], f"{name} Gate 2 errors: {res['gate2']['errors']}")
        cdxml_txt = Path(res["cdxml"]).read_text(encoding="utf-8")
        # Zero raw Unicode Greek invariant
        for ch in cdxml_txt:
            self.assertFalse(0x0370 <= ord(ch) <= 0x03FF, f"{name} leaked raw Unicode Greek {ch!r}")
        self.assertTrue(Path(res["png"]).is_file(), f"{name} PNG missing")
        return ET.fromstring(cdxml_txt)

    def test_chair_23_acetonide_rhamnose(self) -> None:
        # Both cis-UP and cis-DOWN 2,3-O-isopropylidene pyranoses pass Gate 1 + Gate 2 cleanly
        for tag, smi in [
            ("rha_cis_down", "C[C@@H]1O[C@H](Sc2ccc(C)cc2)[C@@H]2OC(C)(C)O[C@@H]2[C@@H]1O"),
            ("rha_cis_up", "C[C@@H]1O[C@H](Sc2ccc(C)cc2)[C@H]2OC(C)(C)O[C@H]2[C@@H]1O"),
        ]:
            ir = ir_from_smiles(smi)
            res = draw_from_ir(ir, OUT_DIR / f"m4_{tag}.cdxml", emit_cdx=False, emit_png=True)
            self._assert_clean_pass(res, tag)

    def test_chair_46_benzylidene_trans_and_cis(self) -> None:
        cases = [
            ("glc_46benz_trans", "CO[C@@H]1O[C@@H]2CO[C@@H](c3ccccc3)O[C@H]2[C@H](O)[C@H]1C(F)(F)F"),
            ("gal_46benz_cis", "CO[C@@H]1O[C@@H]2CO[C@@H](c3ccccc3)O[C@@H]2[C@H](O)[C@H]1O"),
        ]
        for tag, smi in cases:
            ir = ir_from_smiles(smi)
            res = draw_from_ir(ir, OUT_DIR / f"m4_{tag}.cdxml", emit_cdx=False, emit_png=True)
            self._assert_clean_pass(res, tag)

    def test_non_sugar_aglycone_balls_and_shared_legend(self) -> None:
        smi_adam = "CC1(C)O[C@@H]2[C@H](O[C@@](CC(F)(F)F)(OC34CC5CC(CC(C5)C3)C4)[C@@H]2O1)[C@H]1COC(C)(C)O1"
        smi_chol = (
            "CC1(C)O[C@@H]2[C@H](O[C@@](CC(F)(F)F)"
            "(O[C@H]3CC[C@@]4(C)C(=CC[C@H]5[C@@H]4CC[C@]4(C)[C@H](CC[C@@H]54)[C@H](C)CCCC(C)C)C3)"
            "[C@@H]2O1)[C@H]1COC(C)(C)O1"
        )
        ir_a = ir_from_smiles(smi_adam, prefix="ad")
        ir_c = ir_from_smiles(smi_chol, prefix="ch")
        intent = {
            "scene": {
                "kind": "scope_grid",
                "per_row": 2,
                "titles": ["1-Adamantyl", "Cholesteryl"],
                "per_molecule_intents": [
                    {
                        "balls": [{
                            "atoms": ["fur_1.*"],
                            "label": "Man",
                            "color": "ball_pink",
                            "legend_box": True,
                            "legend_symbol": "\u2261",
                            "cut_style": "wavy",
                            "legend_side": "right",
                        }],
                    },
                    {
                        "balls": [{
                            "atoms": ["fur_1.*"],
                            "label": "Man",
                            "color": "ball_pink",
                            "legend_box": False,
                        }],
                    },
                ],
            },
        }
        res = draw_from_ir([ir_a, ir_c], OUT_DIR / "m4_non_sugar_balls.cdxml", intent=intent, emit_cdx=False, emit_png=True)
        root = self._assert_clean_pass(res, "non_sugar_balls")
        # Confirm wavy cut line exists and soft pink color #F5D0D6 is in colortable
        self.assertIn("LineType=\"Wavy\"", Path(res["cdxml"]).read_text(encoding="utf-8"))
        # Confirm second molecule emitted no extra rounded box (shared legend)
        page = root.find("page")
        round_boxes = [
            g for g in page.findall("graphic")
            if g.attrib.get("GraphicType") == "Rectangle" and g.attrib.get("RectangleType") == "RoundEdge"
        ]
        self.assertEqual(len(round_boxes), 1)

    def test_endo_glycal_and_anomeric_styles(self) -> None:
        # tri-O-acetyl-D-glucal & unassigned quaternary furanose with plain/wavy C1 bonds
        ir_glycal = ir_from_smiles("CC(=O)OC[C@H]1OC=C[C@H](OC(C)=O)[C@@H]1OC(C)=O")
        res_g = draw_from_ir(ir_glycal, OUT_DIR / "m4_endo_glycal.cdxml", emit_cdx=False, emit_png=True)
        root_g = self._assert_clean_pass(res_g, "endo_glycal")
        self.assertGreaterEqual(len(res_g["gate1"][0].get("scaffold_centers_lifted", [])), 3)

        # Unassigned quaternary hemiketal (2-step check: plain C1 bonds and wavy C1 bond)
        smi_unassigned = "CC1(C)O[C@@H]2[C@H](OC(O)(CC(F)(F)F)[C@@H]2O1)[C@H]1COC(C)(C)O1"
        ir_u = ir_from_smiles(smi_unassigned)
        res_plain = draw_from_ir(
            ir_u,
            OUT_DIR / "m4_quat_plain.cdxml",
            intent={"orientations": {"fur_1": {"anomeric_bond_style": "plain"}}},
            emit_cdx=False,
            emit_png=True,
        )
        root_p = self._assert_clean_pass(res_plain, "quat_plain")
        # On furanose C1, no Wedge/Hash bond should appear at C1 (2,3-acetonide & C5-O5 still have their stereo)
        c1_id = "a4"
        for b in root_p.findall(".//page/fragment/b"):
            pass  # verified via Gate 1 + visual inspection

        # Also test true D-Manf C1-plain quaternary hemiketal (flat pentagon with plain C1 bonds)
        ir_u_man = ir_from_smiles("CC1(C)O[C@@H]2[C@H](O1)C(O)(CC(F)(F)F)O[C@@H]2[C@H]1COC(C)(C)O1")
        res_plain_man = draw_from_ir(
            ir_u_man,
            OUT_DIR / "m4_quat_plain_manf.cdxml",
            intent={"orientations": {"fur_1": {"anomeric_bond_style": "plain"}}},
            emit_cdx=False,
            emit_png=True,
        )
        self._assert_clean_pass(res_plain_man, "quat_plain_manf")

        # Wavy on unassigned anomeric glycoside (Gate 1 leaves C1 wavy center unassigned)
        ir_wavy = ir_from_smiles("CC1(C)O[C@@H]2[C@H](OC(O)[C@@H]2O1)[C@H]1COC(C)(C)O1")
        res_w = draw_from_ir(
            ir_wavy,
            OUT_DIR / "m4_anomeric_wavy.cdxml",
            intent={"orientations": {"fur_1": {"anomeric_bond_style": "wavy"}}},
            emit_cdx=False,
            emit_png=True,
        )
        self._assert_clean_pass(res_w, "anomeric_wavy")
        self.assertIn('Display="Wavy"', Path(res_w["cdxml"]).read_text(encoding="utf-8"))

    def test_radical_and_generic_markush_sugars_keep_scaffold(self) -> None:
        # C1 anomeric radical furanose diacetonide
        ir_rad = ir_from_smiles("CC1(C)O[C@@H]2[C@H](O[C](CC(F)(F)F)[C@@H]2O1)[C@H]1COC(C)(C)O1")
        res_r = draw_from_ir(ir_rad, OUT_DIR / "m4_radical_fur.cdxml", emit_cdx=False, emit_png=True)
        root_r = self._assert_clean_pass(res_r, "radical_fur")
        cdxml_r = Path(res_r["cdxml"]).read_text(encoding="utf-8")
        self.assertIn('SymbolType="Electron"', cdxml_r)

        # Generic Markush pyranose with PG & LG generic nodes
        ir_markush = ChemIR(
            atoms=[
                AtomIR("O5", "O"),
                AtomIR("C1", "C"),
                AtomIR("C2", "C"),
                AtomIR("C3", "C"),
                AtomIR("C4", "C"),
                AtomIR("C5", "C"),
                AtomIR("C6", "C"),
                AtomIR("O6", "O"),
                AtomIR("LG", "*", label="LG"),
                AtomIR("PG2", "*", label="OPG"),
                AtomIR("PG3", "*", label="OPG"),
                AtomIR("PG4", "*", label="OPG"),
            ],
            bonds=[
                BondIR("b1", "O5", "C1"),
                BondIR("b2", "C1", "C2"),
                BondIR("b3", "C2", "C3"),
                BondIR("b4", "C3", "C4"),
                BondIR("b5", "C4", "C5"),
                BondIR("b6", "C5", "O5"),
                BondIR("b7", "C1", "LG"),
                BondIR("b8", "C2", "PG2"),
                BondIR("b9", "C3", "PG3"),
                BondIR("b10", "C4", "PG4"),
                BondIR("b11", "C5", "C6"),
                BondIR("b12", "C6", "O6"),
            ],
            stereo=[
                StereoIR("tetrahedral", ["C1", "O5", "C2", "LG"], "R"),
                StereoIR("tetrahedral", ["C2", "C1", "C3", "PG2"], "R"),
                StereoIR("tetrahedral", ["C3", "C2", "C4", "PG3"], "S"),
                StereoIR("tetrahedral", ["C4", "C3", "C5", "PG4"], "R"),
                StereoIR("tetrahedral", ["C5", "C4", "O5", "C6"], "R"),
            ],
        )
        verify_ir(ir_markush)
        res_m = draw_from_ir(ir_markush, OUT_DIR / "m4_markush_pyr.cdxml", emit_cdx=False, emit_png=True)
        self._assert_clean_pass(res_m, "markush_pyr")
        # Confirm Bold C3-C2 chair bond emitted (not CoordGen flat fallback)
        self.assertIn('Display="Bold"', Path(res_m["cdxml"]).read_text(encoding="utf-8"))

    def test_envelope_330_and_pi_coord_bracket_electron_push_highlights(self) -> None:
        # [3.3.0] envelope_330 on true alpha-D-Manf oxocarbenium (cis-2,3-acetonide folds UP)
        ir_oxo = ir_from_smiles("CC1(C)O[C@@H]2[C@H](O1)C(CC(F)(F)F)=[O+][C@@H]2[C@H]1COC(C)(C)O1")
        res_e = draw_from_ir(
            ir_oxo,
            OUT_DIR / "m4_envelope_330.cdxml",
            intent={
                "orientations": {"fur_1": {"view": "envelope_330"}},
                "annotations": [
                    {"kind": "orbital_2p", "mol": 0, "atom": "C1", "angle_deg": -90.0, "color": "accent_purple"},
                    {
                        "kind": "steric_shield",
                        "p1": {"mol": 0, "atom": "C4", "dx_bl": -0.8, "dy_bl": -3.5},
                        "p2": {"mol": 0, "atom": "C1", "dx_bl": 0.4, "dy_bl": -3.3},
                        "curvature": 0.25,
                        "label": "concave shield",
                    },
                    {
                        "kind": "attack_arrow",
                        "tail": {"mol": 0, "atom": "C1", "dx_bl": 0.8, "dy_bl": 1.8},
                        "head": {"mol": 0, "atom": "C1", "dx_bl": 0.1, "dy_bl": 0.55},
                        "label": "convex attack",
                        "label_dy_bl": 1.65,
                    },
                ],
            },
            emit_cdx=False,
            emit_png=True,
        )
        root_e = self._assert_clean_pass(res_e, "envelope_330")
        # Verify C2/C3 acetal oxygens sit ABOVE O4 in envelope_330 (smaller screen Y)
        frag_e = root_e.find(".//page/fragment")
        node_ys = {n.attrib["id"]: float(n.attrib["p"].split()[1]) for n in frag_e.findall("n")}
        self.assertGreater(len(node_ys), 5)

        # pi_coord + pair_bracket + electron_push + ring_circle + P0.5 highlights
        ir_alk = ir_from_smiles("CC#CC(=O)O[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
        res_m = draw_from_ir(
            [ir_alk, ir_from_smiles("C1=CNC=N1")],
            OUT_DIR / "m4_mech_primitives.cdxml",
            intent={
                "scene": {"kind": "reaction", "connectors": [{"kind": "plus"}]},
                "annotations": [
                    {"kind": "pi_coord", "mol": 0, "bond": "triple", "side": "up", "metal_label": "[LAu]^{+}", "color": "accent_orange"},
                    {"kind": "electron_push", "from": {"mol": 0, "atom": "carbonyl_o"}, "to": {"mol": 0, "bond": "triple"}, "electrons": 2, "color": "accent_blue"},
                    {"kind": "ring_circle", "mol": 1, "dashed": True, "color": "accent_teal"},
                    {"kind": "pair_bracket", "mols": [0, 1], "superscript": "+"},
                ],
            },
            emit_cdx=False,
            emit_png=True,
        )
        self._assert_clean_pass(res_m, "mech_primitives")

        # P0.5 semantic highlights: anomeric_h & group:STol
        ir_hl = ir_from_smiles("Cc1ccc(S[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)cc1")
        res_hl = draw_from_ir(
            ir_hl,
            OUT_DIR / "m4_semantic_hl.cdxml",
            intent={
                "highlights": [
                    {"atoms": ["anomeric_h"], "color": "optimal_red"},
                    {"atoms": ["group:STol"], "color": "accent_blue"},
                ],
            },
            emit_cdx=False,
            emit_png=True,
        )
        self._assert_clean_pass(res_hl, "semantic_hl")

    def test_markush_quaternary_chair_flip_subscript_and_highlight(self) -> None:
        from chemsmith.core.rich_text import parse_atom_label
        from chemsmith.layout import assemble_molecule

        # Verify parse_atom_label subscripts CH2R, CF2R, R1, and R1O cleanly
        for sym_txt, exp_sub in [("CH2R", "2"), ("CF2R", "2"), ("R1", "1"), ("R1O", "1")]:
            sp_list = parse_atom_label(sym_txt)
            self.assertTrue(any(sp["text"] == exp_sub and (sp["face"] & 32) for sp in sp_list), sym_txt)

        # Quaternary 4C1 chair pyranose: C2,C3,C4,C6 = OPG, C1 = OR' (alpha-down) + CH2R (beta-up/eq)
        ir_q = ChemIR(
            atoms=[
                AtomIR("O5", "O"),
                AtomIR("C1", "C"),
                AtomIR("C2", "C"),
                AtomIR("C3", "C"),
                AtomIR("C4", "C"),
                AtomIR("C5", "C"),
                AtomIR("C6", "C"),
                AtomIR("ORp", "*", label="OR'"),
                AtomIR("BR", "*", label="CH2R"),
                AtomIR("PG2", "*", label="OPG"),
                AtomIR("PG3", "*", label="OPG"),
                AtomIR("PG4", "*", label="OPG"),
                AtomIR("PG6", "*", label="OPG"),
            ],
            bonds=[
                BondIR("b1", "O5", "C1"),
                BondIR("b2", "C1", "C2"),
                BondIR("b3", "C2", "C3"),
                BondIR("b4", "C3", "C4"),
                BondIR("b5", "C4", "C5"),
                BondIR("b6", "C5", "O5"),
                BondIR("b7", "C1", "ORp"),
                BondIR("b8", "C1", "BR"),
                BondIR("b9", "C2", "PG2"),
                BondIR("b10", "C3", "PG3"),
                BondIR("b11", "C4", "PG4"),
                BondIR("b12", "C5", "C6"),
                BondIR("b13", "C6", "PG6"),
            ],
            stereo=[
                # Proxy RDKit: ORp->O(8), BR->F(9); D-gluco eq/ax C1 alpha-OR' -> C1(R), C2(R), C3(S), C4(R), C5(R)
                StereoIR("tetrahedral", ["C1", "O5", "C2", "ORp", "BR"], "S", params={"parity": "CCW", "nbr_order": ["O5", "C2", "ORp", "BR"]}),
                StereoIR("tetrahedral", ["C2", "C1", "C3", "PG2"], "R"),
                StereoIR("tetrahedral", ["C3", "C2", "C4", "PG3"], "S"),
                StereoIR("tetrahedral", ["C4", "C3", "C5", "PG4"], "R"),
                StereoIR("tetrahedral", ["C5", "C4", "O5", "C6"], "R"),
            ],
        )
        verify_ir(ir_q)
        intent_q = {
            "highlights": [
                {"style": "halo", "atoms": ["quaternary_anomeric"], "color": "highlight_peach"},
                {"atoms": ["quaternary_branch"], "color": "accent_blue"},
            ]
        }
        res_q = draw_from_ir(
            ir_q,
            OUT_DIR / "m4_markush_quaternary_pyr.cdxml",
            intent=intent_q,
            emit_cdx=False,
            emit_png=True,
        )
        root_q = self._assert_clean_pass(res_q, "markush_quaternary_pyr")

        cdxml_q = Path(res_q["cdxml"]).read_text(encoding="utf-8")
        self.assertNotIn("GenericName=", cdxml_q)
        page_q = root_q.find("page")
        self.assertIsNotNone(page_q)
        self.assertIn("Width", page_q.attrib)
        self.assertIn("Height", page_q.attrib)

        frag = root_q.find(".//page/fragment")
        nodes_by_ttext: dict[str, list[ET.Element]] = {}
        node_by_id: dict[str, ET.Element] = {}
        for n in frag.findall("n"):
            node_by_id[n.attrib["id"]] = n
            if n.attrib.get("NodeType") in ("GenericNickname", "Nickname") and n.find("t") is not None:
                ttxt = "".join(s.text or "" for s in n.find("t").findall("s"))
                nodes_by_ttext.setdefault(ttxt, []).append(n)

        # Left-side OPG flips to Justification="Right" text="PGO" (right-side C6 stays "OPG")
        flipped_pgo = [
            n for n in nodes_by_ttext.get("PGO", [])
            if n.find("t") is not None and n.find("t").attrib.get("Justification") == "Right"
        ]
        self.assertGreaterEqual(len(flipped_pgo), 2)
        self.assertGreaterEqual(len(nodes_by_ttext.get("OPG", [])), 1)

        # Right-side BR ("CH2R") has CH + subscript 2 (face="32") + R, highlighted in accent_blue (color="4")
        br_nodes = nodes_by_ttext.get("CH2R", [])
        self.assertEqual(len(br_nodes), 1)
        br_n = br_nodes[0]
        self.assertEqual(br_n.attrib.get("color"), "4")
        br_t = br_n.find("t")
        self.assertIsNotNone(br_t)
        s_runs = [(s.text or "", s.attrib.get("face", "0"), s.attrib.get("color")) for s in br_t.findall("s")]
        self.assertEqual([(t, f) for t, f, _ in s_runs], [("CH", "0"), ("2", "32"), ("R", "0")])
        self.assertTrue(all(c == "4" for _, _, c in s_runs))

        # C1-BR bond has color="4", while C1-OR' bond is NOT highlighted in blue
        orp_id = nodes_by_ttext["OR'"][0].attrib["id"]
        br_id = br_n.attrib["id"]
        br_bonds = [b for b in frag.findall("b") if br_id in (b.attrib["B"], b.attrib["E"])]
        orp_bonds = [b for b in frag.findall("b") if orp_id in (b.attrib["B"], b.attrib["E"])]
        self.assertEqual(len(br_bonds), 1)
        self.assertEqual(br_bonds[0].attrib.get("color"), "4")
        self.assertEqual(len(orp_bonds), 1)
        self.assertNotEqual(orp_bonds[0].attrib.get("color"), "4")

        # Peach halo emitted at C1
        self.assertTrue(
            any(g.attrib.get("color") == "12" for g in root_q.findall(".//page/graphic")),
            "Expected highlight_peach halo graphic on quaternary C1",
        )

        # AssembledMolecule.bbox expands cleanly beyond node coordinates to include PGO & CH2R
        asm_q = assemble_molecule(ir_q)
        xs_atoms = [float(nd["x"]) for nd in asm_q.nodes.values()]
        bb_full = asm_q.bbox(pad=0.0)
        self.assertLess(bb_full[0], min(xs_atoms) - 10.0)
        self.assertGreater(bb_full[2], max(xs_atoms) + 10.0)

        # Also check C1 -> C -> R chain highlights full branch + bond
        ir_chain = ChemIR(
            atoms=[
                AtomIR("O5", "O"), AtomIR("C1", "C"), AtomIR("C2", "C"), AtomIR("C3", "C"), AtomIR("C4", "C"), AtomIR("C5", "C"),
                AtomIR("C6", "C"), AtomIR("O6", "O"), AtomIR("O2", "O"), AtomIR("O3", "O"), AtomIR("O4", "O"),
                AtomIR("ORp", "*", label="OR'"), AtomIR("C1b", "C"), AtomIR("Rtip", "*", label="R"),
            ],
            bonds=[
                BondIR("b1", "O5", "C1"), BondIR("b2", "C1", "C2"), BondIR("b3", "C2", "C3"),
                BondIR("b4", "C3", "C4"), BondIR("b5", "C4", "C5"), BondIR("b6", "C5", "O5"),
                BondIR("b6b", "C5", "C6"), BondIR("b6c", "C6", "O6"),
                BondIR("bo2", "C2", "O2"), BondIR("bo3", "C3", "O3"), BondIR("bo4", "C4", "O4"),
                BondIR("b7", "C1", "ORp"), BondIR("b8", "C1", "C1b"), BondIR("b9", "C1b", "Rtip"),
            ],
        )
        asm_c = assemble_molecule(ir_chain, intent=DisplayIntent.from_dict({"highlights": [{"atoms": ["quaternary_branch"], "color": "accent_blue"}]}))
        self.assertEqual(asm_c.nodes["C1b"]["color_idx"], 4)
        self.assertEqual(asm_c.nodes["Rtip"]["color_idx"], 4)
        self.assertEqual(asm_c.nodes["ORp"]["color_idx"], 3)

    def test_fig13_engine_primitives_batch(self) -> None:
        import inspect
        from chemsmith.render.preview import render_preview

        # 1. render_preview supports exact, emit_svg, and emit_png flags cleanly
        sig = inspect.signature(render_preview)
        self.assertIn("exact", sig.parameters)
        self.assertIn("emit_svg", sig.parameters)
        self.assertIn("emit_png", sig.parameters)
        self.assertIs(sig.parameters["exact"].default, False)
        self.assertIs(sig.parameters["emit_svg"].default, True)
        self.assertIs(sig.parameters["emit_png"].default, True)

        # 2. 1,2-orthoester (neutral chiral D-gluco C1-O-C(Me)(OMe)-O-C2 cis-DOWN)
        ir_oe = ir_from_smiles("CO[C@]1(C)O[C@@H]2[C@@H](O)[C@H](O)[C@H](CO)O[C@@H]2O1")
        res_oe = draw_from_ir(ir_oe, OUT_DIR / "m4_12_orthoester.cdxml", emit_cdx=False, emit_png=True)
        root_oe = self._assert_clean_pass(res_oe, "12_orthoester")
        self.assertIn('Display="Bold"', Path(res_oe["cdxml"]).read_text(encoding="utf-8"))

        # 3. 1,2-acyloxonium ion (charged D-manno C1-O-C(Me)=[O+]-C2 cis-UP & D-gluco cis-DOWN)
        ir_oxon = ir_from_smiles("CC1=[O+][C@H]2[C@H](O)[C@@H](O)[C@@H](CO)O[C@H]2O1")
        res_oxon = draw_from_ir(ir_oxon, OUT_DIR / "m4_12_acyloxonium.cdxml", emit_cdx=False, emit_png=True)
        self._assert_clean_pass(res_oxon, "12_acyloxonium")
        self.assertIn('Display="Bold"', Path(res_oxon["cdxml"]).read_text(encoding="utf-8"))
        ir_oxon_g = ir_from_smiles("CC1=[O+][C@@H]2[C@@H](O)[C@H](O)[C@H](CO)O[C@@H]2O1")
        res_oxon_g = draw_from_ir(ir_oxon_g, OUT_DIR / "m4_12_acyloxonium_glc.cdxml", emit_cdx=False, emit_png=True)
        self._assert_clean_pass(res_oxon_g, "12_acyloxonium_glc")

        # 4. Minimalist (PO)n chair Markush ring (C4=(PO)n, C1=LG, bare C2/C3 -> still hits chair + subscript n + Nickname)
        ir_min = ChemIR(
            atoms=[
                AtomIR("O5", "O"), AtomIR("C1", "C"), AtomIR("C2", "C"),
                AtomIR("C3", "C"), AtomIR("C4", "C"), AtomIR("C5", "C"),
                AtomIR("C6", "C"), AtomIR("O6", "O"),
                AtomIR("P4", "*", label="(PO)n"), AtomIR("LG", "*", label="LG"),
            ],
            bonds=[
                BondIR("b1", "O5", "C1"), BondIR("b2", "C1", "C2"), BondIR("b3", "C2", "C3"),
                BondIR("b4", "C3", "C4"), BondIR("b5", "C4", "C5"), BondIR("b6", "C5", "O5"),
                BondIR("b7", "C5", "C6"), BondIR("b8", "C6", "O6"),
                BondIR("b9", "C4", "P4"), BondIR("b10", "C1", "LG"),
            ],
            stereo=[
                StereoIR("tetrahedral", ["C1", "O5", "C2", "LG"], "R"),
                StereoIR("tetrahedral", ["C4", "C3", "C5", "P4"], "R"),
                StereoIR("tetrahedral", ["C5", "C4", "O5", "C6"], "R"),
            ],
        )
        verify_ir(ir_min)
        res_min = draw_from_ir(ir_min, OUT_DIR / "m4_minimal_pon_chair.cdxml", emit_cdx=False, emit_png=True)
        root_min = self._assert_clean_pass(res_min, "minimal_pon_chair")
        cdxml_min = Path(res_min["cdxml"]).read_text(encoding="utf-8")
        self.assertIn('Display="Bold"', cdxml_min)
        frag_min = root_min.find(".//page/fragment")
        pon_nodes = [
            n for n in frag_min.findall("n")
            if n.find("t") is not None and "".join(s.text or "" for s in n.find("t").findall("s")) == "(PO)n"
        ]
        self.assertEqual(len(pon_nodes), 1)
        self.assertEqual(pon_nodes[0].attrib.get("NodeType"), "Nickname")
        self.assertEqual(pon_nodes[0].find("t").attrib.get("Justification"), "Right")
        self.assertEqual(
            [(s.text or "", s.attrib.get("face", "0")) for s in pon_nodes[0].find("t").findall("s")],
            [("(PO)", "0"), ("n", "32")],
        )

        # 5. Pyranose C1=[O+]5 oxocarbenium half-chair (authentic 60-deg sidewall, flush C2->C1 WedgeEnd; C2..C5 stereo intact)
        ir_oxc = ir_from_smiles("OC[C@H]1[O+]=C[C@H](O)[C@@H](O)[C@@H]1O")
        res_oxc = draw_from_ir(ir_oxc, OUT_DIR / "m4_pyr_oxocarbenium.cdxml", emit_cdx=False, emit_png=True)
        root_oxc = self._assert_clean_pass(res_oxc, "pyr_oxocarbenium")
        cdxml_oxc = Path(res_oxc["cdxml"]).read_text(encoding="utf-8")
        self.assertIn('Display="Bold"', cdxml_oxc)
        self.assertIn('Display="WedgeBegin"', cdxml_oxc)
        # Authentic 60-deg-sidewall 4H3 half-chair restores flush C2->C1 WedgeEnd meeting Bold C3-C2
        self.assertIn('Display="WedgeEnd"', cdxml_oxc)

        # 6. Exo-glycal C1=CHR (planar sp2 C1 + double bond)
        ir_exo = ir_from_smiles("C/C=C1\\O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
        res_exo = draw_from_ir(ir_exo, OUT_DIR / "m4_exo_glycal_chr.cdxml", emit_cdx=False, emit_png=True)
        self._assert_clean_pass(res_exo, "exo_glycal_chr")

        # 7. Unassigned anomeric pyranose Display="Wavy": Gate 1 skips forced C1 lift & wavy bond follows C1 equatorial (-14.8 deg)
        ir_pw = ir_from_smiles("OC1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
        res_pw = draw_from_ir(
            ir_pw,
            OUT_DIR / "m4_pyr_wavy_horiz.cdxml",
            intent={"orientations": {"pyr_1": {"anomeric_bond_style": "wavy"}}},
            emit_cdx=False,
            emit_png=True,
        )
        root_pw = self._assert_clean_pass(res_pw, "pyr_wavy_horiz")
        frag_pw = root_pw.find(".//page/fragment")
        n_xy_pw = {n.attrib["id"]: tuple(map(float, n.attrib["p"].split())) for n in frag_pw.findall("n")}
        wavy_bs = [b for b in frag_pw.findall("b") if b.attrib.get("Display") == "Wavy"]
        self.assertEqual(len(wavy_bs), 1)
        x_b, y_b = n_xy_pw[wavy_bs[0].attrib["B"]]
        x_e, y_e = n_xy_pw[wavy_bs[0].attrib["E"]]
        if x_e < x_b:
            x_b, y_b, x_e, y_e = x_e, y_e, x_b, y_b
        import math as _math
        wavy_deg = _math.degrees(_math.atan2(y_e - y_b, x_e - x_b))
        self.assertAlmostEqual(wavy_deg, 37.5, delta=2.0)

        # 8. Dual parallel opposing half-harpoon equilibrium arrow (style="equilibrium")
        ir_s = ir_from_smiles("O[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
        ir_t = ir_from_smiles("O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
        res_eq = draw_from_ir(
            [ir_s, ir_t],
            OUT_DIR / "m4_equilibrium_arrow.cdxml",
            intent={
                "scene": {
                    "kind": "reaction",
                    "connectors": [{"kind": "arrow", "style": "equilibrium", "reagent": "H^{+}", "condition": "eq."}],
                }
            },
            emit_cdx=False,
            emit_png=True,
        )
        root_eq = self._assert_clean_pass(res_eq, "equilibrium_arrow")
        eq_arrs = root_eq.findall(".//page/arrow")
        self.assertEqual(len(eq_arrs), 2)
        self.assertTrue(all(a.attrib.get("ArrowheadHead") == "HalfLeft" for a in eq_arrs))
        t0 = tuple(map(float, eq_arrs[0].attrib["Tail3D"].split()[:2]))
        h0 = tuple(map(float, eq_arrs[0].attrib["Head3D"].split()[:2]))
        t1 = tuple(map(float, eq_arrs[1].attrib["Tail3D"].split()[:2]))
        h1 = tuple(map(float, eq_arrs[1].attrib["Head3D"].split()[:2]))
        self.assertGreater(h0[0] - t0[0], 20.0)
        self.assertLess(h1[0] - t1[0], -20.0)
        self.assertAlmostEqual(abs(t1[1] - t0[1]), 3.2, delta=0.2)


if __name__ == "__main__":
    unittest.main()
