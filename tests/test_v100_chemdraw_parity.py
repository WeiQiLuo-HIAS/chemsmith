"""Comprehensive tests for ChemSmith v1.0.0 ChemDraw Full-Parity Dual-Use Engine (Stages 1-4)."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from chemsmith.chemdraw_tools import (
    add_bezier_curve,
    add_delocalized_ring,
    add_orbital,
    add_polymer_repeat,
    flip_double_bond,
    grow_acyclic_chain,
    invert_stereocenter,
    resolve_bond_crossings,
)
from chemsmith.surgical import compute_and_annotate_cip, extract_mol_anchors
from chemsmith.workbench.canvas import Canvas
from chemsmith.workbench.mol import Mol


class TestV100Stage1ChemDrawVectorTools(unittest.TestCase):
    def test_acyclic_chain_standalone_and_attached(self):
        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        r1 = grow_acyclic_chain(wb, length=8, origin_bl=(0.0, 0.0), terminal_group="CO2H", name="octanoic")
        self.assertTrue(r1["ok"])
        self.assertEqual(r1["chain_length"], 8)
        m_oct = wb.get("octanoic").mol
        self.assertEqual(len(m_oct._nodes), 8)

        wb.place(Mol.stamp("c1ccccc1", bond_length=wb.bond_length), at=(220.0, 0.0), name="ph")
        r2 = grow_acyclic_chain(wb, length=4, mol_name="ph", atom_ref=1, terminal_group="OH")
        self.assertTrue(r2["ok"])
        self.assertEqual(len(r2["added_node_ids"]), 4)
        self.assertEqual(len(wb.get("ph").mol._nodes), 10)

    def test_invert_stereocenter_and_flip_double_bond_ez(self):
        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        wb.place(Mol.stamp("C[C@H](N)C(=O)O", bond_length=wb.bond_length), at=(0.0, 0.0), name="ala")
        cip0 = compute_and_annotate_cip(wb, "ala", annotate=False)
        self.assertTrue(cip0["chiral_centers"])
        chiral_nid = cip0["chiral_centers"][0]["node_id"]
        orig_cip = cip0["chiral_centers"][0]["cip"]

        inv = invert_stereocenter(wb, "ala", chiral_nid)
        self.assertTrue(inv["ok"])
        self.assertTrue(inv["flipped_bonds"])
        self.assertIsNotNone(inv["cip"])
        self.assertNotEqual(inv["cip"], orig_cip)

        # Flip (E)-2-butene -> (Z)-2-butene
        wb.place(Mol.stamp("C/C=C/C", bond_length=wb.bond_length), at=(140.0, 0.0), name="butene")
        cip_e0 = compute_and_annotate_cip(wb, "butene", annotate=False)
        self.assertEqual(cip_e0["double_bonds"][0]["cip"], "(E)")
        dbl = [b for b in extract_mol_anchors(wb, "butene")["bonds"] if b["order"] == "2"][0]
        fl = flip_double_bond(wb, "butene", dbl["som"])
        self.assertTrue(fl["ok"])
        self.assertEqual(fl["ez"], "(Z)")

    def test_bond_crossings_orbitals_delocalized_rings_bezier_and_polymer(self):
        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        # Build a deliberately crossing 4-node X shape to test automatic CrossingBonds + flip_pair
        m_x = Mol.stamp("CCCC", bond_length=wb.bond_length)
        wb.place(m_x, at=(0.0, 0.0), name="cross_mol")
        lm = wb.get("cross_mol").mol
        nids = list(lm._nodes.keys())
        # Force bond 0 (n0-n1) and bond 2 (n2-n3) to strictly intersect in an X
        lm._nodes[nids[0]]["x"], lm._nodes[nids[0]]["y"] = 0.0, 0.0
        lm._nodes[nids[1]]["x"], lm._nodes[nids[1]]["y"] = 50.0, 50.0
        lm._nodes[nids[2]]["x"], lm._nodes[nids[2]]["y"] = 50.0, 0.0
        lm._nodes[nids[3]]["x"], lm._nodes[nids[3]]["y"] = 0.0, 50.0
        lm._bonds = [b for b in lm._bonds if {b["b"], b["e"]} != {nids[1], nids[2]}]

        cr1 = resolve_bond_crossings(wb, "cross_mol")
        self.assertTrue(cr1["ok"])
        self.assertEqual(cr1["crossing_count"], 1)
        over0 = cr1["crossings"][0]["over_bond"]
        under0 = cr1["crossings"][0]["under_bond"]
        cr2 = resolve_bond_crossings(wb, "cross_mol", flip_pair=(over0, under0))
        self.assertEqual(cr2["crossings"][0]["over_bond"], under0)
        self.assertEqual(cr2["crossings"][0]["under_bond"], over0)

        # Full orbital family + inscribed aromatic circle + delocalized pi arc + bezier + polymer repeat Mn
        wb.place(Mol.stamp("c1ccccc1", bond_length=wb.bond_length), at=(100.0, 0.0), name="benz")
        for okind in ("s", "p", "sp3", "dz2", "dxy"):
            self.assertTrue(add_orbital(wb, "benz", 1, kind=okind)["ok"])
        arom = add_delocalized_ring(wb, "benz", ring_id="R1", style="circle", strip_kekule=True)
        self.assertTrue(arom["ok"])

        wb.place(Mol.stamp("C=CC", bond_length=wb.bond_length), at=(200.0, 0.0), name="allyl")
        arc = add_delocalized_ring(wb, "allyl", style="dashed_arc", atom_refs=[1, 2, 3])
        self.assertTrue(arc["ok"])

        bz = add_bezier_curve(wb, [(0, 4), (2, 3.2), (4, 4.5), (6, 3.8)], color="#0F766E", dashed=True)
        self.assertTrue(bz["ok"])

        wb.place(Mol.stamp("CC", bond_length=wb.bond_length), at=(280.0, 0.0), name="pe_unit")
        poly = add_polymer_repeat(wb, "pe_unit", repeat_label="n", n_value=100)
        self.assertTrue(poly["ok"])
        self.assertIsNotNone(poly["estimated_mn"])
        self.assertGreater(poly["estimated_mn"], 2500.0)

        # Full CDXML + PNG render check
        out_xml = wb.to_cdxml_text()
        xml_txt = out_xml[0] if isinstance(out_xml, tuple) else str(out_xml)
        self.assertIn("CrossingBonds", xml_txt)
        from chemsmith.canvas.vector_doc import cdxml_text_to_vector_doc
        from chemsmith.render.png_renderer import render_png

        with tempfile.TemporaryDirectory() as td:
            p_png = Path(td) / "v100_s1.png"
            render_png(cdxml_text_to_vector_doc(xml_txt), p_png, width_px=960)
            self.assertTrue(p_png.read_bytes().startswith(b"\x89PNG"))


class TestV100Stage2ChemIntelAndBiopolymers(unittest.TestCase):
    def test_full_structure_checker_and_medicinal_properties(self):
        from chemsmith.chem_intel import check_structure_full, compute_chem_properties

        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        # 1. Flat undefined chiral center (alanine without stereo)
        wb.place(Mol.stamp("CC(N)C(=O)O", bond_length=wb.bond_length), at=(0.0, 0.0), name="flat_ala")
        # 2. Bent alkyne (deliberately bend terminal C of propyne by 60 deg)
        wb.place(Mol.stamp("CC#CC", bond_length=wb.bond_length), at=(140.0, 0.0), name="bent_alkyne")
        m_alk = wb.get("bent_alkyne").mol
        nids = list(m_alk._nodes.keys())
        m_alk._nodes[nids[0]]["y"] = float(m_alk._nodes[nids[0]]["y"]) + 28.0

        chk = check_structure_full(wb)
        self.assertTrue(chk["ok"])
        codes = {iss["code"] for iss in chk["issues"]}
        self.assertIn("UNDEFINED_STEREOCENTER", codes)
        self.assertIn("BENT_LINEAR_GROUP", codes)

        # Full medicinal chemistry properties on Aspirin
        props = compute_chem_properties("CC(=O)Oc1ccccc1C(=O)O")
        self.assertTrue(props["ok"])
        self.assertEqual(props["formula"], "C9H8O4")
        self.assertTrue(props["lipinski_pass"])
        self.assertTrue(props["veber_pass"])
        self.assertGreater(props["tpsa"], 50.0)
        self.assertIsNotNone(props["qed"])
        self.assertTrue(props["inchi"].startswith("InChI=1S/"))
        self.assertEqual(len(props["inchikey"]), 27)

    def test_reaction_atom_mapping_and_mol_sdf_inchi_roundtrip(self):
        from chemsmith.chem_intel import export_mol_sdf, import_inchi, import_mol_sdf, map_reaction_changes

        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        wb.place(Mol.stamp("Brc1ccccc1", bond_length=wb.bond_length), at=(0.0, 0.0), name="sm")
        wb.place(Mol.stamp("c1ccc(-c2ccccc2)cc1", bond_length=wb.bond_length), at=(140.0, 0.0), name="prod")
        mp = map_reaction_changes(wb, "sm", "prod", highlight=True)
        self.assertTrue(mp["ok"])
        self.assertGreaterEqual(mp["mapped_atom_count"], 6)
        self.assertGreaterEqual(len(mp["broken_bonds"]), 1)
        self.assertGreaterEqual(len(mp["formed_bonds"]), 1)

        with tempfile.TemporaryDirectory() as td:
            sdf_p = Path(td) / "rxn.sdf"
            exp = export_mol_sdf(wb, sdf_p, v3000=False)
            self.assertTrue(exp["ok"])
            self.assertEqual(exp["count"], 2)
            self.assertTrue(sdf_p.is_file() and "$$$$" in sdf_p.read_text(encoding="utf-8"))

            wb2 = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
            imp = import_mol_sdf(wb2, sdf_p)
            self.assertTrue(imp["ok"])
            self.assertEqual(imp["imported_count"], 2)

            # InChI roundtrip (ethanol)
            inc = import_inchi(wb2, "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", name="etoh", origin_bl=(0.0, 6.0))
            self.assertTrue(inc["ok"])
            self.assertEqual(inc["smiles"], "CCO")

    def test_biopolymers_capped_cyclic_peptides_and_dna_rna(self):
        from chemsmith.chem_intel import build_biopolymer

        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        r_cap = build_biopolymer(wb, "Ac-Ala-Gly-NH2", mode="structure", name="capped_pep")
        self.assertTrue(r_cap["ok"])
        self.assertEqual(r_cap["n_cap"], "Ac")
        self.assertEqual(r_cap["c_cap"], "NH2")

        r_cyc = build_biopolymer(wb, "cyclo(AGVP)", mode="structure", origin_bl=(8.0, 0.0), name="cyc_pep")
        self.assertTrue(r_cyc["ok"] and r_cyc["cyclic"])

        r_dna = build_biopolymer(wb, "5'-AT-3'", mode="structure", origin_bl=(0.0, 6.0), name="dna_at")
        self.assertTrue(r_dna["ok"])
        self.assertEqual(r_dna["kind"], "dna")

        r_rna = build_biopolymer(wb, "5'-AUCG-3'", mode="beads", origin_bl=(8.0, 6.0), name="rna_strand")
        self.assertTrue(r_rna["ok"])
        self.assertEqual(r_rna["kind"], "rna")
        self.assertEqual(r_rna["mode"], "beads")


class TestV100Stage3StylesheetsRenumberAndDispatch(unittest.TestCase):
    def test_14_official_stylesheets_proportional_rescaling_and_monochrome(self):
        from chemsmith.stylesheets import apply_stylesheet, list_stylesheets

        sheets = list_stylesheets()
        self.assertGreaterEqual(len(sheets), 14)

        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        h1 = wb.place(Mol.stamp("c1ccccc1O", bond_length=wb.bond_length), at=(0.0, 0.0), name="sm")
        h2 = wb.place(Mol.stamp("COc1ccccc1", bond_length=wb.bond_length), at=(140.0, 0.0), name="prod")
        wb.arrow(h1, h2, above="MeI, K2CO3", name="rxn1")
        old_span = wb.get("prod").bbox[0] - wb.get("sm").bbox[0]

        res = apply_stylesheet(wb, "acs_1996", rescale_geometry=True)
        self.assertTrue(res["ok"])
        self.assertAlmostEqual(wb.bond_length, 14.4, places=2)
        new_span = wb.get("prod").bbox[0] - wb.get("sm").bbox[0]
        # Distance between molecules must rescale proportionally with bond length!
        self.assertAlmostEqual(new_span / old_span, res["scale_ratio"], delta=0.05)

        # Monochrome SI turns colors to pure black
        wb.recolor("prod", "#1D4ED8")
        res_m = apply_stylesheet(wb, "monochrome_si", rescale_geometry=True)
        self.assertTrue(res_m["ok"] and res_m["monochrome"])
        self.assertEqual(wb.get("prod").mol.dominant_color().upper(), "#000000")

    def test_compound_auto_renumbering_and_cross_reference_sync(self):
        from chemsmith.stylesheets import renumber_compounds

        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        wb.place(Mol.stamp("c1ccccc1O", bond_length=wb.bond_length), at=(0.0, 0.0), name="m1")
        wb.place(Mol.stamp("COc1ccccc1", bond_length=wb.bond_length), at=(140.0, 0.0), name="m2")
        wb.place(Mol.stamp("COc1ccc(Br)cc1", bond_length=wb.bond_length), at=(280.0, 0.0), name="m3")
        # Deliberately out-of-order / skipped numbers (1, 5, missing)
        b1, b2 = wb.get("m1").bbox, wb.get("m2").bbox
        wb.text("**1**, 95%", at=(0.5 * (b1[0] + b1[2]), b1[3] + 12.0), name="c1")
        wb.text("**5**, 88%", at=(0.5 * (b2[0] + b2[2]), b2[3] + 12.0), name="c2")
        wb.text("Prepared from compound 5 in 2 steps", at=(100.0, -40.0), name="note_ref")

        rn = renumber_compounds(wb, start=1, create_missing=True, update_text_refs=True)
        self.assertTrue(rn["ok"])
        self.assertEqual(rn["count"], 3)
        self.assertEqual(rn["mapping"].get("5"), "2")
        self.assertEqual(rn["refs_updated"], 1)
        self.assertIn("2", wb.get("c2")._item.plain_text())
        self.assertIn("88%", wb.get("c2")._item.plain_text())
        self.assertIn("compound 2", wb.get("note_ref")._item.plain_text())

        # Lettered series (3a, 3b, 3c)
        rn_let = renumber_compounds(wb, series_prefix="3", style="lettered")
        self.assertEqual([e["new"] for e in rn_let["entries"]], ["3a", "3b", "3c"])

    def test_dual_use_dispatch_cs_do_and_mcp_app_rpc_v100_ops(self):
        from chemsmith.live import run_action_script
        from chemsmith.mcp_server import dispatch_tool

        with tempfile.TemporaryDirectory() as td:
            doc_p = Path(td) / "v100_e2e.csmith.json"
            r_do = run_action_script(
                """
                new paper
                chain 6 end=CO2H name=acid
                mol ar c1ccccc1 at=8,0
                aromcircle ar ring=R1
                orbital ar 1 kind=p
                renumber start=1 create=true
                stylesheet nature
                """,
                doc_path=doc_p,
                use_local_prefs=False,
            )
            self.assertTrue(r_do["ok"], r_do)

            chk = dispatch_tool("chem_app_rpc", {"action": "check_structure", "doc": str(doc_p)})
            self.assertTrue(chk["ok"])
            props = dispatch_tool("chem_app_rpc", {"action": "chem_properties", "doc": str(doc_p), "mol": "ar"})
            self.assertTrue(props["ok"])
            self.assertEqual(props["formula"], "C6H6")
            sheets = dispatch_tool("chem_app_rpc", {"action": "list_stylesheets"})
            self.assertTrue(sheets["ok"] and len(sheets["stylesheets"]) >= 14)

    def test_universal_connect_card_and_demo_disclaimer(self):
        from chemsmith.desktop_app import DEMO_BANNER_PREFIX, _ConnectDragTile
        from chemsmith.shell_hub import write_canvas_connect_card

        with tempfile.TemporaryDirectory() as td:
            home_p = Path(td) / "home"
            doc_p = Path(td) / "demo_canvas.csmith.json"
            doc_p.write_text("{}", encoding="utf-8")

            info = write_canvas_connect_card(doc_p, home=home_p)
            self.assertTrue(info["ok"])
            card_p = Path(info["card_path"])
            self.assertTrue(card_p.is_file())
            md = card_p.read_text(encoding="utf-8")
            self.assertIn(str(doc_p.resolve()), md)
            self.assertIn("chem_canvas", md)
            self.assertIn("guide", md)
            self.assertIn(str(doc_p.resolve()), info["drag_text"])

        # Mandatory user disclaimer: demo must state it is an animation & quality depends on the AI model
        self.assertIn("演示动画", DEMO_BANNER_PREFIX)
        self.assertIn("AI", DEMO_BANNER_PREFIX)
        self.assertIn("取决于", DEMO_BANNER_PREFIX)
        self.assertTrue(callable(getattr(_ConnectDragTile, "flash_highlight", None)))


if __name__ == "__main__":
    unittest.main()
