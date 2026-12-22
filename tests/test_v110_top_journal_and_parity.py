"""End-to-end verification suite for ChemSmith Pro v1.1.0:
- Bidirectional Chemical Name <-> Structure + seamless Mol.stamp integration
- Top-journal semantic substructure styling (recolor + bold + glow), bond cuts, 5 spatial shapes, 3D sphere caps
- 10 Medicinal-Chemistry / Chemical-Biology vector motifs (pill, antibody, receptor, membrane, DNA, liposome, cell...)
- Markush R-group scope enumeration, variable attachment, eta-coordination, strict RDKit-verified enantiomers, atom numbers
- Open full-format personal Asset Vault (Agent/human image cutouts, white-bg knockout, SVG, canvas selection, placement)
- Universal Magnetic Vertex Snapping (including transparent PNG non-transparent alpha contour anchors!) + 10-mode ChemDraw Align & 4-mode Distribute + Grid
- Unified dispatch (`core_dispatch`, `cs do`, `chem_app_rpc`) and orthogonality/guide budgets
"""

from __future__ import annotations

import io
import tempfile
import unittest
from pathlib import Path

from PIL import Image, ImageDraw
from rdkit import Chem


class TestV110TopJournalAndParity(unittest.TestCase):
    def test_name_structure_bidirectional_and_seamless_mol_stamp(self):
        from chemsmith.chem_name import name_to_structure, structure_to_name
        from chemsmith.workbench.mol import Mol

        # Offline dictionary, Chinese common names, abbreviations & IUPAC rules
        for q in ("XPhos", "DIPEA", "阿司匹林", "4-(trifluoromethyl)phenylboronic acid", "methyl 4-bromobenzoate", "2-bromopyridine", "4-chloro-2-methoxybenzaldehyde"):
            r = name_to_structure(q, allow_online=False)
            self.assertTrue(r["ok"], f"Failed to resolve {q}: {r}")
            self.assertIsNotNone(Chem.MolFromSmiles(r["smiles"]))

        # Seamless Mol.stamp integration (Agent doesn't need to learn a new verb!)
        m_xphos = Mol.stamp("XPhos")
        self.assertGreater(len(m_xphos._nodes), 20)
        m_asp = Mol.stamp("阿司匹林")
        self.assertGreaterEqual(len(m_asp._nodes), 10)

        # Reverse Structure -> IUPAC Name
        r_rev1 = structure_to_name(smiles="CC(=O)Oc1ccccc1C(=O)O", allow_online=False)
        self.assertTrue(r_rev1["ok"])
        self.assertEqual(r_rev1["name"], "aspirin")
        r_rev2 = structure_to_name(smiles="COc1ccc(C=O)cc1", allow_online=False)
        self.assertTrue(r_rev2["ok"])
        self.assertIn("methoxybenzaldehyde", r_rev2["name"].lower())

    def test_top_journal_primitives_and_10_biomed_motifs(self):
        from chemsmith.top_journal_primitives import (
            BIOMED_MOTIF_KINDS,
            SPATIAL_SHAPE_KINDS,
            add_biomed_motif,
            add_bond_cut,
            add_spatial_shape,
            attach_sphere_cap,
            style_substructure,
        )
        from chemsmith.workbench.canvas import Canvas
        from chemsmith.workbench.mol import Mol

        wb = Canvas(preset="slide")
        h = wb.place(Mol.stamp("FC(F)(F)c1ccc(Br)cc1"), at=(0.0, 0.0), name="prod")

        # 1. Semantic substructure recolor + bold + glow (keeps core black)
        rs = style_substructure(wb, "prod", match="CF3", color="#1D4ED8", bold=True, glow_color="#DBEAFE")
        self.assertTrue(rs["ok"])
        self.assertGreaterEqual(len(rs["matched_atoms"]), 1)
        self.assertTrue(rs["glow_applied"])

        # 2. Perpendicular wavy bond cleavage slash
        b0 = wb.get("prod").mol._bonds[0]["id"]
        rc = add_bond_cut(wb, "prod", b0, style="wavy", color="#DC2626", label="C-X cut")
        self.assertTrue(rc["ok"])

        # 3. 3D shaded sphere cap
        rcap = attach_sphere_cap(wb, "prod", "1", label="Pd", shape="sphere", color="#D97706")
        self.assertTrue(rcap["ok"])

        # 4. All 5 pure-vector spatial shapes (replacing distorted orbitals)
        for idx, sk in enumerate(SPATIAL_SHAPE_KINDS):
            rsh = add_spatial_shape(wb, sk, at_bl=(idx * 5.0, 6.0), label=sk)
            self.assertTrue(rsh["ok"], f"Spatial shape {sk} failed")

        # 5. All 10 medicinal-chemistry / chemical-biology motifs
        for idx, bk in enumerate(BIOMED_MOTIF_KINDS):
            rbm = add_biomed_motif(wb, bk, at_bl=(idx * 4.5, 13.0), label=bk)
            self.assertTrue(rbm["ok"], f"Biomed motif {bk} failed")
            if bk == "antibody":
                self.assertIn("fab_right", rbm["anchors_bl"])
            if bk == "receptor":
                self.assertIn("pocket", rbm["anchors_bl"])

        # Must serialize cleanly to CDXML without raising
        cdxml_res = wb.to_cdxml_text()
        cdxml = cdxml_res[0] if isinstance(cdxml_res, tuple) else str(cdxml_res)
        self.assertIn("<CDXML", cdxml)
        self.assertIn("sShaded", cdxml)

    def test_r_group_scope_eta_varatt_strict_enantiomer_atomnums_group_zorder(self):
        from chemsmith.advanced_chem import (
            add_eta_coordination,
            add_variable_attachment,
            enumerate_r_groups,
            get_item_group,
            group_items,
            invert_enantiomer,
            reorder_z,
            toggle_atom_numbers,
            ungroup_items,
        )
        from chemsmith.surgical import _build_rdkit_from_mol
        from chemsmith.workbench.canvas import Canvas
        from chemsmith.workbench.mol import Mol

        wb = Canvas(preset="paper")
        m_tpl = Mol.stamp("c1ccccc1")
        # Mark one node as placeholder R
        m_tpl.attach("n_0", "R", dir="auto")
        wb.place(m_tpl, at=(0.0, 0.0), name="tpl")

        res_rg = enumerate_r_groups(
            wb,
            "tpl",
            [
                {"R": "H", "label": "3a", "yield": "91%"},
                {"R": "OMe", "label": "3b", "yield": "95%"},
                {"R": "CF3", "label": "3c", "yield": "84%"},
            ],
            cols=3,
            highlight_color="#1D4ED8",
            group_title="R-Group Scope",
        )
        self.assertTrue(res_rg["ok"])
        self.assertEqual(res_rg["count"], 3)

        # Variable attachment + eta-coordination
        r_va = add_variable_attachment(wb, "tpl", group="X", ring_id="R1")
        self.assertTrue(r_va["ok"])
        r_eta = add_eta_coordination(wb, "tpl", metal="PdCl2", ring_id="R1")
        self.assertTrue(r_eta["ok"])

        # Strict RDKit-verified enantiomer flipping: (R)-2-butanol -> (S)-2-butanol in BOTH modes
        wb2 = Canvas(preset="paper")
        wb2.place(Mol.stamp("CC[C@H](C)O"), at=(0.0, 0.0), name="chiral1")
        rm0, _, _ = _build_rdkit_from_mol(wb2.get("chiral1").mol)
        Chem.AssignStereochemistry(rm0, force=True, cleanIt=True)
        c0 = [code for _, code in Chem.FindMolChiralCenters(rm0, includeUnassigned=False)]
        self.assertEqual(len(c0), 1)

        r_inv = invert_enantiomer(wb2, "chiral1", mode="invert", clone_name="chiral_inv")
        self.assertTrue(r_inv["ok"])
        rm_inv, _, _ = _build_rdkit_from_mol(wb2.get("chiral_inv").mol)
        Chem.AssignStereochemistry(rm_inv, force=True, cleanIt=True)
        c_inv = [code for _, code in Chem.FindMolChiralCenters(rm_inv, includeUnassigned=False)]
        self.assertEqual(len(c_inv), 1)
        self.assertNotEqual(c0[0], c_inv[0], "Invert mode must strictly flip (R) <-> (S)")

        r_mir = invert_enantiomer(wb2, "chiral1", mode="mirror", clone_name="chiral_mir")
        self.assertTrue(r_mir["ok"])
        rm_mir, _, _ = _build_rdkit_from_mol(wb2.get("chiral_mir").mol)
        Chem.AssignStereochemistry(rm_mir, force=True, cleanIt=True)
        c_mir = [code for _, code in Chem.FindMolChiralCenters(rm_mir, includeUnassigned=False)]
        self.assertEqual(len(c_mir), 1)
        self.assertNotEqual(c0[0], c_mir[0], "Mirror mode must strictly flip (R) <-> (S)")

        # Atom numbers toggle on/off
        rn_on = toggle_atom_numbers(wb2, "chiral1", show=True, prefix="C", carbons_only=True)
        self.assertTrue(rn_on["ok"] and rn_on["count"] >= 4)
        rn_off = toggle_atom_numbers(wb2, "chiral1", show=False)
        self.assertTrue(rn_off["ok"] and not rn_off["shown"])

        # Grouping + z-order
        rg = group_items(wb2, ["chiral1", "chiral_inv"], group_name="pair1")
        self.assertTrue(rg["ok"])
        self.assertIsNotNone(get_item_group(wb2, "chiral1"))
        rz = reorder_z(wb2, ["chiral1"], action="front")
        self.assertEqual(rz["order"][-1], "chiral1")
        rz_b = reorder_z(wb2, ["chiral1"], action="back")
        self.assertEqual(rz_b["order"][0], "chiral1")
        ru = ungroup_items(wb2, "chiral1")
        self.assertTrue(ru["ungrouped"])

    def test_open_asset_vault_images_cutouts_canvas_selection_and_magnetic_contour_snap(self):
        from chemsmith.container_bridge import (
            add_asset_to_vault,
            list_vault_assets,
            place_vault_asset,
            save_canvas_selection_to_vault,
        )
        from chemsmith.snap_align import align_grid, align_items, distribute_items, get_object_anchors, snap_attach
        from chemsmith.top_journal_primitives import add_biomed_motif
        from chemsmith.workbench.canvas import Canvas
        from chemsmith.workbench.mol import Mol

        with tempfile.TemporaryDirectory() as td:
            home = Path(td) / "home"
            # Create a synthetic web screenshot with white border around a blue circle (tests white knockout & tight contour anchors!)
            img_p = Path(td) / "web_pill_cutout.png"
            im = Image.new("RGBA", (120, 80), (255, 255, 255, 255))
            dr = ImageDraw.Draw(im)
            dr.ellipse((30, 15, 90, 65), fill=(37, 99, 235, 255))
            im.save(img_p)

            r_add = add_asset_to_vault(
                img_p,
                alias="自定义蓝色药丸",
                category="药化图标",
                tags=["pill", "web"],
                remove_white_bg=True,
                home=home,
            )
            self.assertTrue(r_add["ok"], r_add)

            found = list_vault_assets(query="药丸", category="药化", home=home)
            self.assertEqual(len(found), 1)
            self.assertEqual(found[0]["kind"], "image")

            wb = Canvas(preset="slide")
            wb.place(Mol.stamp("c1ccccc1"), at=(0.0, 0.0), name="m1")
            wb.place(Mol.stamp("COc1ccccc1"), at=(10.0, 2.0), name="m2")
            wb.place(Mol.stamp("Brc1ccccc1"), at=(22.0, -3.0), name="m3")

            # Place Vault cutout image onto Canvas & verify tight alpha contour anchors
            r_pl = place_vault_asset(wb, "自定义蓝色药丸", target="m1", side="left", name="my_pill", home=home)
            self.assertTrue(r_pl["ok"], r_pl)
            anc = get_object_anchors(wb, "my_pill")
            self.assertIn("contour_right", anc["anchors_pt"])

            # Snap-connect Vault image right edge -> molecule left atom with a Linker bond
            r_sn = snap_attach(wb, "my_pill:right", "m1:atom_left", mode="connect_bond", label="Linker")
            self.assertTrue(r_sn["ok"])

            # Antibody Fab -> Drug docking test
            add_biomed_motif(wb, "antibody", at_bl=(-8.0, 0.0), name="mab")
            r_adc = snap_attach(wb, "mab:fab_right", "m1:atom_left", mode="connect_bond", label="Val-Cit")
            self.assertTrue(r_adc["ok"])

            # ChemDraw 10-mode align (ring_center_y) & 4-mode distribute (horiz_gaps) & align_grid
            r_al = align_items(wb, ["m1", "m2", "m3"], mode="ring_center_y")
            self.assertTrue(r_al["ok"])
            r_ds = distribute_items(wb, ["m1", "m2", "m3"], mode="horiz_gaps", gap_bl=2.0)
            self.assertTrue(r_ds["ok"])
            b1, b2, b3 = wb.get("m1").bbox, wb.get("m2").bbox, wb.get("m3").bbox
            gap12 = b2[0] - b1[2]
            gap23 = b3[0] - b2[2]
            self.assertAlmostEqual(gap12, gap23, delta=0.5)

            r_gr = align_grid(wb, ["m1", "m2", "m3"], cols=2)
            self.assertTrue(r_gr["ok"] and r_gr["rows"] == 2)

            # Save live canvas selection back into personal Asset Vault and place into a brand-new Canvas
            r_sv = save_canvas_selection_to_vault(wb, ["mab", "m1"], alias="我的ADC组件", home=home)
            self.assertTrue(r_sv["ok"])
            wb_new = Canvas(preset="paper")
            r_re = place_vault_asset(wb_new, "我的ADC组件", home=home)
            self.assertTrue(r_re["ok"] and len(r_re["placed_items"]) == 2)

    def test_unified_dispatch_cs_do_visuals_and_guide_budget(self):
        from chemsmith.live import Canvas as LiveCanvas, Mol as LiveMol, get_guide_text, run_action_script
        from chemsmith.mcp_server import dispatch_tool

        # Enforce strict orthogonality & <=38-line guide budget
        mol_pub = [m for m in dir(LiveMol) if not m.startswith("_") and callable(getattr(LiveMol, m))]
        cv_pub = [m for m in dir(LiveCanvas) if not m.startswith("_") and callable(getattr(LiveCanvas, m))]
        self.assertLessEqual(len(mol_pub), 10, mol_pub)
        self.assertLessEqual(len(cv_pub), 14, cv_pub)
        guide_lines = get_guide_text().splitlines()
        self.assertLessEqual(len(guide_lines), 38, f"Guide bloated to {len(guide_lines)} lines")

        with tempfile.TemporaryDirectory() as td:
            doc_p = Path(td) / "v110_e2e.csmith.json"
            r_do = run_action_script(
                """
                new slide
                mol drug aspirin
                mol lig XPhos right_of=drug gap=3.0
                substyle drug CO2H color=#1D4ED8 bold=true glow=#DBEAFE
                shape cav1 pocket target=drug side=left color=#0D9488 label="Pocket"
                biomed cap1 pill target=lig side=right label="Oral"
                align drug,lig ring_center_y
                distribute drug,lig horiz_gaps gap=2.5
                snap cap1:left lig:right mode=dashed color=#2563EB label="delivery"
                group g1 drug,cav1
                zorder cav1 back
                """,
                doc_path=doc_p,
                use_local_prefs=False,
            )
            self.assertTrue(r_do["ok"], r_do)

            # Verify chem_app_rpc exposes v1.1.0 ops cleanly
            r_nm = dispatch_tool("chem_app_rpc", {"action": "name_to_structure", "name": "4-methoxybenzaldehyde"})
            self.assertTrue(r_nm["ok"], r_nm)
            r_rev = dispatch_tool("chem_app_rpc", {"action": "structure_to_name", "doc": str(doc_p), "mol": "drug"})
            self.assertTrue(r_rev["ok"] and r_rev["name"] == "aspirin", r_rev)
            r_anc = dispatch_tool("chem_app_rpc", {"action": "object_anchors", "doc": str(doc_p), "target": "drug"})
            self.assertTrue(r_anc["ok"] and "ring_center" in r_anc["anchors_bl"])


if __name__ == "__main__":
    unittest.main()
