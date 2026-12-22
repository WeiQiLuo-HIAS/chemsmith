"""Comprehensive tests for ChemSmith v0.9.0 Pure-Core Engine (Stages 1-4)."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from chemsmith.surgical import (
    add_electronic_feature,
    batch_modify_sites,
    compute_and_annotate_cip,
    contract_group,
    expand_abbreviation,
    extract_mol_anchors,
    grow_substituent,
    list_expandable_abbreviations,
    render_canvas_som,
    render_mol_som,
    resolve_abbr_smiles,
    set_special_bond,
    snap_point,
)
from chemsmith.workbench.canvas import Canvas
from chemsmith.workbench.mol import Mol


class TestV090Stage1SurgicalCore(unittest.TestCase):
    def test_abbreviation_registry_and_in_place_expand_para_cf3_and_contract(self):
        # Verify broad universal coverage across organic/peptide/ligand/PG groups
        all_abbrs = set(list_expandable_abbreviations())
        for req in ("Ph", "Bn", "OBn", "Boc", "Fmoc", "OTf", "OTBS", "STol", "Bpin", "CF3", "Piv"):
            self.assertIn(req, all_abbrs)
            self.assertIsNotNone(resolve_abbr_smiles(req))
        # Left-facing flipped forms resolve cleanly too
        self.assertEqual(resolve_abbr_smiles("BnO")[0], "OBn")
        self.assertEqual(resolve_abbr_smiles("F3C")[0], "CF3")

        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        # Start with a simple core carbonyl carrying a folded Ph label
        m = Mol.stamp("CC(=O)C", bond_length=wb.bond_length)
        wb.place(m, name="ketone")
        live_m = wb.get("ketone").mol
        # Record core atom coordinates before surgical operations
        orig_nodes = {nid: (nd["x"], nd["y"]) for nid, nd in live_m._nodes.items()}

        # Grow a folded 'Ph' group on terminal carbon (index 1)
        anchors0 = extract_mol_anchors(wb, "ketone")
        term_c = [a for a in anchors0["atoms"] if a["element"] == 6 and a["degree"] == 1][0]
        g_res = grow_substituent(wb, "ketone", term_c["som"], "Ph")
        self.assertTrue(g_res["ok"])
        ph_nid = g_res["new_node_id"]

        # Verify Chem-SoM magnifier detects Ph as expandable and writes crisp PNG
        with tempfile.TemporaryDirectory() as td:
            som_png = Path(td) / "ketone_som.png"
            som = render_mol_som(wb, "ketone", out_png=som_png, include_bonds=True)
            self.assertTrue(som["ok"])
            self.assertTrue(som_png.is_file() and som_png.read_bytes().startswith(b"\x89PNG"))
            ph_anchor = [a for a in som["atoms"] if a["node_id"] == ph_nid][0]
            self.assertTrue(ph_anchor["expandable"])
            self.assertEqual(ph_anchor["expand_target"], "Ph")

            # Expand Ph in-place into real 6-carbon benzene ring without moving ANY original core atom
            exp_res = expand_abbreviation(wb, "ketone", ph_anchor["som"])
            self.assertTrue(exp_res["ok"])
            self.assertEqual(exp_res["added_atom_count"], 6)
            for nid, (ox, oy) in orig_nodes.items():
                self.assertAlmostEqual(live_m._nodes[nid]["x"], ox, places=2)
                self.assertAlmostEqual(live_m._nodes[nid]["y"], oy, places=2)

            # Now attach CF3 to the para carbon of the newly expanded phenyl ring
            anchors_exp = extract_mol_anchors(wb, "ketone")
            para_atoms = [a for a in anchors_exp["atoms"] if "para" in a["roles"]]
            self.assertTrue(para_atoms, "Expanded phenyl ring must expose a para site")
            from chemsmith.surgical import _node_symbol

            cf3_res = grow_substituent(wb, "ketone", "para", "CF3", color="#1D4ED8")
            self.assertTrue(cf3_res["ok"])
            self.assertIn(_node_symbol(live_m._nodes[cf3_res["new_node_id"]]), ("CF3", "F3C"))

            # Contract the entire para-CF3-phenyl or another terminal branch back to an alias
            # First grow a simple OTs, expand it, then auto-contract it back to OTs!
            m2 = Mol.stamp("c1ccccc1", bond_length=wb.bond_length)
            wb.place(m2, name="aryl", at=(6.0, 0.0))
            g_ots = grow_substituent(wb, "aryl", 1, "OTs")
            e_ots = expand_abbreviation(wb, "aryl", g_ots["new_node_id"])
            self.assertGreaterEqual(e_ots["added_atom_count"], 8)
            c_ots = contract_group(wb, "aryl", e_ots["root_node_id"])
            self.assertTrue(c_ots["ok"])
            self.assertIn(c_ots["contracted_to"], ("OTs", "Ts"))

            # Global canvas SoM renders cleanly
            cv_som_png = Path(td) / "canvas_som.png"
            cv_som = render_canvas_som(wb, out_png=cv_som_png)
            self.assertTrue(cv_som["ok"])
            self.assertTrue(cv_som_png.is_file() and cv_som_png.read_bytes().startswith(b"\x89PNG"))
            self.assertEqual(len(cv_som["items"]), 2)

    def test_batch_protect_with_exception_and_override_zero_core_drift(self):
        # User's classic example: "per-Bn protected polyol, except 1 free OH, plus 1 site replaced by STol"
        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        m = Mol.stamp("O[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@@H]1O", bond_length=wb.bond_length)
        wb.place(m, name="mannose")
        live_man = wb.get("mannose").mol
        # Record all ring atom positions to verify zero core perturbation
        anchors = extract_mol_anchors(wb, "mannose")
        ring_coords = {
            a["node_id"]: (live_man._nodes[a["node_id"]]["x"], live_man._nodes[a["node_id"]]["y"])
            for a in anchors["atoms"]
            if "ring_atom" in a["roles"]
        }
        oh_atoms = [a for a in anchors["atoms"] if "terminal_OH" in a["roles"]]
        self.assertGreaterEqual(len(oh_atoms), 4)
        keep_oh = oh_atoms[0]["node_id"]
        stol_site = oh_atoms[1]["node_id"]

        res = batch_modify_sites(
            wb,
            "mannose",
            default_group="Bn",
            target_pattern="OH",
            exceptions=[keep_oh],
            replacements={stol_site: "STol"},
        )
        self.assertTrue(res["ok"])
        self.assertGreaterEqual(res["batch_modified_count"], 2)
        # Exception stays free OH (or O), override becomes STol, others become OBn
        from chemsmith.surgical import _node_symbol

        self.assertNotIn(_node_symbol(live_man._nodes[keep_oh]), ("OBn", "BnO"))
        self.assertIn(_node_symbol(live_man._nodes[stol_site]), ("STol", "TolS"))
        obn_count = sum(1 for nd in live_man._nodes.values() if _node_symbol(nd) in ("OBn", "BnO"))
        self.assertGreaterEqual(obn_count, 2)
        # Ring skeleton must not have moved by a single hundredth of a pt
        for nid, (rx, ry) in ring_coords.items():
            self.assertAlmostEqual(live_man._nodes[nid]["x"], rx, places=2)
            self.assertAlmostEqual(live_man._nodes[nid]["y"], ry, places=2)

    def test_magnetic_snap_lock_guard_electronic_features_special_bonds_and_cip(self):
        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        # L-Alanine (S) + (E)-2-butene
        m_ala = Mol.stamp("C[C@H](N)C(=O)O", bond_length=wb.bond_length)
        wb.place(m_ala, name="ala")
        m_alk = Mol.stamp("C/C=C/C", bond_length=wb.bond_length)
        wb.place(m_alk, name="alkene", at=(6.0 * wb.bond_length, 0.0))

        # Magnetic snap: deliberately miss an atom by 0.25 BL -> must snap cleanly to exact atom
        a0 = extract_mol_anchors(wb, "ala")["atoms"][0]
        sn = snap_point(wb, a0["x_bl"] + 0.22, a0["y_bl"] - 0.18, radius_bl=0.6)
        self.assertTrue(sn["snapped"])
        self.assertEqual(sn["kind"], "atom")
        self.assertEqual(sn["node_id"], a0["node_id"])

        # Electronic features (lone_pair, radical, delta_plus)
        n_atom = [a for a in extract_mol_anchors(wb, "ala")["atoms"] if a["element"] == 7][0]
        self.assertTrue(add_electronic_feature(wb, "ala", n_atom["som"], "lone_pair")["ok"])
        self.assertTrue(add_electronic_feature(wb, "ala", n_atom["som"], "delta_minus")["ok"])

        # CIP stereochemistry computation + annotation
        cip_ala = compute_and_annotate_cip(wb, "ala", annotate=True)
        self.assertTrue(cip_ala["ok"])
        self.assertTrue(any(c["cip"] in ("(S)", "(R)") for c in cip_ala["chiral_centers"]))

        cip_alk = compute_and_annotate_cip(wb, "alkene", annotate=True)
        self.assertTrue(cip_alk["ok"])
        self.assertTrue(any(d["cip"] == "(E)" for d in cip_alk["double_bonds"]))

        # Dative + multicenter coordination bonds on a ligand-metal fragment
        m_cp = Mol.stamp("c1ccccc1", bond_length=wb.bond_length)
        wb.place(m_cp, name="arene", at=(0.0, 5.0))
        g_m = grow_substituent(wb, "arene", 1, "Pd")
        mc = set_special_bond(wb, "arene", "R1", g_m["new_node_id"], kind="multicenter")
        self.assertTrue(mc["ok"])
        self.assertEqual(mc["hapticity"], 6)
        dt = set_special_bond(wb, "arene", 1, g_m["new_node_id"], kind="dative")
        self.assertTrue(dt["ok"])

        # Physical lock guard must reject surgical edits
        wb.get("ala")._item.locked = True
        with self.assertRaises(PermissionError):
            grow_substituent(wb, "ala", 1, "Me")

        # Full canvas CDXML + PNG rendering must succeed cleanly
        xml_out = wb.to_cdxml_text()
        xml_txt = xml_out[0] if isinstance(xml_out, tuple) else xml_out
        self.assertIn("<CDXML", xml_txt)
        from chemsmith.canvas.vector_doc import cdxml_text_to_vector_doc
        from chemsmith.render.png_renderer import render_png

        with tempfile.TemporaryDirectory() as td:
            out_p = Path(td) / "stage1_render.png"
            render_png(cdxml_text_to_vector_doc(xml_txt), out_p, width_px=900)
            self.assertTrue(out_p.read_bytes().startswith(b"\x89PNG"))


class TestV090Stage2PhysicsAndCopresence(unittest.TestCase):
    def test_auto_reflow_respects_lock_and_ripple_shift(self):
        from chemsmith.physics_layout import auto_reflow_overlaps, ripple_shift

        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        wb.place(Mol.stamp("c1ccccc1", bond_length=wb.bond_length), at=(0.0, 0.0), name="m1")
        # Deliberately overlap m2 on top of m1 and a text label right over m1
        wb.place(Mol.stamp("c1ccc(Cl)cc1", bond_length=wb.bond_length), at=(15.0, 4.0), name="m2")
        wb.text("Overlap note", at=(20.0, 5.0), name="t1")
        wb.get("m1")._item.locked = True
        m1_before = wb.get("m1").bbox

        rf = auto_reflow_overlaps(wb, respect_locked=True)
        self.assertTrue(rf["ok"])
        self.assertGreaterEqual(rf["moved_count"], 2)
        # Locked m1 must NOT move by a single pixel
        self.assertEqual(wb.get("m1").bbox, m1_before)
        # m2 and t1 must no longer overlap m1
        b1, b2 = wb.get("m1").bbox, wb.get("m2").bbox
        self.assertTrue(b2[0] >= b1[2] or b2[2] <= b1[0] or b2[1] >= b1[3] or b2[3] <= b1[1])

        # Ripple shift test on a 2-step reaction
        wb2 = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        h_a = wb2.place(Mol.stamp("c1ccccc1", bond_length=wb2.bond_length), at=(0.0, 0.0), name="sm")
        h_b = wb2.place(Mol.stamp("c1ccc(Br)cc1", bond_length=wb2.bond_length), at=(115.0, 0.0), name="prod")
        wb2.arrow(h_a, h_b, above="Pd(OAc)2, XPhos, K3PO4", name="rxn1")
        prod_x0_before = wb2.get("prod").bbox[0]
        rp = ripple_shift(wb2, "sm", dx_bl=1.5, stretch_arrows=True)
        self.assertTrue(rp["ok"])
        self.assertIn("prod", rp["shifted_items"])
        self.assertGreater(wb2.get("prod").bbox[0], prod_x0_before + wb2.bond_length)

    def test_scope_grid_and_serpentine_route_flow(self):
        from chemsmith.physics_layout import build_route_flow, build_scope_grid

        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        entries = [
            {"label": "3a", "yield": "91%", "selectivity": ">20:1 dr", "grow": [{"site": 1, "group": "Me"}]},
            {"label": "3b", "yield": "84%", "grow": [{"site": 1, "group": "OMe", "color": "#1D4ED8"}]},
            {"label": "3c", "yield": "78%", "grow": [{"site": 1, "group": "CF3", "color": "#B91C1C"}]},
            {"label": "3d", "yield": "88%", "smiles": "COc1ccc(Br)cc1"},
            {"label": "3e", "yield": "93%", "smiles": "Fc1ccc(C#N)cc1"},
        ]
        sg = build_scope_grid(wb, entries, core_smiles="c1ccccc1", cols=3, group_title="Substrate Scope")
        self.assertTrue(sg["ok"])
        self.assertEqual(sg["rows"], 2)
        self.assertEqual(sg["cols"], 3)
        self.assertEqual(sg["count"], 5)
        # First row molecules must share identical vertical center
        c0 = 0.5 * (wb.get("scope_1").bbox[1] + wb.get("scope_1").bbox[3])
        c1 = 0.5 * (wb.get("scope_2").bbox[1] + wb.get("scope_2").bbox[3])
        self.assertAlmostEqual(c0, c1, places=1)

        # Serpentine 5-step route forced into narrow width -> must auto-wrap into >=2 rows
        wb_r = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        steps = [
            {"name": "s1", "smiles": "c1ccccc1O", "label": "1"},
            {"name": "s2", "smiles": "COc1ccccc1", "above": "MeI, K2CO3", "label": "2", "yield": "95%"},
            {"name": "s3", "smiles": "COc1ccc(Br)cc1", "above": "NBS", "label": "3", "yield": "90%"},
            {"name": "s4", "smiles": "COc1ccc(-c2ccccc2)cc1", "above": "PhB(OH)2, Pd", "label": "4", "yield": "86%"},
            {"name": "s5", "smiles": "Oc1ccc(-c2ccccc2)cc1", "above": "BBr3", "label": "5", "yield": "82%"},
        ]
        rt = build_route_flow(wb_r, steps, max_width_bl=12.0, style="snake")
        self.assertTrue(rt["ok"])
        self.assertGreaterEqual(rt["row_count"], 2)
        # Verify row-2 step actually lives lower than row-1 step
        self.assertGreater(wb_r.get("s5").bbox[1], wb_r.get("s1").bbox[3])

    def test_chemically_attached_push_arrows_ts_bond_and_ghost_proposals(self):
        from chemsmith.physics_layout import (
            accept_proposal,
            add_ts_partial_bond,
            attach_curved_arrow,
            list_proposals,
            propose_overlay,
            reject_proposal,
            sync_attached_arrows,
        )

        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        wb.place(Mol.stamp("CC(=O)C", bond_length=wb.bond_length), at=(0.0, 0.0), name="ket")
        anchors = extract_mol_anchors(wb, "ket")
        dbl = [b for b in anchors["bonds"] if b["order"] == "2"][0]
        o_atom = [a for a in anchors["atoms"] if a["element"] == 8][0]

        # 2e full curved arrow from C=O double bond midpoint to O atom
        p2 = attach_curved_arrow(wb, f"ket:bond:{dbl['som']}", f"ket:{o_atom['som']}", electrons=2, name="push_2e")
        self.assertTrue(p2["ok"])
        self.assertEqual(p2["head_style"], "full")
        # 1e fishhook half-arrow from lone pair
        p1 = attach_curved_arrow(wb, f"ket:lp:{o_atom['som']}", f"ket:{dbl['u_som']}", electrons=1, name="push_1e")
        self.assertTrue(p1["ok"])
        self.assertEqual(p1["head_style"], "half")

        # Move molecule and verify attached arrows track automatically
        old_tail = wb.get("push_2e")._item.tail
        wb.move("ket", dx=80.0, dy=40.0)
        synced = sync_attached_arrows(wb)
        self.assertEqual(synced, 2)
        new_tail = wb.get("push_2e")._item.tail
        self.assertAlmostEqual(new_tail[0] - old_tail[0], 80.0, places=1)
        self.assertAlmostEqual(new_tail[1] - old_tail[1], 40.0, places=1)

        # TS partial dashed bond + dagger
        ts = add_ts_partial_bond(wb, "ket", 1, 2, add_dagger=True)
        self.assertTrue(ts["ok"] and ts["ts_partial_bond"])

        # Ghost overlay proposal: A/B mutually exclusive choice -> accept A commits & dismisses B
        wb.place(Mol.stamp("c1ccccc1", bond_length=wb.bond_length), at=(180.0, 0.0), name="ph")
        pr = propose_overlay(
            wb,
            [
                {
                    "id": "opt_a",
                    "group": "site_pick",
                    "title": "Add CF3 at site 1",
                    "target_mol": "ph",
                    "atom_ref": 1,
                    "action": {"op": "grow_substituent", "mol": "ph", "atom_ref": 1, "group": "CF3"},
                },
                {
                    "id": "opt_b",
                    "group": "site_pick",
                    "title": "Add F at site 3",
                    "target_mol": "ph",
                    "atom_ref": 3,
                    "action": {"op": "grow_substituent", "mol": "ph", "atom_ref": 3, "group": "F"},
                },
            ],
        )
        self.assertEqual(pr["pending_count"], 2)
        self.assertEqual(len(list_proposals(wb)), 2)
        acc = accept_proposal(wb, "opt_a")
        self.assertTrue(acc["ok"])
        self.assertEqual(acc["pending_count"], 0)
        self.assertEqual(reject_proposal(wb)["pending_count"], 0)

    def test_copresence_takeover_focus_fence_and_human_demonstration_propagation(self):
        from chemsmith.copresence import (
            apply_demonstration_to_peers,
            capture_canvas_geometry,
            enter_focus_scope,
            exit_focus_scope,
            get_copresence_state,
            get_recent_demonstrations,
            interrupt_ai_by_human,
            record_human_demonstration,
            resume_ai_activity,
            set_ai_activity,
        )

        with tempfile.TemporaryDirectory() as td:
            home = Path(td)
            set_ai_activity("working", label="Adjusting product", home=home)
            self.assertEqual(get_copresence_state(home=home)["status"], "working")
            # Human touches mouse -> immediate takeover pause
            intr = interrupt_ai_by_human("mouse_drag", home=home)
            self.assertEqual(intr["status"], "paused_by_human")
            self.assertEqual(intr["interrupt_seq"], 1)
            resume_ai_activity(home=home)
            self.assertEqual(get_copresence_state(home=home)["status"], "idle")

        # Focus safety fence preserves pre-existing manual locks while freezing non-focused objects
        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        wb.place(Mol.stamp("c1ccccc1", bond_length=wb.bond_length), at=(0.0, 0.0), name="m1")
        wb.place(Mol.stamp("c1ccccc1", bond_length=wb.bond_length), at=(100.0, 28.0), name="m2")
        wb.place(Mol.stamp("c1ccccc1", bond_length=wb.bond_length), at=(210.0, 35.0), name="m3")
        wb.get("m1")._item.locked = True  # manual pre-existing lock

        fc = enter_focus_scope(wb, ["m2"])
        self.assertTrue(fc["focus_active"])
        self.assertTrue(wb.get("m1")._item.locked)
        self.assertFalse(wb.get("m2")._item.locked)
        self.assertTrue(wb.get("m3")._item.locked)
        # Locked m3 cannot be surgically edited while focus is on m2
        with self.assertRaises(PermissionError):
            grow_substituent(wb, "m3", 1, "Me")
        exit_focus_scope(wb)
        self.assertTrue(wb.get("m1")._item.locked)   # manual lock preserved!
        self.assertFalse(wb.get("m3")._item.locked)  # temporary freeze released!

        # Human demonstration ("Show, Don't Tell"): human drags m2 up to align vertically with m1
        wb.get("m1")._item.locked = False
        before = capture_canvas_geometry(wb)
        m1_cy = 0.5 * (wb.get("m1").bbox[1] + wb.get("m1").bbox[3])
        m2_cy = 0.5 * (wb.get("m2").bbox[1] + wb.get("m2").bbox[3])
        wb.move("m2", dx=0.0, dy=(m1_cy - m2_cy))
        rec = record_human_demonstration(wb, before)
        self.assertTrue(rec["recorded"])
        self.assertEqual(rec["demonstration"]["moved"][0]["alignment"]["axis"], "cy")
        self.assertEqual(len(get_recent_demonstrations(wb)), 1)

        # Propagate human's alignment + spacing demonstration to m3 in one shot
        prop = apply_demonstration_to_peers(wb, ["m3"])
        self.assertTrue(prop["ok"])
        self.assertIn("m3", prop["applied_items"])
        m3_cy = 0.5 * (wb.get("m3").bbox[1] + wb.get("m3").bbox[3])
        self.assertAlmostEqual(m3_cy, m1_cy, places=1)


class TestV090Stage3FidelityPublishingAndDispatch(unittest.TestCase):
    def test_external_cdxml_high_fidelity_roundtrip(self):
        # Synthetic complex ChemDraw CDXML containing legacy Arc arrow, Line arrow, Oval, Bracket, Orbital, bracketedgroup, rich <t>
        rich_cdxml = """<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="25.2" LabelSize="14.0" CaptionSize="12.0">
  <colortable>
    <color r="1" g="1" b="1"/>
    <color r="0" g="0" b="0"/>
    <color r="0.11" g="0.31" b="0.85"/>
  </colortable>
  <page id="1" Width="540" Height="360">
    <fragment id="10">
      <n id="11" p="40 100"/>
      <n id="12" p="65 100" Element="8"/>
      <b id="13" B="11" E="12" Order="2"/>
    </fragment>
    <graphic id="20" GraphicType="Line" ArrowType="FullHead" Head3D="180 100 0" Tail3D="100 100 0" BoundingBox="100 95 180 105" color="3"/>
    <graphic id="21" GraphicType="Arc" ArrowType="HalfHead" AngularSize="85" Center3D="80 75 0" MajorAxisEnd3D="105 75 0" BoundingBox="55 50 105 100" color="4"/>
    <graphic id="22" GraphicType="Oval" FillType="Solid" BoundingBox="200 70 260 130" color="4"/>
    <graphic id="23" GraphicType="Bracket" BracketType="SquarePair" BoundingBox="280 70 340 130" color="3"/>
    <graphic id="24" GraphicType="Orbital" OrbitalType="pFilled" Center3D="370 100 0" BoundingBox="358 76 382 124" color="4"/>
    <bracketedgroup id="25" RepeatCount="n" BoundingBox="400 70 460 130"/>
    <t id="26" p="140 80"><s face="2" color="4" size="11">cat.</s><s face="1" color="3" size="11"> Pd(0)</s></t>
  </page>
</CDXML>"""
        cv = Canvas.from_cdxml(rich_cdxml)
        kinds = [it.kind for it in cv._items]
        self.assertIn("mol", kinds)
        self.assertIn("arrow", kinds)
        self.assertIn("curved_arrow", kinds)
        self.assertIn("box", kinds)
        self.assertIn("bracket", kinds)
        self.assertIn("text", kinds)
        # HalfHead preserved on imported Arc curved arrow
        ca = [it for it in cv._items if it.kind == "curved_arrow"][0]
        self.assertIn("Half", ca.head_type)
        # Orbital preserved in metadata and proxy item
        self.assertEqual(len(cv.metadata.get("preserved_orbitals") or []), 1)
        # Polymer bracket repeat count preserved in charge slot
        sub_brackets = [it for it in cv._items if it.kind == "bracket" and getattr(it, "charge", "") == "n"]
        self.assertEqual(len(sub_brackets), 1)
        # Rich text spans preserved italic + bold + blue color
        txt_it = [it for it in cv._items if it.kind == "text"][0]
        self.assertTrue(any(sp.italic for sp in txt_it.spans))
        self.assertTrue(any(sp.bold for sp in txt_it.spans))

    def test_elemental_analysis_reaction_table_and_pub_exports_tiff_pdf_eps(self):
        from PIL import Image
        from chemsmith.publishing import (
            compute_elemental_analysis,
            export_publication_formats,
            generate_reaction_stoich_table,
        )

        # Aspirin C9H8O4 exact theoretical elemental analysis
        ea = compute_elemental_analysis("CC(=O)Oc1ccccc1C(=O)O")
        self.assertTrue(ea["ok"])
        self.assertEqual(ea["formula"], "C9H8O4")
        self.assertAlmostEqual(ea["percentages"]["C"], 60.00, delta=0.05)
        self.assertAlmostEqual(ea["percentages"]["H"], 4.48, delta=0.05)
        self.assertIn("Anal. Calcd for C9H8O4:", ea["si_text"])
        self.assertIn("[M+Na]+", ea["hrms"])

        # Live reaction canvas -> stoichiometry table + 600 dpi TIFF + Vector PDF + Vector EPS
        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        h1 = wb.place(Mol.stamp("Brc1ccccc1", bond_length=wb.bond_length), at=(0.0, 0.0), name="ArBr")
        h2 = wb.place(Mol.stamp("OB(O)c1ccccc1", bond_length=wb.bond_length), at=(95.0, 0.0), name="PhB_OH2")
        h3 = wb.place(Mol.stamp("c1ccc(-c2ccccc2)cc1", bond_length=wb.bond_length), at=(260.0, 0.0), name="Biphenyl")
        wb.arrow(h2, h3, above="Pd(PPh3)4 (5 mol%), K2CO3 (2.0 equiv)", below="THF/H2O, 80 C", name="rxn1")

        stbl = generate_reaction_stoich_table(wb, limiting_mmol=1.0, limiting_mol="ArBr")
        self.assertTrue(stbl["ok"])
        self.assertGreaterEqual(len(stbl["rows"]), 5)  # 2 reactants + 2 arrow reagents + 1 product
        self.assertIn("| Component |", stbl["markdown"])
        self.assertIn("\t", stbl["tsv"])

        with tempfile.TemporaryDirectory() as td:
            out_base = Path(td) / "fig_pub"
            pub = export_publication_formats(wb, out_base, formats=("tiff", "pdf", "eps"), dpi=600)
            self.assertTrue(pub["ok"])
            tiff_p = Path(pub["files"]["tiff"])
            pdf_p = Path(pub["files"]["pdf"])
            eps_p = Path(pub["files"]["eps"])
            self.assertTrue(tiff_p.is_file() and pdf_p.is_file() and eps_p.is_file())

            with Image.open(tiff_p) as im:
                dpi_val = im.info.get("dpi")
                self.assertIsNotNone(dpi_val)
                self.assertAlmostEqual(float(dpi_val[0]), 600.0, delta=1.0)
            pdf_bytes = pdf_p.read_bytes()
            self.assertTrue(pdf_bytes.startswith(b"%PDF-1.4") and b"%%EOF" in pdf_bytes)
            eps_txt = eps_p.read_text(encoding="latin-1")
            self.assertTrue(eps_txt.startswith("%!PS-Adobe-3.0 EPSF-3.0") and "%%BoundingBox:" in eps_txt)

    def test_unified_dispatch_cs_do_mcp_app_rpc_and_guide_budget(self):
        from chemsmith.core_dispatch import dispatch_core_gesture
        from chemsmith.live import get_guide_text, run_action_script
        from chemsmith.mcp_server import dispatch_tool

        # Guide must remain compact <= 38 lines
        guide_lines = get_guide_text().splitlines()
        self.assertLessEqual(len(guide_lines), 38, f"Guide exceeded 38 lines: {len(guide_lines)}")

        with tempfile.TemporaryDirectory() as td:
            doc_p = Path(td) / "live_surgical.csmith.json"
            # Run v0.9.0 surgical verbs directly inside `cs do` action stream
            res_do = run_action_script(
                """
                new paper
                mol m1 c1ccccc1
                grow m1 1 Ph
                expand m1 Ph
                grow m1 para CF3 color=#1D4ED8
                reflow
                """,
                doc_path=doc_p,
                use_local_prefs=False,
            )
            self.assertTrue(res_do["ok"], res_do)
            self.assertTrue(doc_p.is_file())

            # Unified core_dispatch + MCP chem_app_rpc roundtrip
            som_r = dispatch_tool("chem_app_rpc", {"action": "som", "doc": str(doc_p), "mol": "m1"})
            self.assertTrue(som_r["ok"])
            self.assertGreaterEqual(len(som_r["atoms"]), 12)

            prop_r = dispatch_tool(
                "chem_app_rpc",
                {
                    "action": "propose",
                    "doc": str(doc_p),
                    "proposals": [
                        {
                            "id": "p_f",
                            "title": "Add F",
                            "target_mol": "m1",
                            "atom_ref": 2,
                            "action": {"op": "grow_substituent", "mol": "m1", "atom_ref": 2, "group": "F"},
                        }
                    ],
                },
            )
            self.assertTrue(prop_r["ok"])
            self.assertEqual(prop_r["pending_count"], 1)

            acc_r = dispatch_tool("chem_app_rpc", {"action": "accept_proposal", "doc": str(doc_p), "proposal_id": "p_f"})
            self.assertTrue(acc_r["ok"])
            self.assertEqual(acc_r["pending_count"], 0)

            ea_r = dispatch_core_gesture({"op": "elemental_analysis", "smiles": "CCO"})
            self.assertEqual(ea_r["formula"], "C2H6O")


if __name__ == "__main__":
    unittest.main()
