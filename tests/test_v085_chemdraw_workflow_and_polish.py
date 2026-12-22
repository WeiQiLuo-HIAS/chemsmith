"""End-to-end verification suite for ChemSmith Pro v0.8.5:
1. Honest version calibration (0.8.5 Pro track, 0.6.0 public core baseline).
2. Pose-locked progressive reaction derivation (`derive_reaction_step`), one-click reaction row
   cleanup (`cleanup_reaction`), and cross-molecule MCS/substructure alignment (`align_substructure`).
3. Open custom chemical nickname registry (`custom_nicknames.json`) with automatic O/S/NH &
   left-flipped derivative resolution (`ABz` -> `OABz`/`ABzO`) + exact 4-decimal MW/HRMS parity
   for folded `STol` & custom `OABz` groups.
4. Super reaction stoichiometry calculator (auto-expanded abbreviations + arrow catalyst/base/liquid
   density/solvent molarity + reverse mg->mmol + actual yield % + Agent handoff for custom reagents).
5. Complete 118-element IUPAC Periodic Table (`periodic_table.py`).
6. Controllable 3D depth fading (`apply_depth_fade`) & Enhanced Stereochemistry (`set_stereo_group`)
   with strict MDL V3000 `STEABS`/`STERAC`/`STEREL` collection export.
7. Battery/Electrochemistry, Inorganic/Lattice & Polymer pure-vector motifs + open custom vector
   motif registry (`materials_motifs.py`) with translation-tracking magnetic anchors.
8. Zero-manual self-describing capability discovery (`discover.py`) & error self-healing hints.
9. `cs do` action verbs, `HELP_TOPICS["workflow"]`, budget limits & Qt6 offscreen UI/demo smoke.
"""

from __future__ import annotations

import json
import os
import tempfile
import unittest
from pathlib import Path

from chemsmith import __version__
from chemsmith.chem_intel import compute_chem_properties, export_mol_sdf
from chemsmith.chem_polish import (
    apply_depth_fade,
    delete_custom_nickname,
    list_custom_nicknames,
    lookup_custom_nickname,
    register_custom_nickname,
    register_selection_as_nickname,
    set_stereo_group,
)
from chemsmith.core_dispatch import dispatch_core_gesture
from chemsmith.discover import discover_capabilities, suggest_for_unknown_op
from chemsmith.live import Canvas as LiveCanvas, Mol as LiveMol, get_guide_text, run_action_script
from chemsmith.materials_motifs import (
    MATERIALS_MOTIF_KINDS,
    add_materials_motif,
    delete_custom_motif,
    list_custom_motifs,
    register_custom_motif,
)
from chemsmith.periodic_table import get_periodic_table, lookup_element
from chemsmith.publishing import compute_elemental_analysis, generate_reaction_stoich_table
from chemsmith.reaction_workflow import align_substructure, cleanup_reaction, derive_reaction_step
from chemsmith.snap_align import _mol_primary_ring_center, get_object_anchors, snap_attach
from chemsmith.surgical import expand_abbreviation, grow_substituent
from chemsmith.workbench.canvas import Canvas
from chemsmith.workbench.mol import Mol


class TestV085ChemDrawWorkflowAndPolish(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp_dir = Path(self._tmp.name)
        self._prev_home = os.environ.get("CHEMSMITH_HOME")
        os.environ["CHEMSMITH_HOME"] = str(self.tmp_dir / ".chemsmith")

    def tearDown(self) -> None:
        if self._prev_home is None:
            os.environ.pop("CHEMSMITH_HOME", None)
        else:
            os.environ["CHEMSMITH_HOME"] = self._prev_home
        self._tmp.cleanup()

    def test_01_honest_version_calibration(self) -> None:
        repo = Path(__file__).resolve().parent.parent
        ag_pkg = json.loads((repo / "shells" / "antigravity" / "plugin.json").read_text(encoding="utf-8"))
        dsh_pkg = json.loads((repo / "shells" / "dsh" / "package.json").read_text(encoding="utf-8"))
        self.assertTrue(__version__.startswith(("0.9.", "1.")))
        self.assertEqual(__version__, ag_pkg["version"])
        self.assertEqual(ag_pkg["version"], dsh_pkg["version"])
        inst_txt = (repo / "scripts" / "build_windows_installer.py").read_text(encoding="utf-8")
        self.assertIn(f'APP_VERSION = "{ag_pkg["version"]}"', inst_txt)

    def test_02_derive_reaction_step_cleanup_and_substructure_align(self) -> None:
        wb = Canvas(preset="paper")
        bl = wb.bond_length
        wb.place(Mol.stamp("Brc1ccccc1"), at=(0.0, 0.0), name="sm")

        # 1. Pose-locked progressive reaction derivation with long condition text
        res_d = derive_reaction_step(
            wb,
            "sm",
            product_name="prod",
            replace={"Br": "Ph"},
            above="Pd(PPh3)4 (5 mol%), K2CO3 (2.0 eq)",
            below="PhB(OH)2, THF (0.1 M), 80 °C",
            highlight_color="#1D4ED8",
            bold_new=True,
            product_label="2a",
            yield_note="94%",
        )
        self.assertTrue(res_d["ok"])
        self.assertEqual(res_d["product"], "prod")
        self.assertGreater(res_d["arrow_length_bl"], 4.0)
        # Verify exact ring_center_y lock between reactant and cloned product
        _, y_sm = _mol_primary_ring_center(wb.get("sm"))
        _, y_pr = _mol_primary_ring_center(wb.get("prod"))
        self.assertAlmostEqual(y_sm, y_pr, delta=0.5)

        # 2. Scramble row positions and add a '+' and co-reactant, then one-click cleanup_reaction
        wb.place(Mol.stamp("OB(O)c1ccccc1"), at=(3.0 * bl, 2.2 * bl), name="boronic")
        wb.text("+", at=(1.8 * bl, -1.5 * bl), name="plus_1")
        wb.get("prod")._item.translate(0.0, 1.9 * bl)
        res_cl = cleanup_reaction(wb)
        self.assertTrue(res_cl["ok"])
        self.assertEqual(res_cl["collisions"], 0)
        _, y1 = _mol_primary_ring_center(wb.get("sm"))
        _, y2 = _mol_primary_ring_center(wb.get("boronic"))
        _, y3 = _mol_primary_ring_center(wb.get("prod"))
        self.assertAlmostEqual(y1, y2, delta=0.5)
        self.assertAlmostEqual(y1, y3, delta=0.5)

        # 3. Cross-molecule MCS substructure alignment with asymmetric substituents
        wb2 = Canvas(preset="paper")
        wb2.place(Mol.stamp("c1ccccc1"), at=(0.0, 0.0), name="a1")
        wb2.place(Mol.stamp("CCCCc1ccccc1"), at=(6.0 * bl, 2.5 * bl), name="a2")
        wb2.place(Mol.stamp("Cc1ccc(C(=O)OCC)cc1"), at=(13.0 * bl, -1.8 * bl), name="a3")
        res_al = align_substructure(wb2, ["a1", "a2", "a3"], anchor="mcs", axis="y")
        self.assertTrue(res_al["ok"])
        self.assertGreaterEqual(res_al["mcs_atoms"], 6)
        _, ry1 = _mol_primary_ring_center(wb2.get("a1"))
        _, ry2 = _mol_primary_ring_center(wb2.get("a2"))
        _, ry3 = _mol_primary_ring_center(wb2.get("a3"))
        self.assertAlmostEqual(ry1, ry2, delta=0.8)
        self.assertAlmostEqual(ry1, ry3, delta=0.8)

    def test_03_custom_nicknames_stol_and_abz_exact_mw_hrms_parity(self) -> None:
        # 1. Verify folded STol matches fully drawn 4-tolylthio benzene to 4 decimal places!
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("c1ccccc1"), at=(0.0, 0.0), name="ph_stol")
        grow_substituent(wb, "ph_stol", "1", "STol")
        ea_folded = compute_elemental_analysis("ph_stol", wb=wb)
        ea_truth = compute_elemental_analysis("c1ccccc1Sc2ccc(C)cc2")
        self.assertEqual(ea_folded["formula"], ea_truth["formula"])
        self.assertAlmostEqual(ea_folded["molecular_weight"], ea_truth["molecular_weight"], places=2)
        self.assertAlmostEqual(ea_folded["hrms"]["[M+H]+"], ea_truth["hrms"]["[M+H]+"], places=4)

        # 2. Register custom Yu-glycosylation ABz nickname -> auto-resolves ABz, OABz, and left-flipped ABzO!
        abz_smi = "[*]C(=O)c1ccccc1C#CC2CC2"
        reg = register_custom_nickname("ABz", abz_smi, category="glycosylation", note="Yu o-alkynylbenzoyl")
        self.assertTrue(reg["ok"])
        self.assertEqual(lookup_custom_nickname("ABz")[0], "ABz")
        oabz_hit = lookup_custom_nickname("OABz")
        abzo_hit = lookup_custom_nickname("ABzO")
        self.assertIsNotNone(oabz_hit)
        self.assertIsNotNone(abzo_hit)
        self.assertEqual(oabz_hit[0], "OABz")

        # Place Ph-OABz folded on canvas -> check MW & HRMS -> expand in place -> must match 100%!
        wb.place(Mol.stamp("c1ccccc1"), at=(120.0, 0.0), name="ph_oabz")
        g_res = grow_substituent(wb, "ph_oabz", "1", "OABz")
        ea_custom_folded = compute_elemental_analysis("ph_oabz", wb=wb)
        props_folded = compute_chem_properties("ph_oabz", wb=wb)
        expand_abbreviation(wb, "ph_oabz", g_res["new_node_id"])
        ea_custom_expanded = compute_elemental_analysis("ph_oabz", wb=wb)
        self.assertEqual(ea_custom_folded["formula"], ea_custom_expanded["formula"])
        self.assertAlmostEqual(ea_custom_folded["molecular_weight"], ea_custom_expanded["molecular_weight"], places=2)
        self.assertAlmostEqual(ea_custom_folded["hrms"]["[M+H]+"], ea_custom_expanded["hrms"]["[M+H]+"], places=4)
        self.assertAlmostEqual(props_folded["molecular_weight"], ea_custom_expanded["molecular_weight"], places=2)

        # Register canvas molecule directly as nickname, list & delete cleanly
        reg_sel = register_selection_as_nickname(wb, "ph_stol", "PhSTol")
        self.assertTrue(reg_sel["ok"])
        listed = list_custom_nicknames()
        self.assertGreaterEqual(listed["count"], 2)
        self.assertTrue(delete_custom_nickname("PhSTol")["ok"])

    def test_04_super_reaction_stoichiometry_calculator(self) -> None:
        # Register custom ABz so donor with OABz is accurately weighed
        register_custom_nickname("ABz", "[*]C(=O)c1ccccc1C#CC2CC2")
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("Brc1ccccc1"), at=(0.0, 0.0), name="donor")
        grow_substituent(wb, "donor", "para", "OABz")
        derive_reaction_step(
            wb,
            "donor",
            product_name="product",
            replace={"Br": "Ph"},
            above="Pd(PPh3)4 (5 mol%), K2CO3 (2.0 eq), Et3N (1.5 eq), MyLabLigand-X (10 mol%)",
            below="THF (0.1 M), 80 °C",
        )
        res = generate_reaction_stoich_table(
            wb,
            limiting_mmol=0.50,
            actual_yield_mg=140.0,
            place_on_canvas=True,
        )
        self.assertTrue(res["ok"])
        self.assertIsNotNone(res["canvas_table"])
        self.assertIsNotNone(res["actual_yield_pct"])
        by_name = {r["name"]: r for r in res["rows"]}
        # Arrow reagents resolved automatically with exact MW & liquid volume!
        self.assertAlmostEqual(by_name["Pd(PPh3)4"]["mw"], 1155.56, delta=0.5)
        self.assertIsNotNone(by_name["Pd(PPh3)4"]["mass_mg"])
        self.assertAlmostEqual(by_name["K2CO3"]["mw"], 138.21, delta=0.5)
        self.assertIsNotNone(by_name["Et3N"]["volume_ul"])
        # THF (0.1 M) at 0.50 mmol -> 5.0 mL solvent
        self.assertAlmostEqual(by_name["THF"]["volume_ml"], 5.0, delta=0.05)
        # Unknown self-made ligand flagged gracefully for Agent handoff
        unres_names = [u["name"] for u in res["unresolved_reagents"]]
        self.assertIn("MyLabLigand-X", unres_names)

        # Reverse calculation from weighed limiting_mass_mg
        res_mg = generate_reaction_stoich_table(wb, limiting_mass_mg=180.0)
        self.assertTrue(res_mg["ok"])
        self.assertGreater(res_mg["limiting_mmol"], 0.1)

    def test_05_periodic_table_depth_fade_and_v3000_stereo_groups(self) -> None:
        # 1. Full 118-element IUPAC Periodic Table
        pt = get_periodic_table()
        self.assertTrue(pt["ok"])
        self.assertEqual(pt["count"], 118)
        self.assertEqual(lookup_element("Pd")["number"], 46)
        self.assertEqual(lookup_element("钯")["symbol"], "Pd")
        self.assertEqual(lookup_element(79)["symbol"], "Au")
        lanth = get_periodic_table(category="lanthanide")
        self.assertEqual(lanth["count"], 15)

        # 2. Controllable 3D depth fade (auto, manual, reset)
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("C[C@H](O)c1ccccc1"), at=(0.0, 0.0), name="chiral1")
        df_auto = apply_depth_fade(wb, "chiral1", mode="auto")
        self.assertTrue(df_auto["ok"])
        self.assertGreater(df_auto["faded_bonds"] + df_auto["mid_bonds"], 0)
        df_man = apply_depth_fade(wb, "chiral1", mode="manual", back_ring="R1", fade_color="#94A3B8")
        self.assertTrue(df_man["ok"])
        self.assertGreaterEqual(df_man["faded_atoms"], 6)
        df_rst = apply_depth_fade(wb, "chiral1", reset=True)
        self.assertTrue(df_rst["ok"])
        self.assertTrue(all(b.get("color", "#000000") == "#000000" for b in wb.get("chiral1").mol._bonds))

        # 3. Enhanced Stereochemistry (`abs`, `and`, `or`, `rac`) & strict MDL V3000 SDF export
        for gtype, expected_tag in (("abs", "MDLV30/STEABS"), ("and", "MDLV30/STERAC1"), ("or", "MDLV30/STEREL1")):
            sg = set_stereo_group(wb, "chiral1", group_type=gtype, group_id=1)
            self.assertTrue(sg["ok"])
            self.assertGreaterEqual(len(sg["atoms"]), 1)
            sdf_p = self.tmp_dir / f"stereo_{gtype}.sdf"
            exp = export_mol_sdf(wb, sdf_p, mol_names=["chiral1"], v3000=True)
            self.assertTrue(exp["ok"])
            self.assertGreaterEqual(exp["v3000_stereo_groups"], 1)
            sdf_txt = sdf_p.read_text(encoding="utf-8")
            self.assertIn("M  V30 BEGIN COLLECTION", sdf_txt)
            self.assertIn(expected_tag, sdf_txt)

    def test_06_materials_motifs_custom_motif_registry_and_discover(self) -> None:
        self.assertEqual(len(MATERIALS_MOTIF_KINDS), 12)
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("c1ccccc1"), at=(0.0, 0.0), name="mol1")
        r_bat = add_materials_motif(wb, "battery_cell", target="mol1", side="right", label="Li-ion", name="cell1")
        r_oct = add_materials_motif(wb, "octahedron", at_bl=(0.0, 6.0), label="TiO6", name="oct1")
        r_pol = add_materials_motif(wb, "block_copolymer", at_bl=(6.0, 6.0), label="PS-b-PEO", name="poly1")
        self.assertTrue(r_bat["ok"] and r_oct["ok"] and r_pol["ok"])

        # Translate battery cell and verify relative magnetic anchors follow translation accurately!
        a_before = get_object_anchors(wb, "cell1")["anchors_pt"]["cathode"]
        wb.get("cell1")._item.translate(50.0, 20.0)
        a_after = get_object_anchors(wb, "cell1")["anchors_pt"]["cathode"]
        self.assertAlmostEqual(a_after[0], a_before[0] + 50.0, delta=0.5)
        self.assertAlmostEqual(a_after[1], a_before[1] + 20.0, delta=0.5)

        # Snap mol1 straight onto polymer_chain head anchor via bond
        sn = snap_attach(wb, "mol1:atom_right", "poly1:head", mode="connect_bond")
        self.assertTrue(sn["ok"])

        # Register & place a custom user/Agent vector motif
        reg_m = register_custom_motif(
            "solid_state_stack",
            {
                "rects": [{"x0": -0.5, "y0": -0.3, "x1": 0.5, "y1": 0.3, "fill": "#DBEAFE", "stroke": "#1D4ED8"}],
                "texts": [{"text": "LLZO", "x": 0.0, "y": 0.0, "bold": True}],
            },
            domain="battery",
            summary="固态电解质压片",
            anchors={"top_port": [0.0, -0.3]},
        )
        self.assertTrue(reg_m["ok"])
        r_cust = add_materials_motif(wb, "solid_state_stack", at_bl=(14.0, 6.0), name="ss1")
        self.assertTrue(r_cust["ok"])
        self.assertIn("top_port", get_object_anchors(wb, "ss1")["anchors_pt"])
        self.assertGreaterEqual(list_custom_motifs()["count"], 1)
        self.assertTrue(delete_custom_motif("solid_state_stack")["ok"])

        # Zero-manual self-describing discovery & self-healing unknown op error
        d_bat = discover_capabilities("电池")
        self.assertTrue(d_bat["ok"])
        self.assertTrue(any(m["op"] == "materials_motif" for m in d_bat["matches"]))
        d_ab = discover_capabilities("缩写")
        self.assertTrue(any(m["op"] == "nickname_register" for m in d_ab["matches"]))
        hint = suggest_for_unknown_op("battery")
        self.assertIn("materials_motif", hint)

        # Dispatch unknown op raises helpful self-healing ValueError
        with self.assertRaises(ValueError) as ctx:
            dispatch_core_gesture({"op": "polymer_magic"})
        err_txt = str(ctx.exception)
        self.assertTrue(
            any(k in err_txt for k in ("materials_motif", "polymer", "copolymer_brackets")),
            f"Expected polymer suggestion, got: {err_txt}",
        )

    def test_07_cs_do_workflow_budgets_and_offscreen_qt_smoke(self) -> None:
        # Strict public API & guide budgets
        mol_pub = [k for k in dir(LiveMol) if not k.startswith("_") and callable(getattr(LiveMol, k))]
        cv_pub = [k for k in dir(LiveCanvas) if not k.startswith("_") and callable(getattr(LiveCanvas, k))]
        self.assertLessEqual(len(mol_pub), 10)
        self.assertLessEqual(len(cv_pub), 14)
        guide = get_guide_text()
        self.assertLessEqual(len(guide.splitlines()), 38)

        # Run new cs do workflow verbs + materials verb end-to-end
        out_base = self.tmp_dir / "wf_test"
        res = run_action_script(
            f"""
            new paper
            mol sm Brc1ccccc1
            derive sm as=prod replace="Br:Ph" above="Pd(PPh3)4 (5 mol%), K2CO3 (2.0 eq)" below="THF (0.1 M)" color=#1D4ED8 bold=true label="2a" yield="94%"
            cleanrxn
            alignsub sm,prod anchor=mcs axis=y
            depthfade prod mode=auto
            stereogrp prod rac
            materials bat1 battery_cell at=0,6 label="Li-ion"
            stoich mmol=0.5 place=true
            export {out_base.as_posix()} formats=json,cdxml,svg
            """
        )
        self.assertTrue(res["ok"])
        self.assertTrue(out_base.with_suffix(".cdxml").is_file())

        # Offscreen Qt6 smoke: verify dual-ended oral demo bubbles & PeriodicTableDialog instantiate cleanly
        os.environ["QT_QPA_PLATFORM"] = "offscreen"
        os.environ["CHEMSMITH_DISABLE_IPC"] = "1"
        from PySide6.QtWidgets import QApplication
        from chemsmith.desktop_app import (
            ChemSmithMainWindow,
            CustomNicknamesDialog,
            DEMO_BANNER_PREFIX,
            PeriodicTableDialog,
        )

        app = QApplication.instance() or QApplication([])
        pt_dlg = PeriodicTableDialog()
        self.assertIsNotNone(pt_dlg)
        pt_dlg.close()

        nk_dlg = CustomNicknamesDialog(home=self.tmp_dir / ".chemsmith")
        self.assertIsNotNone(nk_dlg)
        nk_dlg.close()

        # Verify Zelda-style connect card copy (no feature-menu dump, discover-ready)
        from chemsmith.shell_hub import write_canvas_connect_card

        card_info = write_canvas_connect_card(self.tmp_dir / "demo_ui.csmith.json", home=self.tmp_dir / ".chemsmith")
        card_txt = Path(card_info["card_path"]).read_text(encoding="utf-8")
        self.assertIn("不要罗列长功能清单", card_txt)
        self.assertIn("discover", card_txt)

        win = ChemSmithMainWindow(self.tmp_dir / "demo_ui.csmith.json", home=self.tmp_dir / ".chemsmith", force_demo=True)
        win._start_live_demo()
        self.assertIn(DEMO_BANNER_PREFIX, win.lbl_demo_banner.text())
        self.assertTrue(win.demo_chat_strip.isVisibleTo(win))
        self.assertTrue(win.btn_demo_prompt.isVisibleTo(win))
        self.assertIn("Suzuki", win.btn_demo_prompt.text())
        self.assertFalse(win.empty_spark_bar.isVisibleTo(win))

        # Step 1 user click -> draws bromobenzene + coupled product + fitted arrow
        win._advance_zelda_demo_step()
        self.assertIn("PhBr (1a)", [it.name for it in win._demo_wb._items])
        self.assertIn("Product (2a)", [it.name for it in win._demo_wb._items])
        win.canvas_view.skip_ai_playback()
        win._on_ai_queue_finished()
        self.assertEqual(win._demo_stage, 2)
        self.assertTrue(win.btn_demo_prompt.isVisibleTo(win))
        self.assertIn("红笔圈改", win.btn_demo_prompt.text())

        # Step 2 user click -> adds STol in-place + places real stoichiometry table below
        win._advance_zelda_demo_step()
        self.assertIn("stoichiometry_table", [it.name for it in win._demo_wb._items])
        win.canvas_view.skip_ai_playback()
        win._on_ai_queue_finished()
        self.assertTrue(win._demo_completed)
        self.assertFalse(win.btn_demo_prompt.isVisibleTo(win))

        # Exiting demo to empty canvas reveals quiet ground-glint sparks; placing an item auto-hides them
        win._cleanup_demo_state(restore_orig=True)
        self.assertFalse(win.demo_chat_strip.isVisibleTo(win))
        self.assertTrue(win.empty_spark_bar.isVisibleTo(win))
        win._act_insert_materials_motif("battery_cell", "锂电池剖面")
        self.assertFalse(win.empty_spark_bar.isVisibleTo(win))
        win.close()
        app.processEvents()


if __name__ == "__main__":
    unittest.main()
