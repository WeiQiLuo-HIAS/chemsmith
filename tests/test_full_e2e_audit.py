"""Comprehensive End-to-End Regression & IUPAC Compliance Audit Suite.

Locks in all verified chemical, IUPAC graphical, geometric, stoichiometry,
core-dispatch, MCP side-pane, and offscreen Qt6 desktop invariants.
"""
from __future__ import annotations

import math
import os
import tempfile
import unittest
from pathlib import Path

os.environ.setdefault("CHEMSMITH_DISABLE_IPC", "1")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from rdkit import Chem

from chemsmith.canvas.vector_doc import VArrow, cdxml_to_vector_doc
from chemsmith.chem_intel import build_biopolymer, check_structure_full
from chemsmith.core_dispatch import dispatch_core_gesture
from chemsmith.physics_layout import ripple_shift
from chemsmith.studio import StudioState
from chemsmith.surgical import _get_mol_item
from chemsmith.synthesis_scheme import MECH_SYMBOLS
from chemsmith.visual_diff import list_checkpoints
from chemsmith.workbench.canvas import Canvas
from chemsmith.workbench.mol import Mol
from chemsmith.workbench.rich import parse_workbench_text


class TestFullE2EAudit(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="cs_e2e_audit_")
        self.tmp = Path(self._tmp.name)
        self.home = self.tmp / "home"
        self.home.mkdir(parents=True, exist_ok=True)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_biopolymer_dna_rna_isolated_rings_and_beta_d_stereo(self) -> None:
        wb = Canvas(preset="paper", use_local_prefs=False)
        res_dna = build_biopolymer(wb, "5'-AT-3'", kind="dna", mode="structure", name="dna_at")
        self.assertTrue(res_dna["ok"])
        m_dna = Chem.MolFromSmiles(res_dna["smiles"])
        self.assertIsNotNone(m_dna)
        ring_sizes = sorted(len(r) for r in m_dna.GetRingInfo().AtomRings())
        # Two 5-membered deoxyribose rings + 5/6 adenine bicyclic + 6 thymine = [5, 5, 5, 6, 6]
        self.assertEqual(ring_sizes, [5, 5, 5, 6, 6])

        res_rna = build_biopolymer(wb, "5'-AU-3'", kind="rna", mode="structure", name="rna_au")
        self.assertTrue(res_rna["ok"])
        m_rna = Chem.MolFromSmiles(res_rna["smiles"])
        self.assertIsNotNone(m_rna)
        self.assertEqual(sorted(len(r) for r in m_rna.GetRingInfo().AtomRings()), [5, 5, 5, 6, 6])

        # Singular mode="bead" aliases cleanly to schematic beads
        res_bead = build_biopolymer(wb, "5'-ATCG-3'", kind="dna", mode="bead", name="dna_beads")
        self.assertTrue(res_bead["ok"])
        self.assertEqual(res_bead["mode"], "beads")

    def test_copolymer_brackets_uniform_bonds_and_two_monomer_mode(self) -> None:
        doc = self.tmp / "copoly.csmith.json"
        res = dispatch_core_gesture(
            {
                "doc": str(doc),
                "op": "copolymer_brackets",
                "kind": "block",
                "monomers": ["CC(C(=O)OC)", "CC(c1ccccc1)"],
                "at_bl": [0, 0],
            },
            home=self.home,
        )
        self.assertTrue(res["ok"])
        wb = Canvas.load_doc(doc)
        bl = float(wb.bond_length or 25.2)
        vd_items = [it for it in wb._items if it.__class__.__name__ == "_VectorDrawingItem"]
        self.assertTrue(vd_items)
        # Ensure all horizontal/angled continuation lines stay bounded (no stretched 2x+ rods)
        for vdi in vd_items:
            for ln in getattr(vdi, "lines", []) or []:
                dx = float(ln["x1"]) - float(ln["x0"])
                dy = float(ln["y1"]) - float(ln["y0"])
                seg_len = math.hypot(dx, dy)
                # Bracket uprights or continuation bonds; continuation bonds must never exceed 1.45 BL
                if abs(dx) > 0.35 * bl:
                    self.assertLessEqual(seg_len, 1.45 * bl, f"Stretched polymer bond detected: {seg_len / bl:.2f} BL")

    def test_chair_flip_parallel_edges_and_unit_bond_lengths(self) -> None:
        doc = self.tmp / "chair.csmith.json"
        res = dispatch_core_gesture(
            {
                "doc": str(doc),
                "ops": [
                    {"op": "add_mol", "smiles": "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", "name": "glc", "at_bl": [0, 0]},
                    {"op": "chair_flip", "mol": "glc", "as": "glc_1c4", "add_equilibrium": True},
                ],
            },
            home=self.home,
        )
        self.assertTrue(res["ok"])
        wb = Canvas.load_doc(doc)
        bl = float(wb.bond_length or 25.2)
        m_1c4 = wb.get("glc_1c4").mol
        # Verify ring bonds are strictly uniform ~1.00 BL and opposite pairs are parallel
        rinfo = m_1c4._detect_sugar_ring()
        self.assertIsNotNone(rinfo)
        ring = rinfo["ring_order"]
        self.assertEqual(len(ring), 6)
        vecs = []
        for i in range(6):
            u, v = m_1c4._nodes[ring[i]], m_1c4._nodes[ring[(i + 1) % 6]]
            dx, dy = float(v["x"]) - float(u["x"]), float(v["y"]) - float(u["y"])
            L = math.hypot(dx, dy)
            self.assertAlmostEqual(L / bl, 1.0, delta=0.05)
            vecs.append((dx / L, dy / L))
        for i in range(3):
            # Opposite edges cancel: vec[i] + vec[i+3] == (0, 0)
            self.assertAlmostEqual(vecs[i][0] + vecs[i + 3][0], 0.0, delta=0.05)
            self.assertAlmostEqual(vecs[i][1] + vecs[i + 3][1], 0.0, delta=0.05)

    def test_chem_arrows_retro_spacing_and_resonance_double_head(self) -> None:
        doc = self.tmp / "arrows.csmith.json"
        res = dispatch_core_gesture(
            {
                "doc": str(doc),
                "ops": [
                    {"op": "add_mol", "smiles": "CC(=O)c1ccccc1", "name": "m1", "at_bl": [0, 0]},
                    {"op": "add_mol", "smiles": "c1ccccc1Br", "name": "m2", "right_of": "m1", "gap_bl": 3.5},
                    {"op": "chem_arrow", "source": "m1", "target": "m2", "kind": "retro", "name": "a_retro"},
                    {"op": "add_mol", "smiles": "CC(=O)[O-]", "name": "m3", "right_of": "m2", "gap_bl": 2.5},
                    {"op": "add_mol", "smiles": "CC([O-])=O", "name": "m4", "right_of": "m3", "gap_bl": 3.5},
                    {"op": "chem_arrow", "source": "m3", "target": "m4", "kind": "resonance", "name": "a_res"},
                ],
            },
            home=self.home,
        )
        self.assertTrue(res["ok"])
        wb = Canvas.load_doc(doc)
        cdxml_p = self.tmp / "arrows.cdxml"
        wb.save(cdxml_p, emit_cdx=False, emit_png=False, run_verify=False)
        vdoc = cdxml_to_vector_doc(cdxml_p)
        varrows = [it for it in vdoc.items if isinstance(it, VArrow)]
        retro_arrows = [a for a in varrows if (a.arrow_style or "").lower() == "angle"]
        res_arrows = [a for a in varrows if (a.head_style or "").lower() == "full" and (a.tail_style or "").lower() == "full"]
        self.assertEqual(len(retro_arrows), 1)
        # Retro shaft_spacing in pt must be realistic (~3-8 pt), NEVER raw 260 CDXML percent!
        self.assertLessEqual(retro_arrows[0].shaft_spacing, 12.0)
        self.assertEqual(len(res_arrows), 1)

    def test_enantiomer_mirror_flips_double_position_and_stereo_group_avoids_cip(self) -> None:
        doc = self.tmp / "enant.csmith.json"
        res = dispatch_core_gesture(
            {
                "doc": str(doc),
                "ops": [
                    {"op": "add_mol", "smiles": "C[C@H](O)c1ccccc1", "name": "alc", "at_bl": [0, 0]},
                    {"op": "cip", "mol": "alc", "annotate": True},
                    {"op": "stereo_group", "mol": "alc", "group_type": "abs", "annotate": True},
                    {"op": "enantiomer", "mol": "alc", "mode": "mirror", "as": "alc_ent"},
                ],
            },
            home=self.home,
        )
        self.assertTrue(res["ok"])
        wb = Canvas.load_doc(doc)
        orig_dp = [b.get("double_position") for b in wb.get("alc").mol._bonds if str(b.get("order")) == "2"]
        mirr_dp = [b.get("double_position") for b in wb.get("alc_ent").mol._bonds if str(b.get("order")) == "2"]
        self.assertEqual(len(orig_dp), 3)
        for o_d, m_d in zip(orig_dp, mirr_dp):
            if o_d in ("Left", "Right"):
                self.assertNotEqual(o_d, m_d, "Mirror enantiomer must invert ring DoublePosition Left <-> Right")

        # Verify CIP and stereo_group labels do not collide
        cip_its = [it for it in wb._items if "cip" in str(getattr(it, "semantic_role", "") or getattr(it, "name", "")).lower()]
        sg_its = [it for it in wb._items if str(getattr(it, "semantic_role", "")) == "stereo_group_label"]
        self.assertTrue(cip_its and sg_its)
        cb = cip_its[0].bbox()
        sb = sg_its[0].bbox()
        dist = math.hypot(0.5 * (cb[0] + cb[2]) - 0.5 * (sb[0] + sb[2]), 0.5 * (cb[1] + cb[3]) - 0.5 * (sb[1] + sb[3]))
        self.assertGreater(dist, 10.0, f"CIP and stereo_group labels collided (dist={dist:.1f} pt)")

    def test_custom_nicknames_stol_abz_exact_mw_and_stoich_dedup(self) -> None:
        dispatch_core_gesture(
            {"op": "nickname_register", "abbr": "STol", "smiles": "[*]Sc1ccc(C)cc1", "category": "thio"},
            home=self.home,
        )
        dispatch_core_gesture(
            {"op": "nickname_register", "abbr": "ABz", "smiles": "[*]C(=O)c1ccccc1C#Cc2ccccc2", "category": "glyco"},
            home=self.home,
        )
        doc = self.tmp / "nick.csmith.json"
        dispatch_core_gesture(
            {
                "doc": str(doc),
                "ops": [
                    {"op": "add_mol", "smiles": "c1ccccc1Br", "name": "m_stol", "at_bl": [0, 0]},
                    {"op": "set_label", "mol": "m_stol", "old": "Br", "new": "STol"},
                    {"op": "add_mol", "smiles": "c1ccccc1Br", "name": "m_abz", "at_bl": [6, 0]},
                    {"op": "set_label", "mol": "m_abz", "old": "Br", "new": "ABz"},
                ],
            },
            home=self.home,
        )
        ea_stol = dispatch_core_gesture({"doc": str(doc), "op": "elemental_analysis", "mol": "m_stol"}, home=self.home)
        ea_abz = dispatch_core_gesture({"doc": str(doc), "op": "elemental_analysis", "mol": "m_abz"}, home=self.home)
        self.assertEqual(ea_stol["formula"], "C13H12S")
        self.assertAlmostEqual(float(ea_stol["molecular_weight"]), 200.31, delta=0.25)
        self.assertEqual(ea_abz["formula"], "C21H14O")
        self.assertAlmostEqual(float(ea_abz["molecular_weight"]), 282.34, delta=0.35)

        # Verify reaction_table deduplicates extra_reagents matching arrow-parsed reagents
        doc_rxn = self.tmp / "rxn_dedup.csmith.json"
        res_rxn = dispatch_core_gesture(
            {
                "doc": str(doc_rxn),
                "ops": [
                    {"op": "add_mol", "smiles": "Brc1ccc(C)cc1", "name": "sm", "at_bl": [0, 0]},
                    {"op": "add_mol", "smiles": "Cc1ccccc1", "name": "pr", "right_of": "sm", "gap_bl": 4.0},
                    {"op": "add_arrow", "from": "sm", "to": "pr", "above": "K2CO3 (2.0 equiv)", "below": "THF"},
                    {
                        "op": "reaction_table",
                        "limiting_mol": "sm",
                        "limiting_mmol": 1.0,
                        "extra_reagents": [{"name": "K2CO3", "equiv": 2.0, "role": "Base"}],
                        "place_on_canvas": False,
                    },
                ],
            },
            home=self.home,
        )
        rows = res_rxn["results"][-1]["rows"]
        k2co3_rows = [r for r in rows if str(r.get("name", "")).lower() == "k2co3"]
        self.assertEqual(len(k2co3_rows), 1, f"Duplicate K2CO3 rows in stoich table: {rows}")

    def test_green_book_italics_rich_parser_and_hv_symbol(self) -> None:
        self.assertEqual(MECH_SYMBOLS["hv"][0], "*h*ν")
        spans = parse_workbench_text("p*K*_{a1}", auto_chem=True)
        # Ensure literal '*' is NOT emitted and K is italic
        joined = "".join(s.text for s in spans)
        self.assertNotIn("*", joined)
        self.assertTrue(any(s.text == "K" and s.italic for s in spans))
        # Ensure excited-state π* stays literal asterisk without broken italics
        spans_pi = parse_workbench_text("π*", auto_chem=False)
        self.assertIn("*", "".join(s.text for s in spans_pi))

    def test_dispatch_checkpoints_edit_part_expand_flipped_and_unnamed_item_id(self) -> None:
        doc = self.tmp / "cp.csmith.json"
        dispatch_core_gesture(
            {"doc": str(doc), "ops": [{"op": "add_mol", "smiles": "c1ccccc1", "name": "bz", "at_bl": [0, 0]}]},
            home=self.home,
        )
        # Second mutation must record a pre-AI checkpoint automatically (fixed label= bug)
        dispatch_core_gesture(
            {"doc": str(doc), "ops": [{"op": "grow", "mol": "bz", "atom_ref": 1, "group": "OTf"}]},
            home=self.home,
        )
        self.assertGreaterEqual(len(list_checkpoints(doc)), 1)

        # expand must resolve "OTf" even if flipped to "TfO" on left side of ring
        res_exp = dispatch_core_gesture(
            {"doc": str(doc), "op": "expand", "mol": "bz", "atom_ref": "OTf"},
            home=self.home,
        )
        self.assertTrue(res_exp["ok"])

        # edit_part via core_dispatch must succeed cleanly (no stray label_dx_bl kwarg)
        dispatch_core_gesture(
            {"doc": str(doc), "op": "labware", "kind": "rbf", "at_bl": [8, 0], "name": "f1"},
            home=self.home,
        )
        ip = dispatch_core_gesture({"doc": str(doc), "op": "inspect_parts", "target": "f1"}, home=self.home)
        first_part_id = ip["parts"][0]["part_id"]
        res_ep = dispatch_core_gesture(
            {"doc": str(doc), "op": "edit_part", "target": "f1", "part": first_part_id, "color": "#1D4ED8"},
            home=self.home,
        )
        self.assertTrue(res_ep["ok"])

        # Unnamed item_id fallback across surgical / physics_layout / chem_intel
        wb = Canvas(preset="paper", use_local_prefs=False)
        wb.place(Mol.stamp("c1ccccc1", bond_length=25.2), at=(40.0, 40.0))
        it0 = wb._items[0]
        it0.name = None
        tid = it0.item_id
        self.assertIs(_get_mol_item(wb, tid)[0], it0)
        self.assertTrue(check_structure_full(wb, tid)["ok"])
        self.assertTrue(ripple_shift(wb, tid, dx_bl=0.5)["ok"])

    def test_sidepane_html_has_non_overlapping_top_overlay_container(self) -> None:
        html_path = Path(__file__).resolve().parents[1] / "src" / "chemsmith" / "assets" / "mcp_app_canvas.html"
        html = html_path.read_text(encoding="utf-8")
        self.assertIn("stage-overlay-top", html)
        self.assertIn("flex-wrap: wrap", html)

    def test_offscreen_qt6_desktop_handles_and_props_dock(self) -> None:
        try:
            from PySide6.QtWidgets import QApplication
            from chemsmith.desktop_app import ChemSmithMainWindow
        except Exception:
            self.skipTest("PySide6 not available in test environment")

        app = QApplication.instance() or QApplication([])
        doc_qt = self.tmp / "qt_doc.csmith.json"
        wb_qt = Canvas(preset="paper", use_local_prefs=False)
        wb_qt.place(Mol.stamp("c1ccccc1", bond_length=25.2), name="bz_qt", at=(80.0, 80.0))
        wb_qt.save_doc(doc_qt, notify_live=False)
        win = ChemSmithMainWindow(doc_qt, home=self.home)
        try:
            self.assertIsNotNone(getattr(win, "element_props_dock", None))
            self.assertGreaterEqual(win.element_props_dock.minimumWidth(), 280)
            win.element_props_dock.show()
            app.processEvents()
            self.assertTrue(win.element_props_dock.isVisible())
        finally:
            win.close()
            app.processEvents()

    def test_v092_audit_fixes_selectfluor_layers_eln_export_and_grounding_mh(self) -> None:
        from rdkit import Chem
        from chemsmith.chem_name import _CANONICAL_NAME_TO_SMILES
        from chemsmith.chem_grounding import ground_molecule_facts

        # 1. Every built-in canonical name in chem_name.py (including Selectfluor) must parse cleanly
        bad = [k for k, smi in _CANONICAL_NAME_TO_SMILES.items() if Chem.MolFromSmiles(smi) is None]
        self.assertEqual(bad, [], f"Invalid SMILES in chem_name: {bad}")

        # 2. Layers create/assign/set_visibility + grounding m_plus_h_mz + export_pub all 7 formats
        doc = self.tmp / "v092_audit.csmith.json"
        r = dispatch_core_gesture(
            {
                "doc": str(doc),
                "ops": [
                    {"op": "place_named", "name": "aspirin", "mol_name": "aspirin", "at_bl": [0, 0]},
                    {"op": "place_named", "name": "salicylic acid", "mol_name": "salicylic", "right_of": "aspirin", "gap_bl": 2.5},
                    {"op": "chem_arrow", "source": "aspirin", "target": "salicylic", "kind": "solid", "above": "H2O, H+", "below": "88%"},
                    {"op": "layers", "action": "create", "layer": "draft_notes"},
                    {"op": "layers", "action": "assign", "target": "salicylic", "layer": "draft_notes"},
                    {"op": "layers", "action": "set_visibility", "layer": "draft_notes", "visible": True},
                    {"op": "export_pub", "out_base": str(self.tmp / "all7"), "formats": ["svg", "png", "tiff", "pdf", "eps", "cdxml", "cdx"], "dpi": 300},
                ],
            },
            home=self.home,
        )
        self.assertTrue(r["ok"])
        files = r["results"][-1]["files"]
        for ext in ("svg", "png", "tiff", "pdf", "eps", "cdxml", "cdx"):
            self.assertIn(ext, files)
            self.assertTrue(Path(files[ext]).is_file() and Path(files[ext]).stat().st_size > 100)

        # Grounding exposes accurate m_plus_h_mz for aspirin (~181.0495)
        wb = Canvas.load_doc(doc, use_local_prefs=False)
        facts = ground_molecule_facts(wb, "aspirin")
        self.assertAlmostEqual(float(facts["hrms"]["m_plus_h_mz"]), 181.0495, delta=0.002)

        # 3. ELN record properly formats structured reagents, secondary reactant equiv, and yield_pct
        eln = dispatch_core_gesture(
            {
                "doc": str(doc),
                "op": "eln_record",
                "title": "Suzuki Coupling",
                "reactants": [
                    {"name": "4-bromotoluene", "smiles": "Cc1ccc(Br)cc1", "equiv": 1.0},
                    {"name": "phenylboronic acid", "smiles": "OB(O)c1ccccc1", "equiv": 1.2},
                ],
                "reagents": [{"name": "Pd(PPh3)4", "loading": "5 mol %"}, {"name": "K2CO3", "equiv": 2.0}],
                "products": [{"name": "4-methylbiphenyl", "smiles": "Cc1ccc(-c2ccccc2)cc1", "yield_pct": 91.0}],
                "scale_mmol": 1.0,
            },
            home=self.home,
        )
        self.assertTrue(eln["ok"])
        exp_txt = str(eln.get("si_experimental_en") or "")
        self.assertNotIn("{'name'", exp_txt)
        self.assertIn("1.2 equiv", exp_txt)
        self.assertIn("91% yield", exp_txt)

    def test_v092_field_fixes_dsh_integrate_tour_ligands_lonepair_and_sphere_cap(self) -> None:
        from chemsmith.assistant_hub import is_onboarding_dismissed, mark_onboarding_dismissed
        from chemsmith.desktop_ipc import summarize_doc_for_human
        from chemsmith.host_integrate import (
            BEGIN_MARKER,
            inspect_host_integrations,
            install_host_integrations,
            uninstall_host_integrations,
        )
        from chemsmith.workbench import Mol

        # 1. DSH host_integrate registers real desktop profile MCP with backup & skips scratch profiles
        fake_user = self.tmp / "fake_user"
        fake_app = self.tmp / "fake_app"
        fake_app.mkdir(parents=True)
        (fake_app / "cs.exe").write_bytes(b"MZ")
        (fake_app / "ChemSmith.exe").write_bytes(b"MZ")
        (fake_user / ".dsh" / "marketplace").mkdir(parents=True)
        (fake_user / ".dsh" / "marketplace" / "config.json").write_text('{"targetProfile":"desktop"}', encoding="utf-8")
        desk_p = fake_user / ".dsh" / "profiles" / "desktop"
        desk_p.mkdir(parents=True)
        (desk_p / "cordis.patch.yml").write_text("- id: keep-me\n  name: '@deepseek-ai/demo'\n", encoding="utf-8")
        junk_p = fake_user / ".dsh" / "profiles" / "wb-t0099"
        junk_p.mkdir(parents=True)
        (junk_p / "cordis.patch.yml").write_text("[]\n", encoding="utf-8")

        r_ins = install_host_integrations(str(fake_app), user_home=fake_user)
        self.assertTrue(r_ins["ok"] and "DSH" in r_ins["connected_hosts"])
        self.assertIn(BEGIN_MARKER, (desk_p / "cordis.patch.yml").read_text(encoding="utf-8"))
        self.assertTrue((desk_p / "cordis.patch.yml.bak-pre-chemsmith").is_file())
        self.assertNotIn(BEGIN_MARKER, (junk_p / "cordis.patch.yml").read_text(encoding="utf-8"))
        st = inspect_host_integrations(user_home=fake_user)
        self.assertEqual(st["dsh_mcp_profiles"], ["desktop"])
        uninstall_host_integrations(user_home=fake_user)
        self.assertNotIn(BEGIN_MARKER, (desk_p / "cordis.patch.yml").read_text(encoding="utf-8"))
        self.assertIn("keep-me", (desk_p / "cordis.patch.yml").read_text(encoding="utf-8"))

        # 2. Versioned onboarding tour re-triggers over legacy unversioned json + human Chinese pill title
        legacy_home = self.tmp / "legacy_home"
        legacy_home.mkdir(parents=True)
        (legacy_home / "onboarding_seen.json").write_text('{"dismissed": true}', encoding="utf-8")
        self.assertFalse(is_onboarding_dismissed(home=legacy_home))
        mark_onboarding_dismissed(True, home=legacy_home)
        self.assertTrue(is_onboarding_dismissed(home=legacy_home))
        pill_info = summarize_doc_for_human(legacy_home / "_onboarding_demo.csmith.json")
        self.assertEqual(pill_info["display_name"], "演示画布")

        # 3. Top-journal fixes: OH lone_pair clears H text, BINAP/XPhos fold PPh2/PCy2 while PPh3 stays unfolded,
        #    ferrocene sandwich builds cleanly, and sphere_cap replaces terminal STol text cleanly
        m_meoh = Mol.stamp("CO", style_pack="acs1996")
        m_meoh.decorate("O", "lone_pair", color="#2563EB")
        lp = next(d for d in m_meoh._decorations if d.get("symbol_type") == "LonePair")
        o_nd = next(nd for nd in m_meoh._nodes.values() if int(nd.get("element", 6)) == 8)
        self.assertLess(float(lp["y"]), float(o_nd["y"]), "MeOH O lone pair must sit above O, not collide with H")

        m_binap = Mol.stamp("c1ccc(P(c2ccccc2)c2ccc3ccccc3c2-c2c(P(c3ccccc3)c3ccccc3)ccc3ccccc23)cc1", style_pack="acs1996")
        binap_lbls = [
            "".join(sp.text for sp in (nd.get("label_spans") or ()))
            for nd in m_binap._nodes.values()
        ]
        self.assertTrue(any("PPh2" in s or "Ph2P" in s for s in binap_lbls), f"BINAP should fold PPh2: {binap_lbls}")

        m_pph3 = Mol.stamp("c1ccc(P(c2ccccc2)c2ccccc2)cc1", style_pack="acs1996")
        self.assertEqual(len(m_pph3._nodes), 19, "Standalone PPh3 must remain unfolded (19 heavy atoms)")

        doc = self.tmp / "v092_sphere_fc.csmith.json"
        r_sp = dispatch_core_gesture(
            {
                "doc": str(doc),
                "ops": [
                    {"op": "place_named", "name": "ferrocene", "mol_name": "fc", "at_bl": [0, 0]},
                    {"op": "add_text", "target": "fc", "content": "Ferrocene", "side": "bottom"},
                ],
            },
            home=self.home,
        )
        self.assertTrue(r_sp["ok"])
        wb_sp = Canvas.load_doc(doc, use_local_prefs=False)
        wb_sp.place(Mol.stamp("alpha-D-Glcp", protect="Bn", subs={"C1": "STol"}, style_pack="acs1996"), at=(180, 0), name="donor")
        from chemsmith.top_journal_primitives import attach_sphere_cap

        attach_sphere_cap(wb_sp, "donor", "STol", label="STol", color="#2563EB")
        donor_m = wb_sp.get("donor").mol
        stol_text_nodes = [
            nd for nd in donor_m._nodes.values()
            if "".join(sp.text for sp in (nd.get("label_spans") or ())).strip().lower() == "stol"
        ]
        self.assertEqual(len(stol_text_nodes), 0, "sphere_cap should replace old STol text node cleanly without double label")

    def test_v092_top_journal_toc_complex_3d_selectfluor_and_legacy_dsh_takeover(self) -> None:
        """Verify 3D Selectfluor, screw_bulb, cycle_badge, block_arrow, coord_complex (rotated ligand + corner charge),
        blank sphere_cap + flip_h sync, abbreviated CF3 bold styling, and legacy DSH ~/.dsh/chemsmith takeover."""
        from chemsmith.core_dispatch import dispatch_core_gesture
        from chemsmith.host_integrate import (
            cleanup_legacy_dsh_chemsmith,
            inspect_host_integrations,
            register_dsh_patch_file,
            unregister_dsh_patch_file,
        )

        # 1. Legacy unmarked DSH cordis.patch.yml entry & ~/.dsh/chemsmith venv must be cleanly replaced & cleaned
        fake_user = self.tmp / "legacy_dsh_user"
        dsh_dir = fake_user / ".dsh"
        prof_dir = dsh_dir / "profiles" / "desktop"
        prof_dir.mkdir(parents=True)
        (dsh_dir / "chemsmith" / "venv" / "Scripts").mkdir(parents=True)
        (dsh_dir / "chemsmith" / "venv" / "Scripts" / "python.exe").write_text("legacy", encoding="utf-8")
        (dsh_dir / "rules").mkdir(parents=True)
        (dsh_dir / "rules" / "chemsmith-anti-bypass.md").write_text("old rule", encoding="utf-8")
        pf = prof_dir / "cordis.patch.yml"
        pf.write_text(
            "- insert:\n    - id: other-plugin\n      name: '@deepseek-ai/other'\n\n"
            "- insert:\n    - id: chemsmith\n      name: '@deepseek-ai/dsh-mcp-client'\n"
            "      config:\n        serverName: chemsmith\n        command: 'C:/old/.dsh/chemsmith/venv/Scripts/python.exe'\n",
            encoding="utf-8",
        )
        reg_res = register_dsh_patch_file(pf, r"C:\Apps\ChemSmith Pro\cs.exe", ["mcp"])
        self.assertTrue(reg_res.startswith("REPLACED_LEGACY:"), reg_res)
        pf_txt = pf.read_text(encoding="utf-8")
        self.assertIn("other-plugin", pf_txt)
        self.assertIn("cs.exe", pf_txt)
        self.assertNotIn("old/.dsh/chemsmith/venv", pf_txt)
        cleaned = cleanup_legacy_dsh_chemsmith(fake_user)
        self.assertTrue(cleaned)
        self.assertFalse((dsh_dir / "chemsmith").exists())
        self.assertFalse((dsh_dir / "rules" / "chemsmith-anti-bypass.md").exists())
        st_info = inspect_host_integrations(user_home=fake_user)
        self.assertTrue(st_info["hosts"]["dsh"]["mcp_registered"])
        self.assertFalse(st_info["legacy_dsh_venv_present"])
        unreg = unregister_dsh_patch_file(pf)
        self.assertTrue(unreg.startswith("UNREGISTERED:"), unreg)
        self.assertIn("other-plugin", pf.read_text(encoding="utf-8"))
        self.assertNotIn("chemsmith", pf.read_text(encoding="utf-8"))

        # 2. Full TOC native primitives pipeline (zero-Python gesture JSON)
        doc = self.tmp / "toc_native_repro.csmith.json"
        Canvas(preset="thesis_a4").save_doc(doc)
        res = dispatch_core_gesture(
            {
                "doc": str(doc),
                "ops": [
                    {"op": "set_palette", "palette": "navy_plum"},
                    {"op": "add_mol", "smiles": "CC=C", "as": "alk", "flip_v": True, "at_bl": [0, 0], "color": "#000000"},
                    {"op": "sphere_cap", "mol": "alk", "atom": 3, "label": "", "color": "#1EA860", "border_color": "#066635", "radius_bl": 0.50, "stem_length_bl": 0.70},
                    {"op": "transform_item", "target": "alk", "flip_h": True},
                    {"op": "add_mol", "smiles": "FC(F)(F)C(=O)[O-]", "as": "tfa", "right_of": "alk", "align_y": "alk", "color": "#000000"},
                    {"op": "style_substructure", "mol": "tfa", "match": "CF3", "color": "#008080", "bold_label": True, "include_connecting_bond": False},
                    {"op": "add_mol", "smiles": "selectfluor_3d", "as": "sf", "right_of": "tfa", "align_y": "alk", "color": "#000000"},
                    {"op": "style_substructure", "mol": "sf", "match": "F", "color": "#0281FF", "bold_label": True, "include_connecting_bond": False},
                    {"op": "block_arrow", "name": "bar", "length_bl": 1.1, "headless": True, "color": "#8B8B8B", "right_of": "sf", "align_y": "alk"},
                    {"op": "scientific_icon", "name": "bulb", "kind": "screw_bulb", "size_bl": 2.7, "color": "#0281FF", "right_of": "bar", "align_y": "alk"},
                    {"op": "cycle_badge", "name": "cat", "label": "Iron\nCatalysis", "radius_bl": 1.85, "color": "#8080BF", "head_scale": 1.6, "right_of": "bulb", "align_y": "alk"},
                    {
                        "op": "coord_complex",
                        "name": "fe",
                        "center": "Fe(III)",
                        "skeleton_color": "#000000",
                        "center_bold": True,
                        "right_of": "cat",
                        "align_y": "alk",
                        "ligands": [
                            {"id": "l1", "dir": 90, "bond": "single", "spec": "OC(=O)CF3", "atom_colors": {"r": "#008080"}, "bold_atoms": ["r"]},
                            {"id": "l2", "dir": 0, "bond": "dative", "spec": "NCCH3", "keep_label": True, "color": "#700070", "bond_color": "#000000", "bold": True},
                            {"id": "l3", "dir": -90, "bond": "dative", "spec": "CH3CN", "keep_label": True, "rotation": -90, "color": "#700070", "bond_color": "#000000", "bold": True},
                            {"id": "l4", "dir": 145, "bond": "hash", "spec": "OC(=O)CF3", "carbon_angle": 210, "carbonyl_angle": -90, "r_angle": 150},
                            {"id": "l5", "dir": -125, "bond": "dative", "spec": "O=C(CF3)O", "carbon_angle": -150, "r_angle": -90, "hydroxyl_angle": 150},
                        ],
                        "extra_bonds": [{"from": "l4:O_carbonyl", "to": "center", "bond": "dative"}],
                        "bridges": [{"from": "l4:O_carbonyl", "to": "l5:O_hydroxyl", "atom": "H", "color": "#800080", "bold": True, "bond_from": "hash", "bond_to": "single"}],
                        "bracket": {"charge": "", "corner_charge": "+"},
                        "caption": "Photoactive species",
                        "caption_color": "#8080BF",
                    },
                ],
            },
            home=self.home,
        )
        self.assertTrue(res["ok"], res)
        wb = Canvas.load_doc(doc, use_local_prefs=False)
        # Blank sphere_cap must NOT print 'C' and must mirror cleanly under flip_h
        alk_m = wb.get("alk").mol
        caps = [d for d in alk_m._decorations if d.get("kind") == "cap_shape"]
        self.assertEqual(len(caps), 1)
        self.assertEqual(caps[0].get("label", ""), "")
        node_xs = [float(n["x"]) for n in alk_m._nodes.values()]
        self.assertLess(float(caps[0]["x"]), min(node_xs), "Flipped alkene 3D sphere must stay on the left of the vinyl group")
        # Abbreviated CF3 label spans must actually be recolored to teal #008080 and bold
        tfa_m = wb.get("tfa").mol
        cf3_nd = next(
            nd for nd in tfa_m._nodes.values()
            if "".join(sp.text for sp in (nd.get("label_spans") or ())).upper() in ("F3C", "CF3")
        )
        self.assertTrue(all(sp.color.upper() == "#008080" and sp.bold for sp in cf3_nd["label_spans"]))
        # Complex must include rotated CH3CN decoration and inner corner charge
        fe_m = wb.get("fe").mol
        rot_decs = [d for d in fe_m._decorations if d.get("subtype") == "rotated_ligand"]
        self.assertEqual(len(rot_decs), 1)
        self.assertEqual(rot_decs[0]["text"], "CH3CN")
        self.assertTrue(any(it.name == "fe_corner_charge" for it in wb._items))
        out_cdxml = self.tmp / "toc_native_repro.cdxml"
        sv = wb.save(out_cdxml, emit_cdx=True, emit_png=True)
        self.assertTrue(sv["ok"])
        self.assertTrue(Path(sv["png"]).is_file())
        self.assertTrue(Path(sv["cdx"]).is_file())

    def test_v092_five_engine_foundations_3d_projection_probes_and_primitives(self):
        """End-to-end verification of all 5 engine-level capabilities:
        (1) flush terminal double bond + full-width U+2212 ionic minus + stacked sub/super + crisp short hashed wedges + half-colored bond;
        (2) unified `acs_toc` stylesheet proportional rescaling across mol decorations & vector drawings;
        (3) universal SMILES-to-3D cage projection (`view_3d=True`) with automatic CrossingBonds;
        (4) parametric `wave_bundle`, multi-segment `cycle_badge`, and flat-shoulder `block_arrow`;
        (5) built-in `probe_canvas_quality` passing with zero issues.
        """
        from chemsmith.core_dispatch import dispatch_core_gesture
        from chemsmith.quality_probe import probe_canvas_quality
        from chemsmith.workbench.canvas import Canvas

        doc = self.tmp / "five_foundations.csmith.json"
        res = dispatch_core_gesture(
            {
                "op": "batch",
                "doc": str(doc),
                "ops": [
                    {"op": "apply_stylesheet", "style": "acs_toc"},
                    # Terminal alkene (degree-1 flush double bond) + anion (U+2212 full-width minus)
                    {"op": "add_mol", "smiles": "CC=C", "as": "alk", "flip_v": True, "at_bl": [0, 0]},
                    {"op": "sphere_cap", "mol": "alk", "atom_ref": 3, "label": "", "color": "#1EA860", "radius_bl": 0.44},
                    {"op": "flip_h", "target": "alk"},
                    {"op": "flip_v", "target": "alk"},
                    {"op": "add_mol", "smiles": "FC(F)(F)C(=O)[O-]", "as": "tfa", "right_of": "alk", "gap_bl": 1.2},
                    # Universal 3D projection for arbitrary SMILES (adamantane + cubane + Selectfluor)
                    {"op": "add_mol", "smiles": "C12CC3CC(C1)CC(C2)C3", "as": "adam", "view_3d": True, "right_of": "tfa", "gap_bl": 1.2},
                    {"op": "add_mol", "smiles": "C12C3C4C1C5C2C3C45", "as": "cub", "view_3d": True, "right_of": "adam", "gap_bl": 1.2},
                    {"op": "add_mol", "smiles": "F[N+]12CC[N+](CCl)(CC1)CC2", "as": "sf3d", "view_3d": True, "counterion": "2BF4-", "right_of": "cub", "gap_bl": 1.2},
                    # Parametric vector primitives
                    {"op": "wave_bundle", "name": "wb1", "count": 4, "width_bl": 1.4, "height_bl": 1.5, "cycles": 4.5, "color": "#7C3AED", "arrow_head": True, "right_of": "sf3d", "gap_bl": 0.8},
                    {"op": "cycle_badge", "name": "cb2", "label": "Dual\nCat.", "segments": 2, "gap_deg": 24.0, "right_of": "wb1", "gap_bl": 0.6},
                    {"op": "block_arrow", "name": "ba1", "rounded_tail": False, "chevron_notch": 0.0, "right_of": "cb2", "gap_bl": 0.5},
                    # Half-colored bond (ChemDraw atom-color inheritance)
                    {"op": "add_mol", "smiles": "c1ccc(F)cc1", "as": "arf", "right_of": "ba1", "gap_bl": 0.8},
                    {"op": "style_substructure", "mol": "arf", "match": "F", "color": "#DC2626", "bold_label": True, "bond_color_mode": "half"},
                    # Coordination complex with short hashed wedge & stacked SO4^2- caption
                    {
                        "op": "coord_complex",
                        "name": "pd",
                        "center": "Pd^II",
                        "center_bold": True,
                        "geometry": "square_planar",
                        "right_of": "arf",
                        "gap_bl": 1.2,
                        "bracket": {"style": "square", "charge": "2+", "corner_charge": True},
                        "caption": "Pd(II) · SO4^2-",
                        "ligands": [
                            {"id": "l1", "spec": "OAc", "bond": "hash", "length_bl": 1.25},
                            {"id": "l2", "spec": "NCCH3", "keep_label": True, "bond": "dative", "length_bl": 1.25},
                        ],
                    },
                ],
            },
            home=self.home,
        )
        self.assertTrue(res["ok"], res)
        wb = Canvas.load_doc(doc, use_local_prefs=False)
        # Verify universal 3D CrossingBonds were auto-injected
        self.assertGreater(sum(1 for b in wb.get("adam").mol._bonds if b.get("crossing_bonds")), 0)
        self.assertGreater(sum(1 for b in wb.get("cub").mol._bonds if b.get("crossing_bonds")), 0)
        # Verify half-colored bond stored `end_color`
        self.assertTrue(any(b.get("end_color") for b in wb.get("arf").mol._bonds))
        # Verify built-in geometric quality probe passes 100%
        qrep = probe_canvas_quality(wb)
        self.assertTrue(qrep["ok"], qrep)
        self.assertGreaterEqual(qrep["stats"]["terminal_double_bonds_checked"], 1)
        self.assertGreaterEqual(qrep["stats"]["ionic_charges_checked"], 2)
        self.assertGreaterEqual(qrep["stats"]["stacked_sub_super_checked"], 2)
        self.assertGreaterEqual(qrep["stats"]["hashed_wedges_checked"], 1)
        # Verify unified stylesheet rescaling scales decorations & vectors without crashing
        from chemsmith.stylesheets import apply_stylesheet

        r_sc = apply_stylesheet(wb, "acs_1996", rescale_geometry=True)
        self.assertTrue(r_sc["ok"])
        self.assertAlmostEqual(wb.bond_length, 14.4, places=2)
        self.assertAlmostEqual(wb.metrics.bond_length, 14.4, places=2)
        sv = wb.save(self.tmp / "five_foundations_out", emit_cdx=True, emit_png=True)
        self.assertTrue(sv["ok"] and Path(sv["png"]).is_file())


if __name__ == "__main__":
    unittest.main()
