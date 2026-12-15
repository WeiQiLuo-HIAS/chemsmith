"""Tests for ChemSmith v0.5.1 Human-in-the-Loop Reversible Docs, Semantic Diff, Rationale Corpus & Local Prefs."""

from __future__ import annotations

import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from chemsmith import (
    Canvas,
    Mol,
    __version__,
    diff_docs,
    format_preference_brief,
    load_preferences,
    promote_preferences_from_journal,
    record_edit_feedback,
    run_workbench_ops,
)
from chemsmith.cli import main as cli_main
from chemsmith.mcp_server import dispatch_tool
from chemsmith.workbench.journal import (
    FEEDBACK_SCOPES,
    RATIONALE_CATEGORIES,
    export_anonymized_corpus,
    load_journal,
)
from chemsmith.workbench.prefs import pin_preference_rule


_DIACETONIDE_EXOGLYCAL_SMI = "C=C1O[C@H]([C@@H]2COC(C)(C)O2)[C@@H]2OC(C)(C)O[C@H]12"


class TestV051HumanInTheLoop(unittest.TestCase):
    def test_01_version_strictly_0_5_x(self) -> None:
        self.assertGreaterEqual(tuple(int(x) for x in __version__.split(".")[:2]), (0, 5))

    def test_02_lossless_bit_for_bit_csmith_doc_roundtrip(self) -> None:
        """Canvas.to_doc() -> Canvas.from_doc() must produce byte-for-byte identical CDXML across all item types."""
        with tempfile.TemporaryDirectory(prefix="cs_v051_rt_") as td:
            home = Path(td) / "home"
            with mock.patch.dict(os.environ, {"CHEMSMITH_HOME": str(home)}):
                cv = Canvas.for_slide(
                    "Screening Summary",
                    title="Radical Perfluoroalkylation Screening",
                    subtitle="16:9 slide reference test",
                    doc_id="rt_slide_01",
                )

                m_sm = Mol.stamp(_DIACETONIDE_EXOGLYCAL_SMI)
                m_sm.show_terminal_me(include_alkene_ch2=True)
                m_int = Mol.stamp("oxo_4h3", protect="(OBn)_3", keep=("C1",))
                m_int.decorate("O5", "circled_plus")
                m_prod = Mol.stamp("pyranose_4c1", protect="(OBn)_3", keep=("C1",))
                m_prod.attach("C1", "-CH2-CF3", dir="down")
                m_prod.dim("#808080")

                h_sm = cv.place(m_sm, x=48.0, y=240.0, name="h_sm", semantic_role="reactant", tags=["exo_glycal"])
                h_int = cv.step(
                    h_sm,
                    m_int,
                    name="h_int",
                    above="CF_3SO_2Na (4.0 equiv)\nCuI (20 mol%)",
                    below="TBHP, MeCN/H_2O, rt",
                    bracket=True,
                    bracket_charge="+",
                    semantic_role="intermediate",
                    arrow_name="arr_1",
                )
                h_prod = cv.step(
                    h_int,
                    m_prod,
                    name="h_prod",
                    above="H_2O quench",
                    below="N.D.",
                    style="no_go",
                    semantic_role="failed_product",
                    arrow_name="arr_2",
                )
                cv.curved_arrow(
                    (h_sm.right - 8.0, h_sm.top + 8.0),
                    (h_int.left + 8.0, h_int.top + 8.0),
                    style="fishhook",
                    bend=22.0,
                    name="ca_1",
                )
                cv.divider(y=420.0, span="canvas", dashed=True, name="div_1")
                cv.text(
                    "Footnote: ^{19}F-NMR showed no reasonable target signal.",
                    at=(48.0, 480.0),
                    size=14.0,
                    just="Left",
                    name="fn_1",
                    semantic_role="footnote",
                )
                cv.group([h_sm, h_int, h_prod], name="main_row")

                xml_before, pw_before, ph_before = cv.to_cdxml_text()
                doc = cv.to_doc()
                self.assertEqual(doc["schema_version"], "0.5.1")
                self.assertEqual(doc["preset"], "slide_16_9")
                self.assertEqual(doc["doc_id"], "rt_slide_01")
                self.assertIn("groups", doc)
                self.assertEqual(len(doc["groups"]), 1)

                # In-memory round-trip
                cv2 = Canvas.from_doc(doc)
                xml_after, pw_after, ph_after = cv2.to_cdxml_text()
                self.assertEqual(xml_after, xml_before)
                self.assertAlmostEqual(pw_after, pw_before, places=4)
                self.assertAlmostEqual(ph_after, ph_before, places=4)
                self.assertEqual(cv2.get("h_prod").semantic_role, "failed_product")
                self.assertEqual(cv2.get("main_row").name, "main_row")

                # Disk sidecar save(emit_doc=True) -> load_doc() round-trip
                out_cdxml = Path(td) / "slide.cdxml"
                res = cv.save(out_cdxml, emit_cdx=True, emit_png=False, emit_doc=True)
                self.assertTrue(res["ok"])
                self.assertTrue(res["doc"] and Path(res["doc"]).is_file())
                cv3 = Canvas.load_doc(res["doc"])
                xml_disk, _, _ = cv3.to_cdxml_text()
                self.assertEqual(xml_disk, xml_before)

    def test_03_live_edits_and_semantic_diff_with_motifs_and_nearby_labels(self) -> None:
        """Loading a draft .csmith.json, making human tweaks, and diffing produces crisp semantic deltas."""
        with tempfile.TemporaryDirectory(prefix="cs_v051_diff_") as td:
            home = Path(td) / "home"
            with mock.patch.dict(os.environ, {"CHEMSMITH_HOME": str(home)}):
                cv = Canvas(preset="slide_16_9", doc_id="slide_radicals", use_local_prefs=False)
                m_sm = Mol.stamp(_DIACETONIDE_EXOGLYCAL_SMI)
                m_prod = Mol.stamp("pyranose_4c1", protect="(OBn)_3", keep=("C1",))
                m_prod.attach("C1", "-CF3", dir="down")

                h_sm = cv.place(m_sm, x=50.0, y=240.0, name="h_sm", semantic_role="reactant")
                h_prod = cv.place(m_prod, right_of=h_sm, gap=190.0, name="h_prod", semantic_role="failed_product")
                cv.arrow(h_sm, h_prod, above="CF_3SO_2Na, TBHP", below="MeCN/H_2O", label_size=12.0, name="arr_1")
                cv.text("N.D. (no 19F-NMR signal)", below=h_prod, gap=12.0, size=17.0, name="lbl_nd", semantic_role="footnote")
                before_doc = cv.to_doc()

                # Simulate human chemist tweaking loaded draft
                edited = Canvas.from_doc(before_doc)
                edited.get("h_sm").mol.show_terminal_me(include_alkene_ch2=True)
                edited.dim("h_prod", "#808080")
                edited.set_style("arr_1", label_size=17.0)
                edited.set_style("lbl_nd", size=14.0)
                edited.move("lbl_nd", dx=0.0, dy=6.0)
                after_doc = edited.to_doc()

                diffs = diff_docs(before_doc, after_doc)
                ops_by_target = {(d["context"]["target_id"], d["delta"]["op"], d["delta"]["field"]): d for d in diffs}

                self.assertIn(("h_sm", "show_terminal_me", "explicit_terminal_me"), ops_by_target)
                sm_ev = ops_by_target[("h_sm", "show_terminal_me", "explicit_terminal_me")]
                self.assertIn("diacetonide_furanose", sm_ev["context"]["motifs"])
                self.assertTrue(sm_ev["delta"]["after"]["include_alkene_ch2"])

                self.assertIn(("h_prod", "dim", "color"), ops_by_target)
                dim_ev = ops_by_target[("h_prod", "dim", "color")]
                self.assertEqual(dim_ev["context"]["semantic_role"], "failed_product")
                self.assertEqual(dim_ev["delta"]["before"], "#000000")
                self.assertEqual(dim_ev["delta"]["after"], "#808080")
                self.assertTrue(any("N.D." in lb for lb in dim_ev["context"]["nearby_labels"]))

                self.assertIn(("arr_1", "set_style", "label_size"), ops_by_target)
                self.assertEqual(ops_by_target[("arr_1", "set_style", "label_size")]["delta"]["before"], 12.0)
                self.assertEqual(ops_by_target[("arr_1", "set_style", "label_size")]["delta"]["after"], 17.0)

                self.assertIn(("lbl_nd", "set_style", "size"), ops_by_target)
                self.assertEqual(ops_by_target[("lbl_nd", "set_style", "size")]["delta"]["after"], 14.0)

                self.assertIn(("lbl_nd", "move", "pos"), ops_by_target)

    def test_04_feedback_journal_scope_filtering_and_cold_start_learning_loop(self) -> None:
        """End-to-end learning loop: record rationale feedback -> promote -> cold-start Canvas auto-applies rules."""
        with tempfile.TemporaryDirectory(prefix="cs_v051_loop_") as td:
            home = Path(td) / "home"
            with mock.patch.dict(os.environ, {"CHEMSMITH_HOME": str(home)}):
                # Build draft with default wrong styles
                cv = Canvas(preset="slide_16_9", doc_id="draft_slide", use_local_prefs=False)
                m_sm = Mol.stamp(_DIACETONIDE_EXOGLYCAL_SMI)
                m_prod = Mol.stamp("pyranose_4c1", protect="(OBn)_3", keep=("C1",))
                h_sm = cv.place(m_sm, x=50.0, y=240.0, name="h_sm", semantic_role="reactant")
                h_prod = cv.place(m_prod, right_of=h_sm, gap=190.0, name="h_prod", semantic_role="failed_product")
                cv.arrow(h_sm, h_prod, above="CuI, TBHP", label_size=12.0, name="arr_1")
                cv.text(
                    "Note: reaction showed no target signal by 19F-NMR.",
                    at=(50.0, 440.0),
                    size=17.0,
                    just="Left",
                    name="fn_1",
                    semantic_role="footnote",
                )
                before_doc = cv.to_doc()

                # Human tweaks
                ed = Canvas.from_doc(before_doc)
                ed.get("h_sm").mol.show_terminal_me(include_alkene_ch2=True)
                ed.dim("h_prod", "#808080")
                ed.set_style("arr_1", label_size=17.0)
                ed.set_style("fn_1", size=14.0)
                ed.move("fn_1", dx=12.0, dy=0.0)
                after_doc = ed.to_doc()

                rec = record_edit_feedback(
                    before_doc=before_doc,
                    after_doc=after_doc,
                    rationale={"categories": ["group_house_style"], "note": "Group slide convention"},
                    scope="local_lab_preference",
                    intent="Draft 16:9 group meeting radical screening slide",
                    per_event_overrides={
                        "h_prod:dim": {
                            "rationale": {
                                "categories": ["visual_hierarchy", "group_house_style"],
                                "note": "Always dim failed (N.D.) target structures in #808080.",
                            },
                            "scope": "local_lab_preference",
                        },
                        "h_sm:show_terminal_me": {
                            "rationale": {
                                "categories": ["chemical_convention", "group_house_style"],
                                "note": "Show explicit Me and =CH2 on diacetonide furanose exo-glycals.",
                            },
                            "scope": "universal_chemistry_rule",
                        },
                        "fn_1:set_style:size": {
                            "rationale": {
                                "categories": ["legibility", "group_house_style"],
                                "note": "Use 14 pt for slide footnotes and long notes.",
                            },
                            "scope": "local_lab_preference",
                        },
                        "fn_1:move": {
                            "rationale": {"categories": ["layout_balance"], "note": "One-off nudge"},
                            "scope": "this_figure_only",
                        },
                    },
                    save_trajectory=True,
                    auto_promote=True,
                    promote_min_count=1,
                    pin_promoted=True,
                )
                self.assertTrue(rec["ok"])
                self.assertGreaterEqual(rec["recorded_count"], 5)
                self.assertTrue(rec["trajectory_path"] and Path(rec["trajectory_path"]).is_file())

                # Verify this_figure_only note was NOT promoted into preferences.json
                prefs = load_preferences()
                all_notes = " ".join(g.get("note", "") for g in prefs["guidance"])
                self.assertNotIn("One-off nudge", all_notes)
                self.assertIn("#808080", all_notes)

                # Verify anonymized export only exports universal_chemistry_rule
                anon_p = Path(td) / "anon.jsonl"
                exp = export_anonymized_corpus(anon_p, scopes=("universal_chemistry_rule",))
                self.assertEqual(exp["exported_count"], 1)
                anon_lines = [json.loads(ln) for ln in anon_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
                self.assertEqual(anon_lines[0]["delta"]["op"], "show_terminal_me")
                self.assertNotIn("doc_id", anon_lines[0])

                # Cold-start new Canvas with use_local_prefs=True!
                cold = Canvas(preset="slide_16_9", doc_id="brand_new_slide")
                m_new_sm = Mol.stamp(_DIACETONIDE_EXOGLYCAL_SMI)
                m_new_fail = Mol.stamp("pyranose_4c1", protect="(OBn)_3", keep=("C1",))
                h1 = cold.place(m_new_sm, x=50.0, y=240.0, name="new_sm", semantic_role="reactant")
                h2 = cold.place(m_new_fail, right_of=h1, gap=190.0, name="new_fail", semantic_role="failed_product")
                cold.arrow(h1, h2, above="Reagent A", name="new_arr")
                cold.text("Footnote: screening detail.", at=(50.0, 440.0), just="Left", name="new_fn", semantic_role="footnote")
                cold.to_cdxml_text()

                self.assertTrue(cold.get("new_sm").mol.has_explicit_terminal_me())
                self.assertEqual(cold.get("new_fail").mol.dominant_color(), "#808080")
                self.assertEqual(cold.get("new_fn")._item.size, 14.0)
                self.assertGreaterEqual(len(cold.applied_preferences), 3)

                # Opt-out use_local_prefs=False must NOT mutate anything
                opt_out = Canvas(preset="slide_16_9", use_local_prefs=False)
                m_raw_fail = Mol.stamp("pyranose_4c1", protect="(OBn)_3", keep=("C1",))
                opt_out.place(m_raw_fail, x=50.0, y=240.0, name="raw_fail", semantic_role="failed_product")
                opt_out.to_cdxml_text()
                self.assertEqual(opt_out.get("raw_fail").mol.dominant_color(), "#000000")

                # Preference brief must contain human rationales
                brief = format_preference_brief(preset="slide_16_9")
                self.assertIn("#808080", brief)
                self.assertIn("14 pt", brief)

    def test_05_ops_load_doc_cli_and_mcp_feedback_hooks(self) -> None:
        """Verify run_workbench_ops load_doc/emit_doc, CLI feedback/prefs, and MCP hooks (7 tools intact)."""
        with tempfile.TemporaryDirectory(prefix="cs_v051_cli_") as td:
            tdp = Path(td)
            home = tdp / "home"
            with mock.patch.dict(os.environ, {"CHEMSMITH_HOME": str(home)}):
                draft_cdxml = tdp / "draft.cdxml"
                res1 = run_workbench_ops(
                    {
                        "preset": "slide_16_9",
                        "ops": [
                            {"op": "stamp", "as": "m1", "smiles": "c1ccccc1"},
                            {"op": "place", "mol": "m1", "as": "h1", "x": 60, "y": 240, "semantic_role": "failed_product"},
                            {"op": "text", "as": "t1", "content": "N.D.", "below": "h1", "size": 17.0, "semantic_role": "footnote"},
                        ],
                    },
                    out_cdxml=draft_cdxml,
                    emit_cdx=False,
                    emit_png=False,
                    emit_doc=True,
                )
                self.assertTrue(res1["ok"])
                draft_doc = Path(res1["doc"])
                self.assertTrue(draft_doc.is_file())

                # Reload draft via run_workbench_ops(load_doc=...) and edit in place
                final_cdxml = tdp / "final.cdxml"
                res2 = run_workbench_ops(
                    {
                        "ops": [
                            {"op": "dim", "target": "h1", "color": "#808080"},
                            {"op": "set_style", "target": "t1", "size": 14.0},
                        ]
                    },
                    out_cdxml=final_cdxml,
                    load_doc=draft_doc,
                    emit_cdx=False,
                    emit_png=False,
                    emit_doc=True,
                )
                self.assertTrue(res2["ok"])
                final_doc = Path(res2["doc"])
                self.assertTrue(final_doc.is_file())

                # CLI feedback + promote
                rc_fb = cli_main(
                    [
                        "feedback",
                        "--before",
                        str(draft_doc),
                        "--after",
                        str(final_doc),
                        "--category",
                        "visual_hierarchy",
                        "--note",
                        "Dim failed molecules and use 14 pt footnotes on slides.",
                        "--scope",
                        "local_lab_preference",
                        "--pin",
                        "--home",
                        str(home),
                    ]
                )
                self.assertEqual(rc_fb, 0)

                rc_pr = cli_main(["prefs", "brief", "--preset", "slide_16_9", "--home", str(home), "--json"])
                self.assertEqual(rc_pr, 0)
                self.assertGreaterEqual(len(load_journal(home=home)), 2)

                # MCP draw_workbench feedback diff & chem_catalog preferences
                mcp_diff = dispatch_tool(
                    "draw_workbench",
                    {"feedback": {"action": "diff", "before_doc": str(draft_doc), "after_doc": str(final_doc)}},
                )
                self.assertTrue(mcp_diff["ok"])
                self.assertEqual(mcp_diff["diff_count"], 2)

                mcp_prefs = dispatch_tool("chem_catalog", {"section": "preferences"})
                self.assertTrue(mcp_prefs["ok"])
                self.assertGreaterEqual(len(mcp_prefs["preferences"]["rules"]), 2)
                self.assertIn("14 pt", mcp_prefs["brief"])

                # Validate pin_preference_rule helper & enum constants
                pin_res = pin_preference_rule(
                    {"preset": "paper", "target_type": "text", "semantic_role": "citation"},
                    {"op": "set_style", "size": 10.0},
                    rationale={"categories": ["legibility"], "note": "Keep paper citations compact at 10 pt."},
                    home=home,
                )
                self.assertTrue(pin_res["ok"])
                self.assertIn("visual_hierarchy", RATIONALE_CATEGORIES)
                self.assertIn("universal_chemistry_rule", FEEDBACK_SCOPES)

    def test_06_vertical_arrow_side_labels_and_footnote_left_align(self) -> None:
        """Vertical arrows offset labels beside the shaft and at-placed footnotes default to Left alignment."""
        cv = Canvas(preset="slide_16_9", use_local_prefs=False)
        m1 = Mol.stamp("c1ccccc1")
        m2 = Mol.stamp("Cc1ccccc1")
        h1 = cv.place(m1, x=120.0, y=160.0, name="top_mol")
        h2 = cv.place(m2, below=h1, gap=120.0, align_cx=h1, name="bot_mol")
        arr = cv.arrow(h1, h2, above="MeI, AlCl_3", below="85%", name="v_arr")

        # Vertical arrow labels must sit cleanly beside shaft_x (not colliding on top of shaft_x)
        shaft_x = 0.5 * (arr._item.shafts[0]["tail"][0] + arr._item.shafts[0]["head"][0])
        self.assertEqual(len(arr._item.labels), 2)
        right_lbl, left_lbl = arr._item.labels[0], arr._item.labels[1]
        self.assertEqual(right_lbl.just, "Left")
        self.assertGreater(right_lbl.x, shaft_x + 8.0)
        self.assertEqual(left_lbl.just, "Right")
        self.assertLess(left_lbl.x, shaft_x - 8.0)

        # Footnote placed via at=(x, y) without explicit just defaults to Left so long notes never push min_x < 0
        fn = cv.text(
            "Long footnote explaining workup and literature citation details across the slide.",
            at=(48.0, 520.0),
            size=14.0,
            semantic_role="footnote",
            name="long_fn",
        )
        self.assertEqual(fn._item.just, "Left")
        self.assertGreaterEqual(fn.left, 47.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
