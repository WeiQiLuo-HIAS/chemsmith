"""Comprehensive tests for v0.7.0 deterministic kernel, minimal orthogonal live surface, and `cs` CLI."""

from __future__ import annotations

import io
import inspect
import json
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from contextlib import redirect_stdout
from pathlib import Path

from chemsmith.cli import main as cli_main
from chemsmith.io.normalizer import cdx_bytes_to_cdxml_text
from chemsmith.live import (
    HELP_TOPICS,
    Canvas,
    Mol,
    get_catalog,
    get_guide_text,
    get_help_topic,
    run_action_script,
)
from chemsmith.workbench.kernel import (
    MetricContext,
    SemanticZStack,
    catmull_rom_to_cdx_triplets,
)


def _run_cli(argv: list[str]) -> tuple[int, str]:
    buf = io.StringIO()
    with redirect_stdout(buf):
        rc = cli_main(argv)
    return rc, buf.getvalue()


class TestV070LiveSurfaceAndKernel(unittest.TestCase):
    def test_surface_orthogonality_budget(self) -> None:
        """Guard against API surface bloat: keep Mol <= 10 and Canvas <= 14 public methods."""
        mol_pub = [
            name
            for name, fn in inspect.getmembers(Mol)
            if not name.startswith("_") and (inspect.isfunction(fn) or inspect.ismethod(fn))
        ]
        cv_pub = [
            name
            for name, fn in inspect.getmembers(Canvas)
            if not name.startswith("_") and (inspect.isfunction(fn) or inspect.ismethod(fn))
        ]
        self.assertLessEqual(len(mol_pub), 10, f"Mol public API grew too large: {mol_pub}")
        self.assertLessEqual(len(cv_pub), 14, f"Canvas public API grew too large: {cv_pub}")
        guide_lines = get_guide_text().splitlines()
        self.assertLessEqual(len(guide_lines), 40, f"Guide exceeded compact line budget: {len(guide_lines)}")
        cat = get_catalog()
        self.assertIn("presets", cat)
        self.assertIn("widgets", cat)
        self.assertIn("rigid_3d_templates", cat)

    def test_kernel_zstack_metrics_and_spline(self) -> None:
        """Verify 6-tier SemanticZStack ordering, MetricContext BL<->pt scaling, and 3*N spline."""
        tiers = [
            SemanticZStack.CANVAS_BG,
            SemanticZStack.CARD_FILL,
            SemanticZStack.HIGHLIGHT_HALO,
            SemanticZStack.STRUCTURE_AND_DIAGRAM,
            SemanticZStack.ARROWS_AND_CURVES,
            SemanticZStack.LABELS_AND_BADGES,
        ]
        self.assertEqual(tiers, sorted(tiers))
        self.assertEqual(SemanticZStack.resolve("card"), SemanticZStack.CARD_FILL)
        self.assertEqual(SemanticZStack.resolve("halo"), SemanticZStack.HIGHLIGHT_HALO)
        self.assertGreaterEqual(SemanticZStack.resolve("badge"), SemanticZStack.LABELS_AND_BADGES)

        mc = MetricContext(bond_length=14.4, label_size=10.0)
        self.assertAlmostEqual(mc.pt(1.5), 21.6, places=4)
        self.assertAlmostEqual(mc.bl(21.6), 1.5, places=4)
        head_len, half_w, notch_frac = mc.arrowhead_metrics()
        self.assertGreater(head_len, 0.0)
        self.assertAlmostEqual(half_w / head_len, 0.42, places=2)
        self.assertAlmostEqual(notch_frac, 0.78, places=2)

        pts = [(0.0, 0.0), (20.0, -12.0), (45.0, 4.0)]
        triplets = catmull_rom_to_cdx_triplets(pts)
        self.assertEqual(len(triplets), 3 * len(pts))
        self.assertAlmostEqual(triplets[1][0], 0.0, places=4)
        self.assertAlmostEqual(triplets[-2][0], 45.0, places=4)

    def test_mol_live_verbs_and_in_truth_escape_hatches(self) -> None:
        """Exercise Mol's orthogonal verbs: build, atom, bond, attach, replace, pose, adjust, mark."""
        m = Mol("a-D-Glcp")
        m.replace("OH", "OBn")
        m.atom("C1", color="accent")
        m.attach("C1", "OMe", style="hash")
        m.mark(kind="halo", sites=["C1"], color="accent")
        m.pose(rotate=5.0)

        before_c3 = m._wb.site("C3")
        before_c1 = m._wb.site("C1")
        m.adjust(["C2", "C3", "C4"], move=(0.0, 0.2))
        after_c3 = m._wb.site("C3")
        after_c1 = m._wb.site("C1")
        self.assertAlmostEqual(after_c3[1] - before_c3[1], 0.2 * m._wb.bond_length, places=1)
        self.assertAlmostEqual(after_c1[1], before_c1[1], places=2)

        # Ink bbox & clearance anchor sit strictly outside atom label ink
        bb = m._wb.atom_ink_bbox("C1")
        self.assertLess(bb[0], bb[2])
        self.assertLess(bb[1], bb[3])
        cp = m._wb.clearance_point("C1", (after_c1[0] + 60.0, after_c1[1]))
        self.assertGreater(cp[0], after_c1[0])

        # Rigid core subtree swing
        m2 = Mol("a-D-Glcp")
        m2.adjust("C6", swing=30.0)
        info = m2.inspect()
        self.assertIn("bbox_bl", info)
        self.assertEqual(len(info["bbox_bl"]), 4)

    def test_condition_width_auto_spacing_prevents_clashes(self) -> None:
        """Indigo/Ketcher invariant: long arrow conditions auto-expand reaction pair spacing to 0 conflicts."""
        cv = Canvas("slide")
        a = cv.add("c1ccccc1O", "phenol")
        b = cv.add("COc1ccccc1", "anisole", right_of=a, gap=1.2)
        cv.arrow(
            a,
            b,
            above="Ph3PAuNTf2 (5 mol%), 5 Å MS, MeI (2.0 equiv)",
            below="toluene / DCM (1:1), 0 °C to r.t., 12 h",
            name="rxn1",
        )
        cv.box([a, b, "rxn1"], "card1", title="Auto-Spaced Reaction")
        info = cv.inspect()
        self.assertEqual(info["conflict_count"], 0, f"Expected 0 conflicts, got: {info['conflicts']}")

    def test_obstacle_router_and_freehand_curve_cdx_roundtrip(self) -> None:
        """Verify ObstacleRouter bends away from blockers and freehand BL curve survives CDX binary round-trip."""
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            cv = Canvas("paper")
            # Two horizontal anchor points with a blocker directly above the midpoint -> route downward
            cv.add("c1ccccc1", "blocker_top", at=(1.5, -0.6))
            arc = cv.link((0.0, 0.0), (3.0, 0.0), kind="noe", label="NOESY", name="noe1")
            meta_top = dict(cv._wb.resolve(arc)._item.meta.get("noncovalent") or {})
            bend_with_top_blocker = float(meta_top.get("bend", 0.0))

            # Freehand in-truth curve escape hatch
            cv.link(
                waypoints=[(0.0, 3.2), (1.4, 2.5), (2.8, 3.4)],
                kind="curve",
                color="warn",
                dashed=True,
                name="free_curve",
            )
            res = cv.export(td_p / "kernel_check", formats=("json", "cdx", "cdxml", "png", "sight"))
            self.assertTrue(res["ok"])
            self.assertTrue(Path(res["cdx"]).is_file())
            self.assertTrue(Path(res["sight_png"]).is_file())

            # Verify binary CDX -> CDXML round-trip preserves 3*N curve triplets
            rt_xml = cdx_bytes_to_cdxml_text(Path(res["cdx"]).read_bytes())
            root = ET.fromstring(rt_xml)
            curves = list(root.iter("curve"))
            self.assertGreaterEqual(len(curves), 2)
            for c_el in curves:
                pts_toks = (c_el.get("CurvePoints") or "").split()
                self.assertEqual(len(pts_toks) % 6, 0, f"CurvePoints must be 3*N (6*N floats): {len(pts_toks)}")

            # Separate canvas with blocker directly below midpoint -> opposite bend sign (route upward)
            cv2 = Canvas("paper")
            cv2.add("c1ccccc1", "blocker_bot", at=(1.5, 0.6))
            arc2 = cv2.link((0.0, 0.0), (3.0, 0.0), kind="noe", name="noe2")
            bend_with_bot_blocker = float((cv2._wb.resolve(arc2)._item.meta.get("noncovalent") or {}).get("bend", 0.0))
            self.assertNotEqual(
                bend_with_top_blocker > 0,
                bend_with_bot_blocker > 0,
                f"Expected opposite routing sides: top_blocker={bend_with_top_blocker}, bot_blocker={bend_with_bot_blocker}",
            )

    def test_cross_session_import_and_conflict_zeroing_loop(self) -> None:
        """Reproduce paper->slide live reuse with BL scaling, detect overflow, and clear conflicts via live verbs."""
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            # 1. Source paper figure (BL=25.2)
            paper = Canvas("paper")
            donor = paper.add(Mol("a-D-Glcp").replace("OH", "OBn"), "donor_4")
            prod = paper.add(Mol("a-D-Glcp").replace("OH", "OAc"), "prod_5b", right_of=donor)
            paper.arrow(donor, prod, above="Au(I) cat.")
            p_res = paper.export(td_p / "paper_fig", formats=("json",))
            paper_doc = Path(p_res["doc"])
            self.assertTrue(paper_doc.is_file())

            # 2. Target ACS figure (BL=14.4) imports live molecules -> auto-rescaled to BL=14.4
            target = Canvas("acs")
            imp_d = target.import_from(paper_doc, "donor_4", at=(1.0, 1.5), name="d4")
            imp_p = target.import_from(paper_doc, "prod_5b", right_of=imp_d, gap=2.4, name="p5b")
            self.assertAlmostEqual(target._wb.resolve(imp_d)._item.mol.bond_length, 14.4, places=1)
            target.arrow(imp_d, imp_p, above="cat.", name="arr1")
            card = target.box([imp_d, imp_p, "arr1"], "card_main", title="Reused Scheme")

            # Deliberately create overflow by nudging p5b outside right border of card_main
            target.move(imp_p, dx=2.5, dy=0.0)
            info_bad = target.inspect(sight=td_p / "before_sight.png")
            self.assertGreater(info_bad["conflict_count"], 0)
            self.assertTrue(Path(info_bad["sight_png"]).is_file())
            self.assertTrue(any(c.get("kind") == "box_overflow" for c in info_bad["conflicts"]))

            # Fix cleanly with live layout verbs
            target.move(imp_p, dx=-2.5, dy=0.0)
            target.layout(card, refit=True)
            info_ok = target.inspect(sight=td_p / "after_sight.png")
            self.assertEqual(info_ok["conflict_count"], 0, f"Remaining conflicts: {info_ok['conflicts']}")

    def test_top_journal_primitives_reachable_via_live_surface(self) -> None:
        """Verify all audited top-journal primitives work cleanly through the minimal 12-verb Canvas surface."""
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            cv = Canvas("paper")
            a = cv.add("c1ccccc1", "ar")
            b = cv.add("c1ccccc1Br", "arbr", right_of=a)
            cv.arrow(a, b, kind="hv", above="427 nm LED", badge="A", name="hv_arr")
            c = cv.add("c1ccccc1C#N", "arcn", right_of=b)
            cv.arrow(b, c, kind="skip", above="3 steps", name="skip_arr")
            cv.box([a, b, c], "ts_box", style="ts")
            cv.widget(
                "table",
                {"headers": ["Entry", "Yield"], "rows": [["1", "92%"], ["2", "88%"]]},
                below="ts_box",
                name="tbl1",
            )
            cv.widget(
                "energy",
                [{"name": "Path A", "color": "#1D4ED8", "states": [("SM", 0.0), ("TS", 16.4), ("P", -8.2)]}],
                right_of="tbl1",
                name="pes1",
            )
            cv.widget("icon", "led", above="hv_arr", gap=0.4, name="led_ico")
            res = cv.export(td_p / "journal_mix", formats=("json", "cdxml", "png"))
            self.assertTrue(res["ok"])
            self.assertTrue(Path(res["png"]).is_file())

    def test_cs_cli_guide_catalog_run_and_live_e2e(self) -> None:
        """Full harness-agnostic CLI workflow: cs guide -> cs catalog -> cs run -> cs live move/layout/edit/link/inspect/export."""
        rc, out = _run_cli(["guide"])
        self.assertEqual(rc, 0)
        self.assertIn("cs do", out)
        self.assertIn("cs move", out)

        rc, out = _run_cli(["catalog", "presets", "--json"])
        self.assertEqual(rc, 0)
        cat_data = json.loads(out)
        self.assertIn("slide", cat_data["presets"])

        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            state_f = td_p / ".live_state.json"
            script_p = td_p / "build_scheme.py"
            # Notice: ZERO imports needed inside `cs run` script!
            script_p.write_text(
                "\n".join(
                    [
                        "cv = Canvas('slide')",
                        "a = cv.add('a-D-Glcp', 'donor')",
                        "b = cv.add('a-D-Glcp', 'prod', right_of=a)",
                        "cv.arrow(a, b, above='Ph3PAuNTf2 (5 mol%)', below='toluene, r.t.', name='rxn')",
                        "cv.box([a, b, 'rxn'], 'card1', title='Glycosylation')",
                        f"cv.export(r'{td_p / 'scheme'}')",
                    ]
                ),
                encoding="utf-8",
            )

            rc, out = _run_cli(["run", str(script_p), "--state", str(state_f)])
            self.assertEqual(rc, 0, out)
            run_res = json.loads(out)
            self.assertTrue(run_res["ok"])
            self.assertEqual(run_res["conflict_count"], 0)
            self.assertTrue(Path(run_res["doc"]).is_file())
            self.assertTrue(Path(run_res["sight_png"]).is_file())
            self.assertTrue(state_f.is_file())

            # Stateful live edits without passing --doc (reads active state pointer set by `cs run`)
            rc, out = _run_cli(["live", "--state", str(state_f), "move", "prod", "2.0", "0.0"])
            self.assertEqual(rc, 0, out)
            mv_res = json.loads(out)
            self.assertGreater(mv_res["conflict_count"], 0)

            # Atom-level move using 'mol:C2,C3' syntax
            rc, out = _run_cli(["live", "--state", str(state_f), "move", "donor:C2,C3,C4", "0.0", "0.15"])
            self.assertEqual(rc, 0, out)

            # Refit card around moved prod -> conflicts cleared
            rc, out = _run_cli(["live", "--state", str(state_f), "layout", "card1", "--refit"])
            self.assertEqual(rc, 0, out)
            rf_res = json.loads(out)
            self.assertEqual(rf_res["conflict_count"], 0, rf_res)

            # Edit item properties (dim failed structure, update arrow condition)
            rc, out = _run_cli(["live", "--state", str(state_f), "edit", "prod", "--dim"])
            self.assertEqual(rc, 0, out)
            rc, out = _run_cli(["live", "--state", str(state_f), "edit", "rxn", "--above", "Au(I), 2 h"])
            self.assertEqual(rc, 0, out)

            # Add freehand BL curve in-truth via CLI
            rc, out = _run_cli(
                [
                    "live",
                    "--state",
                    str(state_f),
                    "link",
                    "--kind",
                    "curve",
                    "--waypoints",
                    "0,3;1.5,2.4;3,3.1",
                    "--color",
                    "accent",
                    "--name",
                    "c1",
                ]
            )
            self.assertEqual(rc, 0, out)

            # Inspect and final export
            rc, out = _run_cli(["live", "--state", str(state_f), "inspect", "--sites"])
            self.assertEqual(rc, 0, out)
            ins_res = json.loads(out)
            self.assertGreaterEqual(ins_res["item_count"], 5)

            rc, out = _run_cli(
                [
                    "live",
                    "--state",
                    str(state_f),
                    "export",
                    str(td_p / "final_out"),
                    "--formats",
                    "json,cdx,cdxml,png,svg,sight",
                ]
            )
            self.assertEqual(rc, 0, out)
            ex_res = json.loads(out)
            self.assertTrue(ex_res["ok"])
            for k in ("doc", "cdx", "cdxml", "png", "svg", "sight_png"):
                self.assertTrue(ex_res.get(k) and Path(ex_res[k]).is_file(), f"Missing output {k}: {ex_res}")

    def test_all_help_topic_action_cards_execute_cleanly(self) -> None:
        """Every single `cs help <topic>` runnable action card must execute cleanly with zero errors."""
        rc, overview = _run_cli(["help"])
        self.assertEqual(rc, 0)
        self.assertIn("cycle", overview)
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            for topic, cfg in HELP_TOPICS.items():
                rc_t, card_txt = _run_cli(["help", topic])
                self.assertEqual(rc_t, 0, card_txt)
                self.assertIn(topic, card_txt)
                actions = cfg["actions"].strip()
                # Skip comment-only workflow guide cards (`reuse`)
                non_comment = [ln for ln in actions.splitlines() if ln.strip() and not ln.strip().startswith("#")]
                if not non_comment:
                    continue
                res = run_action_script(actions, use_local_prefs=False)
                self.assertTrue(res.get("ok"), f"Help card {topic!r} failed: {res}")
                out_ex = res["canvas"].export(td_p / f"help_{topic}", formats=("json", "cdxml", "png"))
                self.assertTrue(out_ex["ok"], f"Export failed for help card {topic!r}")
                self.assertTrue(Path(out_ex["png"]).is_file())

    def test_cs_do_pure_action_stream_and_top_level_shortcuts(self) -> None:
        """Zero-.py workflow: `cs do` builds reaction + cycle + branch (`pd.arc0`), top-level `cs move/layout/edit` refine."""
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            state_f = td_p / ".live_state.json"
            act_f = td_p / "fig.csa"
            out_base = td_p / "pure_fig"
            act_f.write_text(
                "\n".join(
                    [
                        "new slide",
                        "mol donor a-D-Glcp protect=Bn",
                        "mol prod a-D-Glcp protect=Ac right_of=donor halo=C1:accent",
                        'arrow rxn donor prod above="Ph3PAuNTf2 (5 mol%), 5 Å MS" below="toluene, 2 h" badge=A',
                        'box grp1 donor,prod,rxn title="Glycosylation" style=frame',
                        'cycle pd nodes="[Pd(0)]|[Ar-Pd(II)-Br]|[Ar-Pd(II)-Nu]" radius=4.2 center=12,11 steps="OA@1|TM@2|RE@3"',
                        'text sub "Ar-Br" at=19,8 color=accent',
                        'branch b1 pd.arc0 sub dir=enter t=0.5 color=accent',
                        f'export "{out_base}"',
                    ]
                ),
                encoding="utf-8",
            )
            rc, out = _run_cli(["do", str(act_f), "--state", str(state_f), "--no-prefs"])
            self.assertEqual(rc, 0, out)
            do_res = json.loads(out)
            self.assertTrue(do_res["ok"])
            self.assertTrue(Path(do_res["doc"]).is_file())
            self.assertTrue(Path(do_res["cdx"]).is_file())
            self.assertTrue(Path(do_res["png"]).is_file())

            # Top-level shortcut verbs with --state placed at the END (order-insensitive!)
            rc, out = _run_cli(["move", "prod", "2.0", "0.0", "--state", str(state_f)])
            self.assertEqual(rc, 0, out)
            mv = json.loads(out)
            self.assertGreater(mv["conflict_count"], 0)

            rc, out = _run_cli(["layout", "grp1", "--refit", "--state", str(state_f)])
            self.assertEqual(rc, 0, out)
            rf = json.loads(out)
            self.assertTrue(rf["ok"])

            rc, out = _run_cli(["edit", "prod", "--dim", "--state", str(state_f)])
            self.assertEqual(rc, 0, out)
            self.assertTrue(json.loads(out)["ok"])

            rc, out = _run_cli(["inspect", "--state", str(state_f), "--no-sight"])
            self.assertEqual(rc, 0, out)
            ins = json.loads(out)
            names = {it["name"] for it in ins["items"] if it.get("name")}
            self.assertIn("pd.arc0", names)
            self.assertIn("b1", names)

    def test_widget_and_card_header_conflict_detection(self) -> None:
        """Detect standalone widget intrusion into boxes and overlaps against card header bars."""
        cv = Canvas("slide", use_local_prefs=False)
        a = cv.add("c1ccccc1O", "sm")
        b = cv.add("COc1ccccc1", "pr", right_of=a)
        cv.arrow(a, b, above="MeI", name="arr1")
        cv.box([a, b, "arr1"], "card1", title="Header Check", style="banner")
        cv.widget("icon", "led", above="arr1", gap=0.9, name="ico1")
        info = cv.inspect()
        self.assertGreater(info["conflict_count"], 0)
        self.assertTrue(any("ico1" in (c.get("names") or []) for c in info["conflicts"]))

    def test_peer_feedback_fixes_smiles_cdxml_import_subscripts_and_dedup_radical(self) -> None:
        """Regression guard for real-world PPT & mechanism peer feedback."""
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            # 1. Double-bond `=` & triple-bond `#` SMILES, C1 leaving group, (OPG)n, broken_frame, auto subscripts, align=top
            actions = "\n".join(
                [
                    "new slide",
                    'mol g1 "C=C1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"',
                    'mol cn1 c1ccccc1C#N right_of=g1 align=top',
                    "mol d1 a-D-Glcp protect=Bn c1=OAc:hash right_of=cn1",
                    "mol d2 from=d1 right_of=d1",
                    "mol gen a-D-Glcp protect=OPGn c1=OABz:wavy below=g1",
                    'arrow rxn1 g1 cn1 above="Ac2O, CCl3CN" below="SnCl4, H2O"',
                    'box bf1 g1,cn1,rxn1 title="Broken Frame" style=broken_frame',
                    f'export "{td_p / "peer_src"}"',
                ]
            )
            res = run_action_script(actions, use_local_prefs=False)
            self.assertTrue(res.get("ok"), res)
            cdxml_p = Path(res["export"]["cdxml"])
            self.assertTrue(cdxml_p.is_file())
            xml_txt = cdxml_p.read_text(encoding="utf-8")
            # Auto chemical subscripts on arrow conditions (face="32" in CDXML)
            self.assertIn('face="32"', xml_txt)

            # 2. Direct import from legacy `.cdxml` file into a new live canvas
            cv_new = Canvas("paper", use_local_prefs=False)
            cv_new.import_from(cdxml_p)
            self.assertGreaterEqual(cv_new.inspect()["item_count"], 4)

            # 3. Radical badge deduplication (SMILES radical + badge=radical -> exactly 1 Electron dot)
            m_rad = Mol("CC1(C)OC[C@H](O1)[C@H]2O[C@](CC(F)(F)F)[C@@H]3OC(C)(C)O[C@H]23").atom("C1", badge="radical")
            el_dots = [
                d
                for d in m_rad._wb._decorations
                if d.get("kind") == "symbol" and str(d.get("symbol_type", "")).lower() == "electron"
            ]
            self.assertEqual(len(el_dots), 1)

            # 4. Near-zero sagitta arc_arrow degrades cleanly to straight arrow without CDX int32 overflow
            cv_sag = Canvas("paper", use_local_prefs=False)
            a = cv_sag.add("CCO", "a")
            b = cv_sag.add("CC=O", "b", right_of=a)
            cv_sag._wb.arc_arrow(a, b, sagitta=0.0)
            ex_sag = cv_sag.export(td_p / "sag0", formats=("cdx", "cdxml"))
            self.assertTrue(ex_sag["ok"])
            self.assertTrue(Path(ex_sag["cdx"]).is_file())


if __name__ == "__main__":
    unittest.main()
