"""Regression tests for universal curve, spline, reaction_junction, cycle concentricity,
conformation swap, and permanent SMILES anchor capabilities."""

from __future__ import annotations

import json
import math
import os
import tempfile
import unittest
from pathlib import Path

from chemsmith.core_dispatch import dispatch_core_gesture
from chemsmith.discover import discover_capabilities
from chemsmith.quality_probe import probe_canvas_quality
from chemsmith.workbench.canvas import Canvas
from chemsmith.workbench.mol import Mol


class TestCurveAndJunctionEngine(unittest.TestCase):
    def setUp(self) -> None:
        os.environ["CHEMSMITH_DISABLE_IPC"] = "1"
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp_dir = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_concentric_cycle_and_predictable_arc_names(self) -> None:
        doc = self.tmp_dir / "cycle.csmith.json"
        res = dispatch_core_gesture(
            {
                "ops": [
                    {
                        "op": "cycle",
                        "name": "pd_cat",
                        "center_bl": [0, 0],
                        "radius_bl": 3.0,
                        "nodes": [
                            {"text": "Pd(0)", "sphere": True, "flat": True, "fill": "#1E3A8A", "label_color": "#FFFFFF"},
                            {"text": "Pd(II)", "sphere": True, "flat": True, "fill": "#B91C1C", "label_color": "#FFFFFF"},
                            {"text": "Pd(IV)", "sphere": True, "flat": True, "fill": "#047857", "label_color": "#FFFFFF"},
                        ],
                    },
                    {"op": "add_mol", "smiles": "C=CC(=O)OC", "as": "sub", "at_bl": [6.5, -2.5]},
                    {"op": "add_mol", "smiles": "c1ccc(C=CC(=O)OC)cc1", "as": "prod", "at_bl": [6.5, 2.5]},
                    # Predictable `<cycle_name>_arc_1` naming + large deflection angle auto-Bezier branch_at
                    {"op": "branch_at", "arc": "pd_cat_arc_1", "t": 0.55, "from": "sub", "direction": "enter", "name": "br_in"},
                    {"op": "branch_at", "arc": "pd_cat_arc_1", "t": 0.55, "to": "prod", "direction": "exit", "name": "br_out"},
                ]
            },
            doc_path=doc,
        )
        self.assertTrue(res["ok"])
        wb = Canvas.from_doc(json.loads(doc.read_text(encoding="utf-8")))
        probe = probe_canvas_quality(wb)
        self.assertTrue(probe["ok"], f"Unexpected probe issues: {probe['issues']}")
        self.assertEqual(probe["stats"]["cycle_rings_checked"], 1)
        self.assertEqual(probe["stats"]["cycle_nodes_checked"], 3)

        # Verify strict G1 tangency (< 1 deg) on both enter and exit branches against parent arc
        arc_it = wb.get("pd_cat_arc_1")._item
        br_in = wb.get("br_in")._item
        br_out = wb.get("br_out")._item
        t_arc = arc_it.tangent(0.55)
        for name, t_br in (("br_in", br_in.tangent(1.0)), ("br_out", br_out.tangent(0.0))):
            dot = abs(t_arc[0] * t_br[0] + t_arc[1] * t_br[1])
            ang = math.degrees(math.acos(min(1.0, dot)))
            self.assertLess(ang, 1.0, f"{name} tangent mismatch: {ang:.2f} deg")

    def test_reaction_junction_all_topologies_and_serialization(self) -> None:
        doc = self.tmp_dir / "junctions.csmith.json"
        res = dispatch_core_gesture(
            {
                "ops": [
                    # 1-in -> 3-out parallel divergent fork
                    {"op": "add_mol", "smiles": "CC(=O)c1ccccc1", "as": "ket", "at_bl": [0, 0]},
                    {"op": "add_mol", "smiles": "CC(O)c1ccccc1", "as": "p1", "at_bl": [11.0, -5.4]},
                    {"op": "add_mol", "smiles": "CC(=NO)c1ccccc1", "as": "p2", "at_bl": [11.0, 0.0]},
                    {"op": "add_mol", "smiles": "CC(C)(O)c1ccccc1", "as": "p3", "at_bl": [11.0, 5.4]},
                    {
                        "op": "reaction_junction",
                        "name": "div3",
                        "inputs": ["ket"],
                        "outputs": [
                            {"to": "p1", "label": "NaBH4"},
                            {"to": "p2", "label": "NH2OH"},
                            {"to": "p3", "label": "MeMgBr", "label_side": "inside"},
                        ],
                        "end_style": "parallel",
                        "hub_ratio": 0.24,
                        "stem_len_bl": 0.6,
                    },
                    # 2-in -> 2-out competitive dual-pathway junction
                    {"op": "add_mol", "smiles": "CC=C", "as": "alk", "at_bl": [19.0, -4.0]},
                    {"op": "add_text", "text": "N3^•", "as": "rad", "at_bl": [23.5, -2.5]},
                    {"op": "add_mol", "smiles": "CCC", "as": "hat_p", "at_bl": [18.5, 4.0]},
                    {"op": "add_mol", "smiles": "CC(Cl)C", "as": "xat_p", "at_bl": [24.0, 2.5]},
                    {
                        "op": "reaction_junction",
                        "name": "dual22",
                        "inputs": ["alk", "rad"],
                        "outputs": [
                            {"to": "hat_p"},
                            {"to": "xat_p", "badge": {"text": "C", "style": "round_square"}},
                        ],
                        "hub_bl": [20.8, -0.5],
                        "flow_dir": [-0.30, 0.95],
                    },
                ]
            },
            doc_path=doc,
        )
        self.assertTrue(res["ok"])
        wb = Canvas.from_doc(json.loads(doc.read_text(encoding="utf-8")))
        probe = probe_canvas_quality(wb)
        self.assertTrue(probe["ok"], f"Probe failed: {probe['issues']}")
        self.assertEqual(probe["stats"]["junctions_checked"], 2)

        # Round-trip CDXML / CDX / PNG / SVG export without error
        cdxml_p = self.tmp_dir / "j.cdxml"
        saved = wb.save(str(cdxml_p), emit_cdx=True, emit_png=True, emit_svg=True)
        self.assertTrue(saved.get("ok"))
        self.assertGreater(Path(saved["cdxml"]).stat().st_size, 500)
        self.assertGreater(Path(saved["cdx"]).stat().st_size, 200)
        self.assertGreater(Path(saved["png"]).stat().st_size, 1000)
        self.assertGreater(Path(saved["svg"]).stat().st_size, 500)
        self.assertIn("<curve", Path(saved["cdxml"]).read_text(encoding="utf-8"))

    def test_permanent_smiles_anchors_and_swap_substituents(self) -> None:
        doc = self.tmp_dir / "swap.csmith.json"
        res = dispatch_core_gesture(
            {
                "ops": [
                    {"op": "add_mol", "smiles": "[CH3:1][C:2]([CH3:3])([OH:4])[CH2:5][NH2:6]", "as": "m1", "at_bl": [0, 0]},
                ]
            },
            doc_path=doc,
        )
        self.assertTrue(res["ok"])
        wb0 = Canvas.from_doc(json.loads(doc.read_text(encoding="utf-8")))
        m0 = wb0.get("m1").mol
        n1_before = m0._nodes[m0._role_ids[":1"]]
        n4_before = m0._nodes[m0._role_ids[":4"]]
        p1_0, p4_0 = (float(n1_before["x"]), float(n1_before["y"])), (float(n4_before["x"]), float(n4_before["y"]))

        # Also exercise the gesture-level swap_substituents dispatch end-to-end
        res_sw = dispatch_core_gesture(
            {"op": "swap_substituents", "mol": "m1", "a": ":1", "b": ":4"},
            doc_path=doc,
        )
        self.assertTrue(res_sw["ok"])
        wb1 = Canvas.from_doc(json.loads(doc.read_text(encoding="utf-8")))
        m1 = wb1.get("m1").mol
        n1_after = m1._nodes[m1._role_ids[":1"]]
        n4_after = m1._nodes[m1._role_ids[":4"]]
        self.assertLess(math.hypot(float(n1_after["x"]) - p4_0[0], float(n1_after["y"]) - p4_0[1]), 1.5)
        self.assertLess(math.hypot(float(n4_after["x"]) - p1_0[0], float(n4_after["y"]) - p1_0[1]), 1.5)

    def test_discover_exposes_new_capabilities(self) -> None:
        r1 = discover_capabilities("reaction junction merge fork 竞争路径")
        ops1 = [c["op"] for c in r1.get("matches", [])]
        self.assertIn("reaction_junction", ops1)
        r2 = discover_capabilities("spline bezier 样条曲线")
        ops2 = [c["op"] for c in r2.get("matches", [])]
        self.assertIn("spline_arrow", ops2)
        r3 = discover_capabilities("swap substituents 互换取代基")
        ops3 = [c["op"] for c in r3.get("matches", [])]
        self.assertIn("swap_substituents", ops3)

    def test_real_geometry_silhouette_and_collision_detection(self) -> None:
        from chemsmith.canvas_sense import perceive_canvas

        # 1. Diagonal molecule endpoint lands near real atoms/bonds (never floating at empty bbox corner)
        doc1 = self.tmp_dir / "diag.csmith.json"
        dispatch_core_gesture(
            {
                "ops": [
                    {"op": "add_mol", "smiles": "c1ccc(C=CC(=O)OC)cc1", "as": "cinn", "at_bl": [8.0, 0.0]},
                    {"op": "add_text", "text": "cat", "as": "src", "at_bl": [0.0, -2.0]},
                    {"op": "spline_arrow", "points": ["src", "cinn"], "pad": 7.0, "as": "arr"},
                ]
            },
            doc_path=doc1,
        )
        wb1 = Canvas.from_doc(json.loads(doc1.read_text(encoding="utf-8")))
        arr_tip = wb1.get("arr")._item.point(1.0)
        cinn_it = wb1.get("cinn")._item
        hull_clearance = cinn_it.hull_distance_to_point(*arr_tip)
        # Default whole-compound endpoint stops right at pad=7pt outside the outer convex hull (never dives inside!)
        self.assertGreater(hull_clearance, 4.0)
        self.assertLess(hull_clearance, 10.5)

        # Agent override freedom: explicit side override lands cleanly on left face
        doc_ov = self.tmp_dir / "diag_override.csmith.json"
        dispatch_core_gesture(
            {
                "ops": [
                    {"op": "add_mol", "smiles": "c1ccc(C=CC(=O)OC)cc1", "as": "cinn", "at_bl": [8.0, 0.0]},
                    {"op": "add_text", "text": "cat", "as": "src", "at_bl": [0.0, -2.0]},
                    {"op": "spline_arrow", "points": ["src", {"item": "cinn", "side": "left", "pad_bl": 0.3}], "as": "arr_left"},
                ]
            },
            doc_path=doc_ov,
        )
        wb_ov = Canvas.from_doc(json.loads(doc_ov.read_text(encoding="utf-8")))
        bx0_c, _, _, _ = wb_ov.get("cinn").bbox
        tip_ov = wb_ov.get("arr_left")._item.point(1.0)
        self.assertLess(tip_ov[0], bx0_c)

        # 2. Intentional text-on-curve and mol-on-mol clashes MUST be caught by both Probe 8 and perceive_canvas
        doc2 = self.tmp_dir / "bad_clash.csmith.json"
        dispatch_core_gesture(
            {
                "ops": [
                    {"op": "add_mol", "smiles": "c1ccccc1", "as": "ph1", "at_bl": [0.0, 0.0]},
                    {"op": "add_mol", "smiles": "c1ccccc1", "as": "ph2", "at_bl": [1.0, 0.0]},
                    {"op": "spline_arrow", "points": [[0.0, 4.0], [8.0, 4.0]], "as": "line1"},
                    {"op": "add_text", "text": "CLASH", "as": "bad_lbl", "at_bl": [4.0, 4.0]},
                ]
            },
            doc_path=doc2,
        )
        wb2 = Canvas.from_doc(json.loads(doc2.read_text(encoding="utf-8")))
        p2 = probe_canvas_quality(wb2)
        s2 = perceive_canvas(wb2, mode="text")
        self.assertFalse(p2["ok"])
        probe_kinds = {iss["probe"] for iss in p2["issues"]}
        self.assertIn("text_curve_collision", probe_kinds)
        self.assertIn("mol_mol_collision", probe_kinds)
        self.assertFalse(s2["clean"])
        self.assertGreaterEqual(len(s2.get("alerts") or []), 2)

    def test_mcp_tool_annotations_complete_and_boolean(self) -> None:
        import asyncio
        import importlib.util

        if importlib.util.find_spec("mcp") is None:
            self.skipTest("mcp package not installed")
        from chemsmith.mcp_server import create_server

        srv = create_server()
        # Inspect registered list_tools handler directly
        from mcp.types import ListToolsRequest

        handler = srv.request_handlers[ListToolsRequest]
        res = asyncio.run(handler(ListToolsRequest()))
        tools = res.root.tools
        self.assertGreaterEqual(len(tools), 7)
        for t in tools:
            ann = t.annotations
            self.assertIsNotNone(ann, f"MCP tool {t.name} missing annotations")
            for k in ("readOnlyHint", "destructiveHint", "idempotentHint", "openWorldHint"):
                val = getattr(ann, k, None)
                self.assertIsInstance(val, bool, f"MCP tool {t.name} hint {k} must be bool, got {val!r}")

    def test_multi_host_integration_no_false_green_and_clean_uninstall(self) -> None:
        from chemsmith.host_integrate import (
            inspect_host_integrations,
            install_host_integrations,
            uninstall_host_integrations,
        )

        fh = self.tmp_dir / "fake_home"
        (fh / ".dsh").mkdir(parents=True)  # Cold-start DSH without profiles/desktop yet
        (fh / ".cursor").mkdir(parents=True)
        (fh / ".cursor" / "mcp.json").write_text(
            json.dumps({"mcpServers": {"other_srv": {"command": "node", "args": ["x.js"]}}}),
            encoding="utf-8",
        )
        (fh / ".claude").mkdir(parents=True)
        (fh / ".claude.json").write_text(
            json.dumps({"mcpServers": {"keep_srv": {"command": "uvx", "args": ["y"]}}}),
            encoding="utf-8",
        )
        (fh / ".gemini" / "config").mkdir(parents=True)
        (fh / ".codex").mkdir(parents=True)

        st0 = inspect_host_integrations(user_home=fh)
        self.assertFalse(st0["dsh_mcp_profiles"])
        self.assertFalse(st0["cursor_mcp"])
        self.assertFalse(st0["claude_mcp"])

        res_in = install_host_integrations(user_home=fh)
        self.assertTrue(res_in["ok"])
        self.assertTrue({"DSH", "Cursor", "Claude", "反重力", "Codex"}.issubset(set(res_in["connected_hosts"])))

        st1 = inspect_host_integrations(user_home=fh)
        self.assertTrue(st1["dsh_mcp_profiles"] and st1["dsh_cmd_valid"])
        self.assertTrue(st1["cursor_mcp"] and st1["cursor_cmd_valid"])
        self.assertTrue(st1["claude_mcp"] and st1["claude_cmd_valid"])
        self.assertTrue(st1["antigravity_mcp"] and st1["antigravity_cmd_valid"])
        self.assertTrue(st1["codex_skill"])

        res_un = uninstall_host_integrations(user_home=fh)
        self.assertTrue(res_un["ok"])
        st2 = inspect_host_integrations(user_home=fh)
        self.assertFalse(st2["dsh_mcp_profiles"] or st2["dsh_skill"])
        self.assertFalse(st2["cursor_mcp"] or st2["claude_mcp"] or st2["claude_skill"])
        self.assertFalse(st2["antigravity_mcp"] or st2["codex_skill"])
        # Other user MCP entries must remain intact
        cur_after = json.loads((fh / ".cursor" / "mcp.json").read_text(encoding="utf-8"))
        self.assertIn("other_srv", cur_after["mcpServers"])
        self.assertNotIn("chemsmith", cur_after["mcpServers"])
        cl_after = json.loads((fh / ".claude.json").read_text(encoding="utf-8"))
        self.assertIn("keep_srv", cl_after["mcpServers"])
        self.assertNotIn("chemsmith", cl_after["mcpServers"])

    def test_open_adapter_kit_and_custom_thin_shell(self) -> None:
        from chemsmith.shell_hub import (
            build_shell_adapter_kit,
            list_active_shells,
            register_or_heartbeat_shell,
            unregister_shell,
        )

        custom_home = self.tmp_dir / "cs_home"
        doc_p = self.tmp_dir / "rxn.csmith.json"
        kit = build_shell_adapter_kit(home=custom_home, doc_path=doc_p)
        self.assertTrue(kit["ok"])
        self.assertIn("chemsmith", kit["mcp_config"]["mcpServers"])
        self.assertTrue(Path(kit["command"]).exists(), f"resolved MCP command must exist: {kit['command']}")
        md = kit["markdown"]
        self.assertIn("app-rpc", md)
        self.assertIn("ack_outbox", md)
        self.assertIn("unregister_shell", md)
        self.assertIn("chat.sendMessage", md)
        self.assertNotIn("ChemSmith Pro", md)

        # Register a third-party custom thin shell and confirm live discovery + clean unregister
        register_or_heartbeat_shell(
            "my_custom_harness_1",
            "MyCustomHarness",
            host_id="my_custom_harness",
            capabilities=["ui.sidePane", "chat.sendMessage"],
            home=custom_home,
        )
        live = list_active_shells(home=custom_home)
        self.assertTrue(any(s.get("host_name") == "MyCustomHarness" for s in live))
        self.assertTrue(unregister_shell("my_custom_harness_1", home=custom_home))
        self.assertFalse(any(s.get("host_name") == "MyCustomHarness" for s in list_active_shells(home=custom_home)))

    def test_ai_vs_human_edit_isolation_and_svg_rich_text(self) -> None:
        import time
        from chemsmith.canvas.vector_doc import cdxml_text_to_vector_doc
        from chemsmith.render.svg_renderer import render_svg_text
        from chemsmith.studio import StudioState
        from chemsmith.workbench.canvas import Canvas
        from chemsmith.workbench.mol import Mol

        doc_p = self.tmp_dir / "iso_test.csmith.json"
        wb = Canvas(preset="paper")
        hm = wb.place(Mol.stamp("Brc1ccccc1"), at=(0.0, 0.0), name="sm1")
        wb.table(headers=["Reagent", "Equiv"], rows=[["K2CO3", "2.0"]], below=hm, name="tbl1")
        wb.save_doc(doc_p, notify_live=False)

        st = StudioState(doc_p, preset="paper", home=self.tmp_dir)
        self.assertEqual(st.svg_snapshot()["live_edit_count"], 0)
        self.assertFalse(st.is_external_change())

        # 1. External AI modifies the SAME document on disk -> must be detected as external and reset baseline to 0 edits
        time.sleep(0.03)
        wb_ai = Canvas.from_doc(doc_p, use_local_prefs=False)
        wb_ai.text("Pd(PPh3)4 (5 mol%), K2CO3 (2.0 eq)", at=(120.0, -30.0), size=10.0, name="cond1")
        wb_ai.save_doc(doc_p, notify_live=False)
        self.assertTrue(st.is_external_change())
        st.sync_external_baseline()
        self.assertFalse(st.is_external_change())
        self.assertEqual(st.svg_snapshot()["live_edit_count"], 0)

        # 2. Human drags table -> detected accurately and NOT treated as external write
        snap_tbl = st.move_items(["tbl1"], 1.0, 0.5)
        self.assertFalse(st.is_external_change())
        self.assertEqual(snap_tbl["live_edit_count"], 1)
        self.assertEqual(snap_tbl["live_edits"][0]["op"], "move")
        self.assertEqual(snap_tbl["live_edits"][0]["target"], "tbl1")

        # 3. Human edits atom in place via hotkey -> detected as edit_structure without fake move!
        atom0 = next(a for a in snap_tbl["atoms"] if a["mol"] == "sm1")
        snap_at = st.hotkey_atom("sm1", atom0["node_id"], "N")
        ops_sm1 = [e["op"] for e in snap_at["live_edits"] if e["target"] == "sm1"]
        self.assertEqual(ops_sm1, ["edit_structure"], f"In-place atom edit should not emit fake move: {snap_at['live_edits']}")

        # 4. SVG rich-text emits single concrete font-family and xml:space="preserve" (no comma CSS fallback breaking QtSvg)
        wb_txt = Canvas(preset="paper")
        wb_txt.text("Pd(PPh3)4 (5 mol%), K2CO3 (2.0 eq)", at=(100, 40), size=10.0)
        wb_txt.text("监测 19F NMR 及 LC-MS / [M+Na]^+ 515.1087", at=(100, 80), size=10.0)
        xml, *_ = wb_txt._build_cdxml()
        svg = render_svg_text(cdxml_text_to_vector_doc(xml))
        self.assertIn('xml:space="preserve"', svg)
        self.assertNotIn("Arial, Arial, sans-serif", svg)
        self.assertNotIn("Microsoft YaHei, Arial, sans-serif", svg)


if __name__ == "__main__":
    unittest.main()
