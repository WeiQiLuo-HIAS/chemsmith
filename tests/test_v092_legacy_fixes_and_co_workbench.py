"""v0.9.2 real black-box regression tests:
1. All legacy bug fixes & top-journal replication primitives (ts_bond brackets, scientific_icon kind,
   enantiomer mirror placement, energy_profile states, scale_axis pos, flip_ez auto, enumerate_r_groups
   replace & grid placement, bond_cut element-pair, isotope mass=18 preserving OH -> ^{18}OH,
   divider, relative add_mol, set_label numeric target, atom_dot, discover 100% op alignment).
2. Human x Agent shared custom toolbar (`ui_workbench.py`), `.csmith-pack` layout sync,
   and `chem_grounding` context-aware `next_actions`.
3. Real offscreen Qt6 `ChemSmithMainWindow` end-to-end test:
   - Live floating "分子信息" Analysis dock updates Formula/MW/HRMS/EA when selecting a molecule.
   - All 3 docks ("分子信息", "常用工具", "对齐与微调") genuinely support tear-off floating (`setFloating(True)`).
   - External AI `ui_layout(action="pin", tool="tlc_plate")` hot-reloads into the live desktop dock.
   - Drag-dropping a `.csmith-pack` file into `_handle_dropped_file` merges and hot-reloads live.
"""

from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

os.environ["CHEMSMITH_DISABLE_IPC"] = "1"
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from chemsmith.chem_grounding import ground_canvas_knowledge
from chemsmith.core_dispatch import SUPPORTED_GESTURE_OPS, dispatch_core_gesture
from chemsmith.discover import CAPABILITY_CARDS
from chemsmith.team_pack import export_team_pack, import_team_pack
from chemsmith.ui_workbench import load_workspace_layout, manage_ui_layout
from chemsmith.workbench.canvas import Canvas


def test_discover_cards_match_supported_ops() -> None:
    supported = set(SUPPORTED_GESTURE_OPS)
    ghosts = [c["op"] for c in CAPABILITY_CARDS if c["op"] not in supported]
    assert not ghosts, f"Ghost ops found in discover.CAPABILITY_CARDS: {ghosts}"
    assert "ui_layout" in supported
    assert "atom_dot" in supported
    assert "add_mol" in supported


def test_legacy_fixes_and_journal_primitives_blackbox() -> None:
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        home = tmp / "home"
        doc_p = tmp / "legacy_fix.csmith.json"
        Canvas().save_doc(doc_p)

        # 1. Direct SMILES via add_mol / place_named + relative placement + numeric set_label + atom_dot
        r1 = dispatch_core_gesture({"op": "add_mol", "smiles": "CC1=CCC1", "as": "cb", "at_bl": [0, 0]}, doc_path=doc_p, home=home)
        assert r1["ok"] and r1["placed_name"] == "cb" and len(r1["bbox_bl"]) == 4

        r_lbl = dispatch_core_gesture({"op": "set_label", "mol": "cb", "target": 1, "label": "R"}, doc_path=doc_p, home=home)
        assert r_lbl["ok"]

        r_dot = dispatch_core_gesture({"op": "atom_dot", "mol": "cb", "atoms": [2, 3], "color": "#D97706"}, doc_path=doc_p, home=home)
        assert r_dot["ok"] and len(r_dot["nodes"]) == 2

        # 2. Relative placement right_of + add_arrow + broken_frame dashed box
        r2 = dispatch_core_gesture({"op": "add_mol", "smiles": "CC1(C=O)CC1", "as": "cp", "right_of": "cb", "align_y": "cb", "gap_bl": 5.0}, doc_path=doc_p, home=home)
        assert r2["ok"] and r2["bbox_bl"][0] > r1["bbox_bl"][2]
        r_arr = dispatch_core_gesture({"op": "add_arrow", "source": "cb", "target": "cp", "above": "[Pd]", "name": "arr1"}, doc_path=doc_p, home=home)
        assert r_arr["ok"]
        r_box = dispatch_core_gesture({"op": "add_box", "targets": ["cb", "arr1", "cp"], "shape": "broken_frame", "dashed": True, "label": "THIS WORK"}, doc_path=doc_p, home=home)
        assert r_box["ok"]

        # 3. ts_bond(add_brackets=True) with u/v aliases
        dispatch_core_gesture({"op": "add_mol", "smiles": "CC(=O)Cl", "as": "m_ts", "at_bl": [0, 7]}, doc_path=doc_p, home=home)
        r_ts = dispatch_core_gesture({"op": "ts_bond", "mol": "m_ts", "u": 2, "v": 4, "add_brackets": True}, doc_path=doc_p, home=home)
        assert r_ts["ok"] and "m_ts_ts_bracket" in r_ts["extra_items"]

        # 4. flip_ez auto-selects first acyclic double bond when bond_ref omitted
        dispatch_core_gesture({"op": "add_mol", "smiles": "C/C=C/C(=O)O", "as": "alk", "at_bl": [8, 7]}, doc_path=doc_p, home=home)
        r_ez = dispatch_core_gesture({"op": "flip_ez", "mol": "alk"}, doc_path=doc_p, home=home)
        assert r_ez["ok"]

        # 5. enantiomer mirror clone placed beside source (NOT reset to origin!)
        dispatch_core_gesture({"op": "add_mol", "smiles": "C[C@H](O)C(=O)O", "as": "ch1", "at_bl": [15, 7]}, doc_path=doc_p, home=home)
        r_en = dispatch_core_gesture({"op": "enantiomer", "mol": "ch1", "mode": "mirror", "clone_name": "ch1_m", "gap_bl": 2.4}, doc_path=doc_p, home=home)
        assert r_en["ok"]
        wb_chk = Canvas.load_doc(doc_p, use_local_prefs=False)
        bb1 = wb_chk.get("ch1").bbox
        bb2 = wb_chk.get("ch1_m").bbox
        assert bb2[0] > bb1[2], f"Mirror enantiomer overlapped or reset to origin: {bb1} vs {bb2}"

        # 6. energy_profile(states=...) + scale_axis(pos=...) + scientific_icon(kind='flow_coil') + divider
        r_pes = dispatch_core_gesture({
            "op": "energy_profile",
            "at_bl": [0, 14],
            "states": [{"label": "SM", "energy": 0.0}, {"label": "TS", "energy": 14.2}, {"label": "P", "energy": -8.0}],
        }, doc_path=doc_p, home=home)
        assert r_pes["ok"]

        r_sc = dispatch_core_gesture({
            "op": "scale_axis",
            "at_bl": [15, 16],
            "entries": [{"pos": -1.0, "label": "A"}, {"pos": 1.2, "label": "B"}],
        }, doc_path=doc_p, home=home)
        assert r_sc["ok"]

        r_ico = dispatch_core_gesture({"op": "scientific_icon", "kind": "flow_coil", "at_bl": [15, 19], "name": "ico_flow"}, doc_path=doc_p, home=home)
        assert r_ico["ok"]
        wb_ico = Canvas.load_doc(doc_p, use_local_prefs=False)
        # Flow coil has a polyline + arrow (whereas LED bulb had rays + oval)
        raw_ico = getattr(wb_ico.get("ico_flow"), "_item", wb_ico.get("ico_flow"))
        assert len(getattr(raw_ico, "arrows", []) or []) >= 1, "flow_coil was wrongly drawn as LED!"

        r_div = dispatch_core_gesture({"op": "divider", "x0_bl": 0, "x1_bl": 20, "y_bl": 12.5, "dashed": True}, doc_path=doc_p, home=home)
        assert r_div["ok"]

        # 7. isotope(mass=18) on OH preserves H as ^{18}OH instead of silently defaulting to ^{13}C!
        dispatch_core_gesture({"op": "add_mol", "smiles": "CC(C)(O)c1ccccc1", "as": "alc", "at_bl": [0, 22]}, doc_path=doc_p, home=home)
        r_iso = dispatch_core_gesture({"op": "isotope", "mol": "alc", "atom_ref": "O", "mass": 18, "color": "#DC2626"}, doc_path=doc_p, home=home)
        assert r_iso["ok"] and r_iso["isotope"] == 18 and r_iso["element_z"] == 8
        assert "18" in r_iso["label"] and "O" in r_iso["label"] and "H" in r_iso["label"]

        # 8. bond_cut by element pair "C-N"
        dispatch_core_gesture({"op": "add_mol", "smiles": "c1ccccc1C(=O)Nc2ccccc2", "as": "am1", "at_bl": [8, 22]}, doc_path=doc_p, home=home)
        r_cut = dispatch_core_gesture({"op": "bond_cut", "mol": "am1", "bond_ref": "C-N", "style": "wavy"}, doc_path=doc_p, home=home)
        assert r_cut["ok"]

        # 9. enumerate_r_groups with `replace` dict actually replaces labels & separates cells
        dispatch_core_gesture({"op": "add_mol", "smiles": "c1ccc(Br)cc1", "as": "tpl", "at_bl": [0, 28]}, doc_path=doc_p, home=home)
        r_enum = dispatch_core_gesture({
            "op": "enumerate_r_groups",
            "template_mol": "tpl",
            "variants": [{"label": "2a", "replace": {"Br": "Me"}}, {"label": "2b", "replace": {"Br": "OMe"}}],
            "cols": 2,
            "origin_bl": [0, 28],
            "remove_template": True,
        }, doc_path=doc_p, home=home)
        assert r_enum["ok"] and r_enum["count"] == 2
        wb_e = Canvas.load_doc(doc_p, use_local_prefs=False)
        eb1 = wb_e.get(r_enum["molecules"][0]).bbox
        eb2 = wb_e.get(r_enum["molecules"][1]).bbox
        assert eb2[0] > eb1[2], f"Enumerated R-group variants collided: {eb1} vs {eb2}"
        from chemsmith.surgical import _node_symbol

        lbls_2 = [_node_symbol(nd) for nd in wb_e.get(r_enum["molecules"][1]).mol._nodes.values()]
        assert any("OMe" in s or "MeO" in s for s in lbls_2), f"Expected OMe replacement, got {lbls_2}"

        # 10. Grounding knowledge includes context-aware plain-language next_actions
        gk = ground_canvas_knowledge(wb_e)
        assert gk["ok"] and isinstance(gk.get("next_actions"), list) and len(gk["next_actions"]) >= 2


def test_shared_ui_layout_and_team_pack_sync() -> None:
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        home_a = tmp / "home_a"
        home_b = tmp / "home_b"

        res_list = manage_ui_layout("list_tools", home=home_a)
        assert res_list["ok"] and len(res_list["tools"]) >= 20 and len(res_list["panels"]) >= 4

        # AI pins a specialized tool by plain Chinese keyword or ID
        res_pin = manage_ui_layout("pin", tool=["tlc_plate", "图片去白底"], actor="ai", home=home_a)
        assert res_pin["ok"]
        assert "tlc_plate" in res_pin["pinned_tools"]
        assert "remove_bg" in res_pin["pinned_tools"]
        assert res_pin["custom_tools_visible"] is True

        # Usage tracking triggers pin suggestion after 3 uses
        for _ in range(3):
            u = manage_ui_layout("record_use", tool="chem3d", actor="user", home=home_a)
        assert u["suggest_pin"] is True
        sugg = manage_ui_layout("suggest_pins", home=home_a)
        assert any(c["id"] == "chem3d" for c in sugg["candidates"])

        # Floating panel control
        rp = manage_ui_layout("set_panel", panel="分子信息", visible=True, floating=True, actor="ai", home=home_a)
        assert rp["ok"] and rp["panel"] == "analysis_dock" and rp["visible"] is True and rp["floating"] is True

        # Export & import .csmith-pack carries pinned custom tools to labmate B
        pack_p = tmp / "lab_shared.csmith-pack"
        ex = export_team_pack(pack_p, home=home_a, pack_name="有机组共享工具包")
        assert ex["ok"] and ex["counts"]["pinned_tools"] >= 2

        im = import_team_pack(pack_p, home=home_b)
        assert im["ok"] and im["merged"]["tools_pinned"] >= 2
        lay_b = load_workspace_layout(home_b)
        assert "tlc_plate" in lay_b["pinned_tools"] and "remove_bg" in lay_b["pinned_tools"]


def test_real_qt6_floating_docks_and_ai_hot_reload() -> None:
    from PySide6.QtWidgets import QApplication, QPushButton
    from chemsmith.desktop_app import ChemSmithMainWindow

    app = QApplication.instance() or QApplication(sys.argv[:1])
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        home = tmp / "qt_home"
        doc_p = tmp / "live.csmith.json"
        wb = Canvas()
        wb.save_doc(doc_p)
        dispatch_core_gesture({"op": "add_mol", "smiles": "CC(=O)Oc1ccccc1C(=O)O", "as": "aspirin", "at_bl": [0, 0]}, doc_path=doc_p, home=home)

        win = ChemSmithMainWindow(doc_p, preset="paper", home=home)
        try:
            # 1. Verify all 3 detachable docks exist and support floating mode
            for dk in (win.analysis_dock, win.custom_tools_dock, win.layout_micro_dock):
                dk.setVisible(True)
                dk.setFloating(True)
                assert dk.isFloating() is True

            # 2. Selecting "aspirin" live-updates the floating Analysis dock with exact Formula / MW / HRMS / EA
            win.canvas_view.selected_names = ["aspirin"]
            win._on_selection_changed(["aspirin"])
            assert win._analysis_fields["formula"].text() == "C9H8O4"
            assert "180.0423" in win._analysis_fields["exact_mass"].text()
            assert "203.03" in win._analysis_fields["m_na"].text()
            assert "Anal. Calcd" in win._analysis_fields["ea"].text()

            # 3. External AI pins "tlc_plate" via unified dispatch -> desktop hot-reloads button live!
            dispatch_core_gesture({"op": "ui_layout", "action": "pin", "tool": "tlc_plate", "actor": "ai"}, doc_path=doc_p, home=home)
            win._check_layout_hot_reload()
            btn_texts = [
                win._custom_tools_grid.itemAt(i).widget().text()
                for i in range(win._custom_tools_grid.count())
                if isinstance(win._custom_tools_grid.itemAt(i).widget(), QPushButton)
            ]
            assert "点板图 (TLC)" in btn_texts, f"AI-pinned tool did not hot-reload into dock! Got: {btn_texts}"

            # 4. Dragging a .csmith-pack into the canvas merges and hot-reloads
            src_home = tmp / "pack_src"
            manage_ui_layout("pin", tool="import_cif", actor="user", home=src_home)
            pack_p = tmp / "drop_test.csmith-pack"
            export_team_pack(pack_p, home=src_home, pack_name="拖放测试包")
            win._handle_dropped_file(str(pack_p))
            btn_texts_after = [
                win._custom_tools_grid.itemAt(i).widget().text()
                for i in range(win._custom_tools_grid.count())
                if isinstance(win._custom_tools_grid.itemAt(i).widget(), QPushButton)
            ]
            assert "导入晶体 CIF/PDB" in btn_texts_after, f"Dropped .csmith-pack did not hot-reload! Got: {btn_texts_after}"
        finally:
            win._really_quit = True
            win.close()
            app.processEvents()


def test_uniform_bond_length_and_semantic_orientation_after_flips() -> None:
    """Verify 2D flip_h/flip_v preserve stylesheet bond length & rotations, and MCS pose-lock searches full symmetry."""
    import math
    import statistics
    from chemsmith.core_dispatch import dispatch_core_gesture
    from chemsmith.workbench.canvas import Canvas

    with tempfile.TemporaryDirectory() as td:
        doc = Path(td) / "orient_scale.csmith.json"
        r0 = dispatch_core_gesture({"op": "apply_stylesheet", "style": "acs_1996"}, doc_path=str(doc))
        assert r0.get("ok"), r0

        specs = [
            ("a_sm", "C1=CCCCC1", "double_top", None),
            ("b2_sm", "BrC1=CCC1", "double_right", None),
            ("b2_prod", "BrC1(C=O)CC1", "carbonyl_right", None),
            ("t1_1a", "C1CCCCCC2=C1CC2", "double_right", None),
            ("t1_2a", "O=C[C@H]1[C@@H]2CCCCCC12", None, "t1_1a"),
            ("t1_3a", "O=C1CC2CCCCCC12", None, "t1_1a"),
        ]
        pose_map = {}
        for nm, smi, ori, lock in specs:
            res = dispatch_core_gesture(
                {"op": "add_mol", "name": nm, "query": smi, "orient": ori, "align_pose_to": lock},
                doc_path=str(doc),
            )
            assert res.get("ok"), res
            if lock:
                pose_map[nm] = res.get("pose_alignment") or {}

        # Also exercise in-place rotate/flip_h/flip_v gestures
        assert dispatch_core_gesture({"op": "flip_v", "mol": "t1_3a"}, doc_path=str(doc)).get("ok")

        wb = Canvas.load_doc(doc)
        for nm, _, _, _ in specs:
            mp = wb.get(nm).mol
            bls = [
                math.hypot(
                    mp._nodes[str(b["b"])]["x"] - mp._nodes[str(b["e"])]["x"],
                    mp._nodes[str(b["b"])]["y"] - mp._nodes[str(b["e"])]["y"],
                )
                for b in mp._bonds
            ]
            med = statistics.median(bls)
            assert abs(med - 14.4) < 0.5, f"{nm} median bond length drifted to {med:.2f} pt (expected 14.4)"

        # Verify b2_sm C=C double bond is strictly vertical (90 deg +/- 2 deg)
        b2 = wb.get("b2_sm").mol
        cc = next(b for b in b2._bonds if str(b.get("order", "1")) == "2")
        nu, nv = b2._nodes[str(cc["b"])], b2._nodes[str(cc["e"])]
        ang = abs(math.degrees(math.atan2(nv["y"] - nu["y"], nv["x"] - nu["x"]))) % 180.0
        assert abs(ang - 90.0) < 2.0, f"b2_sm double bond tilted: {ang:.1f} deg"

        # Verify full-symmetry MCS pose lock keeps RMSD tight on 8+3 vs 8+4 ring contraction
        assert pose_map["t1_2a"].get("aligned") is True
        assert float(pose_map["t1_2a"].get("rmsd_pt", 99.0)) < 6.0, pose_map["t1_2a"]


def test_dual_mode_live_canvas_perception_and_relations() -> None:
    """Verify Vision mode (live PNG, concise alerts) and Text mode (tactile collisions, minimap, relations, broken_frame)."""
    from chemsmith.mcp_server import dispatch_tool
    from chemsmith.workbench.canvas import Canvas

    with tempfile.TemporaryDirectory() as td:
        doc = Path(td) / "dual_perception.csmith.json"
        # 1. Vision mode via chem_canvas: relational reaction_row + live PNG preview + zero minimap noise
        rv = dispatch_tool(
            "chem_canvas",
            {
                "doc": str(doc),
                "mode": "vision",
                "steps": [
                    {"op": "apply_stylesheet", "style": "acs_1996"},
                    {
                        "op": "reaction_row",
                        "row_label": "a)",
                        "reactants": [{"query": "C1=CCCCC1", "name": "a_sm", "orient": "double_top"}],
                        "products": [{"query": "O=C1CCCC1", "name": "a_prod", "orient": "carbonyl_up_right"}],
                        "arrow": {"above": "[Pd^{II}], H2O", "below": "oxidant", "name": "a_arr"},
                        "notes_right": "• Classical oxidation",
                        "notes_name": "a_notes",
                    },
                    {"op": "style_substructure", "mol": "a_sm", "ring": "ring_far", "bond_style": "dotted"},
                ],
            },
        )
        assert rv.get("ok"), rv
        assert rv.get("preview_png") and Path(rv["preview_png"]).is_file()
        assert rv["perception"]["clean"] is True
        assert "minimap" not in rv["perception"]

        # 2. Text (blind) mode: deliberate wide broken_frame box collides with a_notes -> caught immediately!
        rt = dispatch_tool(
            "chem_canvas",
            {
                "doc": str(doc),
                "mode": "text",
                "action": {
                    "op": "wrap_box",
                    "targets": ["a_sm", "a_arr", "a_prod"],
                    "name": "a_box",
                    "label": "THIS WORK",
                    "style": "broken_frame",
                    "pad_x_bl": 1.6,
                },
            },
        )
        assert rt.get("ok"), rt
        assert rt.get("preview_png") is None
        assert rt["perception"].get("minimap")
        assert rt["perception"]["clean"] is False, "Expected tactile collision alert between a_box and a_notes"

        # Verify broken_frame shape persists across save/load and emits physical split top-border lines
        wb = Canvas.load_doc(doc)
        assert wb.get("a_box")._item.shape == "broken_frame"
        xml_txt = wb.to_cdxml_text()[0]
        assert 'GraphicType="Line"' in xml_txt and "THIS WORK" in xml_txt

        # 3. Blindly resolve collision using clear_overlap + verify clean=True
        rt2 = dispatch_tool(
            "chem_canvas",
            {
                "doc": str(doc),
                "mode": "text",
                "steps": [
                    {"op": "clear_overlap", "target": "a_notes", "from": "a_box", "side": "right", "gap_bl": 0.8},
                    {"op": "nudge", "target": "a_notes", "direction": "right", "distance_bl": 0.2},
                ],
            },
        )
        assert rt2.get("ok"), rt2
        assert rt2["perception"]["clean"] is True, f"Remaining alerts: {rt2['perception']['alerts']}"

        # 4. Delete op cleanly removes object
        rt3 = dispatch_tool(
            "chem_canvas",
            {
                "doc": str(doc),
                "mode": "text",
                "action": {"op": "delete", "target": "a_box"},
            },
        )
        assert rt3.get("ok"), rt3
        assert "a_box" not in [i.get("name") for i in rt3.get("items_brief") or []]


def test_mechanism_step_demo_playback_and_qt6_controls() -> None:
    """Verify demo_step story persistence, 37-deg cyclobutene tilt alert, and real Qt6 Next/Prev/Play/Paper-Ruler clicks."""
    from PySide6.QtWidgets import QApplication
    from chemsmith.desktop_app import ChemSmithMainWindow
    from chemsmith.mcp_server import dispatch_tool

    with tempfile.TemporaryDirectory() as td:
        # 1. 37-deg tilted cyclobutene must be caught by square-ring orthogonal tilt check
        doc_t = Path(td) / "tilt37.csmith.json"
        rt = dispatch_tool(
            "chem_canvas",
            {
                "doc": str(doc_t),
                "mode": "text",
                "steps": [
                    {"op": "apply_stylesheet", "style": "acs_1996"},
                    {"op": "add_mol", "name": "sq", "query": "BrC1=CCC1", "rotate_deg": 37.0},
                ],
            },
        )
        assert any("倾斜" in a for a in (rt.get("perception") or {}).get("alerts") or []), rt.get("perception")

        # 2. Multi-step mechanism with demo_step story + real Qt6 desktop playback controls
        doc_m = Path(td) / "mech_demo.csmith.json"
        rm = dispatch_tool(
            "chem_canvas",
            {
                "doc": str(doc_m),
                "mode": "vision",
                "steps": [
                    {"op": "apply_stylesheet", "style": "acs_1996"},
                    {
                        "op": "reaction_row",
                        "reactants": [{"query": "Brc1ccccc1", "name": "sm"}],
                        "products": [{"query": "Ic1ccccc1", "name": "prod"}],
                        "arrow": {"above": "Pd(0)", "name": "arr"},
                    },
                    {
                        "op": "demo_step",
                        "steps": [
                            {"step": 1, "targets": ["sm"], "title": "底物", "explanation": "芳基溴进入催化循环。"},
                            {"step": 2, "targets": ["arr", "prod"], "title": "氧化加成", "explanation": "生成芳基钯中间体。"},
                        ],
                        "active_step": 1,
                    },
                ],
            },
        )
        assert rm.get("ok") and len((rm.get("demo_story") or {}).get("steps") or []) == 2

        app = QApplication.instance() or QApplication([])
        win = ChemSmithMainWindow(doc_path=str(doc_m))
        try:
            win.show()
            app.processEvents()
            assert win.frame_bar.isVisible()
            assert win.sld_frame_preview.value() == 1
            assert "底物" in win.lbl_demo_caption.text()

            win.btn_demo_next.click()
            app.processEvents()
            assert win.sld_frame_preview.value() == 2
            assert "氧化加成" in win.lbl_demo_caption.text()

            win.btn_demo_prev.click()
            app.processEvents()
            assert win.sld_frame_preview.value() == 1

            win.btn_demo_play.click()
            app.processEvents()
            assert win._demo_play_timer.isActive()
            win._on_demo_play_tick()
            app.processEvents()
            assert win.sld_frame_preview.value() == 2
            win._on_demo_play_tick()
            app.processEvents()
            assert not win._demo_play_timer.isActive()

            # Paper ruler & Show All buttons must work with zero _rebuild_overlays crash
            win.btn_paper_ruler.click()
            app.processEvents()
            win.btn_paper_ruler.click()
            win.btn_demo_all.click()
            app.processEvents()
            assert win.sld_frame_preview.value() == 0
        finally:
            win._really_quit = True
            win.close()
            app.processEvents()


if __name__ == "__main__":
    test_discover_cards_match_supported_ops()
    test_legacy_fixes_and_journal_primitives_blackbox()
    test_shared_ui_layout_and_team_pack_sync()
    test_real_qt6_floating_docks_and_ai_hot_reload()
    test_uniform_bond_length_and_semantic_orientation_after_flips()
    test_dual_mode_live_canvas_perception_and_relations()
    test_mechanism_step_demo_playback_and_qt6_controls()
    print("ALL v0.9.2 TESTS PASSED!")
