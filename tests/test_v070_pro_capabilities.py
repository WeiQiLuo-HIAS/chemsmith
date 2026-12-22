"""Comprehensive regression tests for ChemSmith v0.7.0 Pro capabilities:
1. Cross-molecule MCS common-core alignment (`align_scaffold`) + furanose oxocarbenium Haworth conformer.
2. Native binary CDX `<bracketedgroup>` (0x8017) / `<bracketattachment>` (0x8018) / `<crossingbond>` (0x8019),
   `ArrowEquilibriumRatio` (0x0A33), int32 clamping, and G1 `branch_at` bulge capping.
3. Windows native CDX/PNG clipboard payloads & bidirectional round-trip.
4. Human-in-the-loop coaching loop: Studio pure-canvas HTTP API, pinpoint region/item review notes,
   Sight Overlay visual projection, `cs review` CLI, live semantic diff, rationale corpus logging,
   cold-start agent preference inheritance (`get_guide_text(include_local_prefs=True)`), and pref toggle/delete.
5. Pro binary packaging script (`scripts/build_pro_dist.py --dry-run`) manifest integrity.
"""

from __future__ import annotations

import io
import json
import os
import subprocess
import sys
import tempfile
import threading
import unittest
import urllib.request
import xml.etree.ElementTree as ET
from contextlib import redirect_stdout
from pathlib import Path

from chemsmith.cli import main as cli_main
from chemsmith.clipboard import build_clipboard_payloads, copy_to_clipboard, read_cdx_from_clipboard
from chemsmith.io.normalizer import _i32_from_coord, cdx_bytes_to_cdxml_text, cdxml_text_to_cdx_bytes
from chemsmith.live import Canvas, Mol, get_guide_text, run_action_script
from chemsmith.studio import create_studio_server
from chemsmith.workbench.canvas import Canvas as WBCanvas
from chemsmith.workbench.mol import Mol as WBMol

REPO_ROOT = Path(__file__).resolve().parents[1]


def _run_cli(argv: list[str]) -> tuple[int, str]:
    buf = io.StringIO()
    with redirect_stdout(buf):
        rc = cli_main(argv)
    return rc, buf.getvalue()


def _http_json(url: str, payload: dict | None = None) -> dict:
    if payload is not None:
        data = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"}, method="POST")
    else:
        req = urllib.request.Request(url, method="GET")
    with urllib.request.urlopen(req, timeout=20) as resp:
        return json.loads(resp.read().decode("utf-8"))


class TestV070ProCapabilities(unittest.TestCase):
    def test_stage1_furanose_oxocarbenium_haworth_and_mcs_align(self) -> None:
        """Verify furanose oxocarbenium (`[O+]=C`) Haworth conformer and chirality-preserving MCS alignment."""
        # 1. Furanose oxocarbenium flat Haworth conformer
        oxo = Mol("CC(C)(O[C@H]1[C@H]2O[C@H]([C@@H]1O2)[C@@H]3COC(C)(C)O3)C", conformer="haworth")
        self.assertGreater(len(oxo._wb._nodes), 10)
        oxo_cation = WBMol.stamp("C[C@H]1[C@H](O)[C@H](O)C=[O+]1", conformer="haworth")
        bb = oxo_cation.visual_bbox()
        bl = oxo_cation.bond_length
        self.assertGreater((bb[2] - bb[0]) / bl, 2.5)
        self.assertGreater((bb[3] - bb[1]) / bl, 2.0)

        # 2. Cross-molecule MCS scaffold alignment snaps rotated derivatives back to reference orientation
        cv = Canvas("paper", use_local_prefs=False)
        m1 = cv.add("c1ccc2ccccc2c1O", "ref_naph", at=(0.0, 0.0))
        m2_mol = Mol("c1ccc2ccccc2c1OC").pose(rotate=95.0)
        m3_mol = Mol("c1ccc2ccccc2c1Br").pose(rotate=-120.0)
        m2 = cv.add(m2_mol, "rot_ome", right_of=m1, gap=2.0)
        m3 = cv.add(m3_mol, "rot_br", right_of=m2, gap=2.0)

        rep = cv._wb.align_scaffold([m1, m2, m3], ref=m1)
        self.assertEqual(len(rep), 3)
        for entry in rep[1:]:
            self.assertEqual(entry.get("role"), "aligned", f"Expected MCS alignment success: {entry}")
            self.assertLess(float(entry.get("rmsd_after", 99.0)), 1.0)

        # Also works via live orthogonal `Canvas.layout(..., align="scaffold")`
        m4 = cv.add(Mol("c1ccc2ccccc2c1Cl").pose(rotate=72.0), "rot_cl", right_of=m3, gap=2.0)
        cv.layout([m1, m4], align="scaffold", to=m1)
        self.assertEqual(cv.inspect()["conflict_count"], 0)

    def test_stage2_native_binary_cdx_bracketedgroup_and_arc_safety(self) -> None:
        """Verify 0x8017/0x8018/0x8019 binary CDX round-trip, ArrowEquilibriumRatio, int32 clamping, and branch_at cap."""
        # 1. Native <bracketedgroup> (SRU 'n') + <bracketattachment> + <crossingbond> binary round-trip
        cv = WBCanvas(preset="paper", use_local_prefs=False)
        poly = WBMol.stamp("CCCC")
        poly.repeat_bracket([("n_0", "n_1"), ("n_2", "n_3")], subscript="n")
        cv.place(poly, name="poly_sru")
        raw_in = cv.to_cdxml_text()
        xml_in = raw_in[0] if isinstance(raw_in, tuple) else raw_in
        self.assertIn("<bracketedgroup", xml_in)
        self.assertIn("<bracketattachment", xml_in)
        self.assertIn("<crossingbond", xml_in)

        cdx_bytes = cdxml_text_to_cdx_bytes(xml_in)
        self.assertTrue(cdx_bytes.startswith(b"VjCD0100"))
        xml_rt = cdx_bytes_to_cdxml_text(cdx_bytes)
        root = ET.fromstring(xml_rt)
        bgs = list(root.iter("bracketedgroup"))
        self.assertEqual(len(bgs), 1)
        self.assertEqual(bgs[0].attrib.get("BracketUsage"), "SRU")
        self.assertEqual(bgs[0].attrib.get("SRULabel"), "n")
        self.assertTrue(bgs[0].attrib.get("BracketedObjectIDs"))
        self.assertEqual(len(list(bgs[0].iter("bracketattachment"))), 2)
        self.assertEqual(len(list(bgs[0].iter("crossingbond"))), 2)

        # 2. Numeric MultipleGroup (RepeatCount='4') + ArrowEquilibriumRatio (0x0A33) round-trip
        cv2 = WBCanvas(preset="paper", use_local_prefs=False)
        p2 = WBMol.stamp("CCCC")
        p2.repeat_bracket([("n_0", "n_1"), ("n_2", "n_3")], subscript="4")
        h_a = cv2.place(p2, name="poly_mult")
        h_b = cv2.place(WBMol.stamp("CCO"), right_of=h_a, name="prod")
        cv2.arrow(h_a, h_b, style="eq_forward")
        raw2 = cv2.to_cdxml_text()
        xml2 = raw2[0] if isinstance(raw2, tuple) else raw2
        rt2 = ET.fromstring(cdx_bytes_to_cdxml_text(cdxml_text_to_cdx_bytes(xml2)))
        bgs2 = list(rt2.iter("bracketedgroup"))
        self.assertEqual(len(bgs2), 1)
        self.assertEqual(bgs2[0].attrib.get("BracketUsage"), "MultipleGroup")
        self.assertEqual(bgs2[0].attrib.get("RepeatCount"), "4")

        # 3. 32-bit int coordinate overflow guard & sagitta=0 degradation
        self.assertLessEqual(_i32_from_coord(1e12), 2147483647)
        self.assertGreater(_i32_from_coord(1e12), 2000000000)
        self.assertGreaterEqual(_i32_from_coord(-1e12), -2147483648)
        self.assertLess(_i32_from_coord(-1e12), -2000000000)
        cv3 = WBCanvas(preset="paper", use_local_prefs=False)
        cv3.arc_arrow((0.0, 0.0), (100.0, 0.0), sagitta=0.0, name="flat_arc")
        raw3 = cv3.to_cdxml_text()
        xml3 = raw3[0] if isinstance(raw3, tuple) else raw3
        cdx3 = cdxml_text_to_cdx_bytes(xml3)
        self.assertTrue(cdx3.startswith(b"VjCD0100"))

        # 4. Steep interior branch_at bulge capping (`max_bulge`) prevents giant loops
        cv4 = WBCanvas(preset="paper", use_local_prefs=False)
        gh = cv4.cycle(["Cat", "Int-A", "Int-B"], radius=90.0, name="cyc")
        tgt = cv4.text("ShortCut", at=(10.0, 0.0), name="inner_tgt")
        br = cv4.branch_at(gh.arcs[0], t=0.5, to=tgt, direction="exit", max_bulge=0.35, strict_tangent=False)
        bx0, by0, bx1, by1 = br._item.bbox()
        self.assertLess(max(bx1 - bx0, by1 - by0), 220.0)

    def test_stage3_clipboard_payloads_and_windows_roundtrip(self) -> None:
        """Verify cross-platform CDX/PNG/DIB clipboard payload generation and live Windows clipboard round-trip."""
        cv = Canvas("paper", use_local_prefs=False)
        a = cv.add("c1ccccc1O", "phenol")
        b = cv.add("COc1ccccc1", "anisole", right_of=a)
        cv.arrow(a, b, above="MeI, K2CO3", name="rxn")

        payloads = build_clipboard_payloads(cv, include_png=True, width_px=1000)
        self.assertTrue(payloads["cdx_bytes"].startswith(b"VjCD0100"))
        self.assertTrue(payloads["png_bytes"].startswith(b"\x89PNG\r\n\x1a\n"))
        self.assertGreater(len(payloads["dib_bytes"]), 40)

        if os.name == "nt":
            res_cp = copy_to_clipboard(cv, include_png=True, width_px=800)
            self.assertTrue(res_cp["ok"], res_cp)
            self.assertIn("ChemDraw Interchange Format", res_cp["formats"])
            res_ps = read_cdx_from_clipboard()
            self.assertTrue(res_ps["ok"], res_ps)
            self.assertIn("<CDXML", res_ps["cdxml"])

    def test_stage3_human_coaching_studio_review_and_cold_start_learning_loop(self) -> None:
        """End-to-end human coaching loop:
        Agent draft -> Studio refine & pinpoint review note -> `_sight.png` & `cs inspect` visibility ->
        Agent edits & `cs review resolve --learn` -> Cold-start guide & prefs management.
        """
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            home_dir = td_p / "chemsmith_home"
            doc_p = td_p / "scheme.csmith.json"
            state_p = td_p / ".state.json"

            # 1. Agent builds initial draft via pure action stream
            res_init = run_action_script(
                f"""new slide
mol sm c1ccccc1O
mol fail COc1ccccc1 right_of=sm
arrow rxn1 sm fail above="MeI, K2CO3" below="ND"
export "{td_p / 'scheme'}" formats=json""",
                use_local_prefs=False,
            )
            self.assertTrue(res_init["ok"], res_init)
            self.assertTrue(doc_p.is_file())
            state_p.write_text(json.dumps({"doc": str(doc_p)}), encoding="utf-8")

            # 2. Human opens pure-canvas Studio server bound to temp CHEMSMITH_HOME
            srv, _st = create_studio_server(doc_p, host="127.0.0.1", port=0, home=home_dir)
            port = srv.server_address[1]
            base_url = f"http://127.0.0.1:{port}"
            t = threading.Thread(target=srv.serve_forever, daemon=True)
            t.start()
            try:
                # HTML page renders distraction-free Chinese chemist desktop UI with AI ghost cursor & red-pen mode
                with urllib.request.urlopen(f"{base_url}/", timeout=10) as resp:
                    html = resp.read().decode("utf-8")
                self.assertIn("红笔圈改", html)
                self.assertIn("aiCursor", html)

                # Lightweight live-sync version & AI ghost cursor step streaming endpoints
                ver0 = _http_json(f"{base_url}/api/version")
                self.assertTrue(ver0["ok"])
                self.assertEqual(ver0["ai_seq"], 0)
                cur_doc_dict = json.loads(doc_p.read_text(encoding="utf-8"))
                step_r = _http_json(
                    f"{base_url}/api/ai_step",
                    {"doc": cur_doc_dict, "label": "正在绘制供体分子", "target_bbox_bl": [0.0, 0.0, 4.0, 3.0]},
                )
                self.assertTrue(step_r["ok"])
                self.assertEqual(step_r["seq"], 1)
                evs = _http_json(f"{base_url}/api/events?since=0")
                self.assertEqual(len(evs["events"]), 1)
                self.assertEqual(evs["events"][0]["label"], "正在绘制供体分子")
                self.assertEqual(len(evs["events"][0]["cursor_px"]), 2)

                # Initial snapshot
                snap0 = _http_json(f"{base_url}/api/state")
                self.assertTrue(snap0["ok"])
                self.assertEqual(snap0["open_review_count"], 0)
                self.assertEqual(snap0["live_edit_count"], 0)

                # Human nudges `fail`, dims it gray, sets condition label to 17 pt -> live diff shows edits
                _http_json(f"{base_url}/api/move", {"target": "fail", "dx_bl": 0.6, "dy_bl": 0.0})
                _http_json(f"{base_url}/api/edit", {"target": "fail", "dim": True})
                snap1 = _http_json(f"{base_url}/api/edit", {"target": "rxn1", "size": 17.0})
                self.assertGreaterEqual(snap1["live_edit_count"], 2)
                self.assertTrue(any("fail" in e["summary"] for e in snap1["live_edits"]))

                # Human pins a region/object coaching note for Agent
                snap2 = _http_json(
                    f"{base_url}/api/notes/add",
                    {
                        "instruction": "把反应底部的 ND 改成红色，以后失败产物都置灰",
                        "target": "fail",
                        "category": "visual_hierarchy",
                        "scope": "local_lab_preference",
                        "learn": True,
                    },
                )
                self.assertEqual(snap2["open_review_count"], 1)
                self.assertEqual(snap2["added_note"]["id"], "n1")
                self.assertIn("cs inspect", snap2["handoff_prompt"])

                # Human records edit rationale & pins local rule into corpus/preferences
                fb_res = _http_json(
                    f"{base_url}/api/feedback",
                    {
                        "categories": ["visual_hierarchy", "legibility"],
                        "scope": "local_lab_preference",
                        "note": "组会图里失败结构统一置灰，短条件用 17pt 字号",
                        "promote": True,
                        "pin": True,
                    },
                )
                self.assertTrue(fb_res["ok"], fb_res)
                self.assertGreaterEqual(fb_res["recorded_count"], 1)
                self.assertGreaterEqual(len(fb_res["learned_prefs"]), 1)

                # Verify rule toggle and delete endpoints work cleanly
                first_pref_id = fb_res["learned_prefs"][0]["id"]
                t_res = _http_json(f"{base_url}/api/prefs/toggle", {"id": first_pref_id})
                self.assertTrue(t_res["ok"])
                t_res2 = _http_json(f"{base_url}/api/prefs/toggle", {"id": first_pref_id, "enabled": True})
                self.assertTrue(t_res2["enabled"])
            finally:
                srv.shutdown()
                srv.server_close()
                t.join(timeout=5)

            # 3. Agent inspects live doc -> sees open human review note & Sight Overlay projects it
            rc, out = _run_cli(["inspect", "--state", str(state_p)])
            self.assertEqual(rc, 0, out)
            ins = json.loads(out)
            self.assertEqual(ins["open_review_count"], 1)
            self.assertEqual(ins["open_review_notes"][0]["id"], "n1")
            self.assertTrue(Path(ins["sight_png"]).is_file())

            # 4. Agent lists & resolves note via `cs review` CLI
            rc, out = _run_cli(["review", "list", "--state", str(state_p)])
            self.assertEqual(rc, 0, out)
            self.assertEqual(json.loads(out)["count"], 1)

            rc, out = _run_cli(
                [
                    "review",
                    "resolve",
                    "n1",
                    "--state",
                    str(state_p),
                    "--reply",
                    "已按要求处理并记入长期画风",
                    "--learn",
                    "--home",
                    str(home_dir),
                ]
            )
            self.assertEqual(rc, 0, out)
            rv_res = json.loads(out)
            self.assertEqual(rv_res["note"]["status"], "resolved")

            rc, out = _run_cli(["review", "list", "--state", str(state_p)])
            self.assertEqual(json.loads(out)["count"], 0)

            # 5. Cold-start new Agent session automatically receives learned human coaching in guide
            guide_with_prefs = get_guide_text(include_local_prefs=True, home=home_dir)
            self.assertIn("Local Human Coaching & Learned Preferences", guide_with_prefs)
            self.assertIn("17pt", guide_with_prefs)

            # Base guide without local prefs still obeys <=40 lines strict budget
            self.assertLessEqual(len(get_guide_text(include_local_prefs=False).splitlines()), 40)

            # 6. `cs prefs add-note / list / delete` CLI management
            rc, out = _run_cli(
                [
                    "prefs",
                    "add-note",
                    "双催化循环用背靠背切线吻合弧",
                    "--category",
                    "group_house_style",
                    "--home",
                    str(home_dir),
                ]
            )
            self.assertEqual(rc, 0, out)
            rc, out = _run_cli(["prefs", "list", "--home", str(home_dir)])
            self.assertEqual(rc, 0, out)
            prefs_data = json.loads(out)["preferences"]
            target_gid = next(g["id"] for g in prefs_data["guidance"] if "背靠背" in g["note"])
            rc, out = _run_cli(["prefs", "delete", target_gid, "--home", str(home_dir)])
            self.assertEqual(rc, 0, out)
            self.assertTrue(json.loads(out)["ok"])

    def test_stage4_pro_build_script_dry_run_manifest(self) -> None:
        """Verify Pro binary packaging script dry-run succeeds and accounts for all core modules."""
        script_p = REPO_ROOT / "scripts" / "build_pro_dist.py"
        self.assertTrue(script_p.is_file())
        proc = subprocess.run(
            [sys.executable, "-X", "utf8", str(script_p), "--dry-run", "--json"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr or proc.stdout)
        data = json.loads(proc.stdout)
        self.assertTrue(data["ok"])
        self.assertEqual(data["missing_modules"], [])
        self.assertGreaterEqual(data["compiled_module_count"], 10)
        self.assertIn("live.py", data["compiled_modules"])
        self.assertIn("studio.py", data["compiled_modules"])
        self.assertIn("desktop_app.py", data["compiled_modules"])

    def test_stage5_native_qt_vector_canvas_chem_tools_and_ipc(self) -> None:
        """Verify lossless SVG projection, direct bond/atom/template/protect ops, and local desktop IPC."""
        from chemsmith.desktop_ipc import DesktopIPCServer, send_ipc_command
        from chemsmith.studio import StudioState

        ROOT = Path(__file__).resolve().parent.parent
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            doc_p = td_p / "native.csmith.json"
            home_p = td_p / "home"
            st = StudioState(doc_p, preset="slide", home=home_p)

            # 1. Stamp AI-shared templates directly onto the vector canvas
            snap1 = st.stamp_template("mol", "a-D-Glcp", (1.0, 2.0), protect="Bn", c1="OABz:wavy")
            self.assertIn("<svg", snap1["svg_text"])
            self.assertGreater(len(snap1["atoms"]), 10)
            self.assertGreater(len(snap1["bonds"]), 10)
            mol1_name = snap1["items"][0]["name"]

            # 2. Direct bond switching (e.g. click bond -> wavy / double)
            b0 = snap1["bonds"][0]
            snap2 = st.set_bond_style(mol1_name, b0["u"], b0["v"], "wavy")
            self.assertTrue(any(bd["display"] == "Wavy" for bd in snap2["bonds"]))

            # 3. Direct atom editing + one-click protecting group swap
            a0 = snap2["atoms"][0]
            snap3 = st.edit_atom(mol1_name, a0["node_id"], halo=True)
            self.assertIn("<svg", snap3["svg_text"])
            snap4 = st.protect_mol(mol1_name, "OAc")
            self.assertIn("OAc", snap4["svg_text"])

            # 4. Stamp second product & connect reaction arrow
            snap5 = st.stamp_template("mol", "c1ccccc1", (7.5, 2.0))
            mol2_name = [i["name"] for i in snap5["items"] if i["type"] == "mol"][-1]
            snap6 = st.connect_arrow(mol1_name, mol2_name, kind="rxn", above="Au(I) 5%", below="toluene")
            self.assertTrue(any(i["type"] == "arrow" for i in snap6["items"]))

            # 5. Render lossless SVG step frame for 60fps AI ghost cursor
            doc_dict = json.loads(doc_p.read_text(encoding="utf-8"))
            frame = StudioState.render_doc_to_svg_frame(doc_dict, label="正在绘制反应箭头", target_bbox_bl=[2.0, 1.0, 5.0, 3.0])
            self.assertTrue(frame["ok"])
            self.assertIn("<svg", frame["svg_text"])
            self.assertEqual(len(frame["cursor_pt"]), 2)

            # 6. Pure local IPC round-trip (zero HTTP)
            received: list[dict] = []
            srv = DesktopIPCServer(lambda m: (received.append(m), {"ok": True, "echo": m.get("cmd")})[1], home=home_p)
            srv.start(doc_p)
            try:
                old_flag = os.environ.pop("CHEMSMITH_NO_LIVE_PUSH", None)
                try:
                    resp = send_ipc_command("ping", home=home_p)
                    self.assertTrue(resp and resp.get("ok"))
                    self.assertEqual(resp.get("echo"), "ping")
                finally:
                    if old_flag is not None:
                        os.environ["CHEMSMITH_NO_LIVE_PUSH"] = old_flag
            finally:
                srv.stop()

    def test_stage6_commercial_parity_bond_growth_ring_fusion_and_neutral_guide(self) -> None:
        """Verify agent-human capability parity (peptide/HRMS), real atom bond-growth & ring-fusion, and zero guide bias."""
        from chemsmith.desktop_ipc import list_live_docs, register_live_doc
        from chemsmith.live import Mol as LiveMol
        from chemsmith.studio import StudioState

        # 1. Neutral zero-bias cold-start guide check
        guide = get_guide_text(include_local_prefs=False)
        self.assertLessEqual(len(guide.splitlines()), 40)
        for forbidden in ("Ph3PAuNTf2", "glycosylation", "a-D-Glcp", "left_fill", "badge=SET", "Top-journal"):
            self.assertNotIn(forbidden, guide)

        # 2. Agent CLI & kernel parity: 3-letter peptide full chemistry + 4-decimal HRMS
        pep_mol = LiveMol("Ala-Gly-Phe-Ser")
        pep_an = pep_mol._wb.analyze()
        self.assertTrue(pep_an["ok"], pep_an)
        self.assertEqual(pep_an["formula"], "C17H24N4O6")

        rc, out = _run_cli(["analyze", "CC(=O)Oc1ccccc1C(=O)O"])
        self.assertEqual(rc, 0, out)
        an_asp = json.loads(out)
        self.assertTrue(an_asp["ok"], an_asp)
        self.assertEqual(an_asp["formula"], "C9H8O4")
        self.assertAlmostEqual(an_asp["m_plus_na"], 203.0315, places=3)

        # 3. Real ChemDraw interactions on single truth: grow bond, switch order, fuse benzene, attach cyclopentane
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            doc_p = td_p / "workstation.csmith.json"
            home_p = td_p / "home"
            st = StudioState(doc_p, preset="acs", home=home_p)

            s1 = st.generate_from_input("c1ccccc1")
            mol_name = s1["items"][0]["name"]
            self.assertEqual(st.analyze_molecule(mol_name)["formula"], "C6H6")
            self.assertEqual(len(s1["atoms"]), 6)

            # Grow single bond -> toluene (C7H8), then extend to ethylbenzene (C8H10), then double -> styrene (C8H8) & triple -> phenylacetylene (C8H6)
            a0 = s1["atoms"][0]
            s2 = st.grow_bond_from_atom(mol_name, a0["node_id"], "single")
            self.assertEqual(len(s2["atoms"]), 7)
            self.assertEqual(len(s2["bonds"]), 7)
            self.assertEqual(st.analyze_molecule(mol_name)["formula"], "C7H8")

            tip_id = s2["bonds"][-1]["v"]
            s2b = st.grow_bond_from_atom(mol_name, tip_id, "single")
            self.assertEqual(st.analyze_molecule(mol_name)["formula"], "C8H10")
            new_bd = s2b["bonds"][-1]
            s3 = st.set_bond_style(mol_name, new_bd["u"], new_bd["v"], "double")
            self.assertEqual(st.analyze_molecule(mol_name)["formula"], "C8H8")
            s3b = st.set_bond_style(mol_name, new_bd["u"], new_bd["v"], "triple")
            self.assertEqual(st.analyze_molecule(mol_name)["formula"], "C8H6")

            # Undo back to benzene, then fuse a benzene ring onto an existing bond -> naphthalene (10 atoms, 11 bonds)
            for _ in range(4):
                st.undo()
            s_benz = st.svg_snapshot()
            b0 = s_benz["bonds"][0]
            s_naph = st.fuse_or_attach_ring(mol_name, "benzene", bond_uv=(b0["u"], b0["v"]))
            self.assertEqual(len(s_naph["atoms"]), 10)
            self.assertEqual(len(s_naph["bonds"]), 11)
            self.assertEqual(st.analyze_molecule(mol_name)["formula"], "C10H8")

            # Attach cyclopentane to an atom (+5 atoms, +6 bonds)
            s_cyc = st.fuse_or_attach_ring(mol_name, "cyclopentane", node_id=s_naph["atoms"][0]["node_id"])
            self.assertEqual(len(s_cyc["atoms"]), 15)
            self.assertEqual(len(s_cyc["bonds"]), 17)

            # Undo / redo, duplicate, preset switch, polymer bracket, and multi-session registry
            s_u = st.undo()
            self.assertEqual(len(s_u["items"]), 1)
            s_r = st.redo()
            self.assertEqual(len(s_r["atoms"]), 15)
            s_dup = st.duplicate_items([mol_name])
            self.assertEqual(len([i for i in s_dup["items"] if i["type"] == "mol"]), 2)
            s_pre = st.change_preset("slide")
            self.assertAlmostEqual(s_pre["caption_size_pt"], 17.0, places=1)
            s_pep = st.generate_from_input("Ala-Gly-Phe-Ser", mode="auto")
            self.assertGreaterEqual(len([i for i in s_pep["items"] if i["type"] == "mol"]), 3)
            exp_res = st.export_files()
            self.assertTrue(exp_res.get("ok"), exp_res)

            # Multi-session tracking
            register_live_doc(doc_p, workspace_label="实战工作区", source="AI 会话", home=home_p)
            docs = list_live_docs(home=home_p)
            self.assertTrue(any(Path(d["doc"]) == doc_p.resolve() for d in docs))

    def test_stage7_chemdraw_feel_valence_fixed_paper_and_screenshot_ref(self) -> None:
        """Verify zero-jump fixed paper, hover hotkey, drag-snap ring closure, live valence red-box, and screenshot-to-vector."""
        from chemsmith.studio import StudioState
        from chemsmith.vision_import import (
            build_agent_convert_prompt,
            extract_action_stream,
            load_vision_config,
            save_vision_config,
        )

        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            doc_p = td_p / "chemdraw_feel.csmith.json"
            home_p = td_p / "home"
            st = StudioState(doc_p, preset="paper", home=home_p)

            # 1. Steady fixed-origin paper: growing a bond must NOT shift existing atom screen coordinates
            s0 = st.generate_from_input("c1ccccc1")
            mol_name = s0["items"][0]["name"]
            a0_before = (s0["atoms"][0]["x"], s0["atoms"][0]["y"])
            s1 = st.grow_bond_from_atom(mol_name, s0["atoms"][0]["node_id"], "single", angle_deg=0.0)
            a0_after = (s1["atoms"][0]["x"], s1["atoms"][0]["y"])
            self.assertAlmostEqual(a0_before[0], a0_after[0], places=2)
            self.assertAlmostEqual(a0_before[1], a0_after[1], places=2)
            self.assertEqual(s1["valence_errors"], [])

            # 2. Live ChemDraw-style red-box valence error detection on 5-valent carbon
            new_bd = s1["bonds"][-1]
            s_bad = st.set_bond_style(mol_name, new_bd["u"], new_bd["v"], "double")
            self.assertGreaterEqual(len(s_bad["valence_errors"]), 1)
            self.assertIn("化合价异常", s_bad["valence_errors"][0]["message"])

            # Undo immediately clears valence error
            st.undo()
            s_clean = st.svg_snapshot()
            self.assertEqual(s_clean["valence_errors"], [])

            # 3. Hover hotkey instant atom/group swap (O, Cl, NHBoc, C)
            tip_id = s1["bonds"][-1]["v"]
            s_o = st.hotkey_atom(mol_name, tip_id, "O")
            self.assertEqual(st.analyze_molecule(mol_name)["formula"], "C6H6O")
            s_cl = st.hotkey_atom(mol_name, tip_id, "Cl")
            self.assertEqual(st.analyze_molecule(mol_name)["formula"], "C6H5Cl")
            s_c = st.hotkey_atom(mol_name, tip_id, "C")
            self.assertEqual(st.analyze_molecule(mol_name)["formula"], "C7H8")

            # 4. Drag-snap ring closure between two atoms
            s_ext = st.grow_bond_from_atom(mol_name, tip_id, "single", angle_deg=60.0)
            tip2 = s_ext["bonds"][-1]["v"]
            s_closed = st.connect_bond_between_atoms(mol_name, tip2, s_ext["atoms"][1]["node_id"], "single")
            self.assertEqual(len(s_closed["bonds"]), len(s_ext["bonds"]) + 1)

            # 5. Marquee multi-item atomic translate
            s_two = st.generate_from_input("CCO")
            all_names = [i["name"] for i in s_two["items"]]
            x_before = [i["bbox_pt"][0] for i in s_two["items"]]
            s_moved = st.move_items(all_names, 1.0, 0.5)
            x_after = [i["bbox_pt"][0] for i in s_moved["items"]]
            for xb, xa in zip(x_before, x_after):
                self.assertGreater(xa, xb + 15.0)

            # 6. Screenshot-to-vector reference image round-trip (visible in inspect, excluded from exported CDXML)
            dummy_png = b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR\x00\x00\x00\x01\x00\x00\x00\x01\x08\x02\x00\x00\x00\x90wS\xde\x00\x00\x00\x0cIDATx\x9cc\xf8\xff\xff?\x00\x05\xfe\x02\xfeA\xe2&\x05\x00\x00\x00\x00IEND\xaeB`\x82"
            ref_p = st.save_reference_image_bytes(dummy_png, stem="rxn_shot")
            self.assertTrue(ref_p.is_file())
            s_ref = st.set_reference_image(ref_p, opacity=0.40, visible=True)
            self.assertEqual(Path(s_ref["reference_image"]["path"]), ref_p)
            exp = st.export_files()
            self.assertTrue(exp.get("ok"), exp)
            self.assertNotIn("rxn_shot", Path(exp["cdxml"]).read_text(encoding="utf-8"))

            prompt = build_agent_convert_prompt(ref_p, doc_p)
            self.assertIn(str(ref_p), prompt)
            self.assertIn("cs do -", prompt)
            cleaned = extract_action_stream("Here you go:\n```text\nnew paper\nmol a c1ccccc1\n```\nDone.")
            self.assertEqual(cleaned, "new paper\nmol a c1ccccc1")
            save_vision_config(api_base="https://example.invalid/v1", api_key="sk-test", model="gpt-4o", home=home_p)
            cfg = load_vision_config(home=home_p)
            self.assertEqual(cfg["api_key"], "sk-test")
            self.assertEqual(cfg["model"], "gpt-4o")

    def test_stage8_zero_glue_assistant_slot_and_inbox(self) -> None:
        """Verify zero-glue universal assistant slot (app/url/command) and global offline inbox CLI/API."""
        from chemsmith.assistant_hub import (
            build_inbox_handoff_prompt,
            launch_assistant_for_task,
            load_assistant_slot,
        )

        with tempfile.TemporaryDirectory() as td:
            home_p = Path(td) / "home"
            doc_p = Path(td) / "fig.csmith.json"
            img_p = Path(td) / "shot.png"
            img_p.write_bytes(b"PNG")

            # 1. Self-registered local command slot (zero vendor glue)
            rc, out = _run_cli(
                [
                    "assistant",
                    "set",
                    "--name",
                    "MyCLI",
                    "--cmd",
                    'my-agent run "{prompt}" --doc "{doc}"',
                    "--home",
                    str(home_p),
                ]
            )
            self.assertEqual(rc, 0, out)
            slot = load_assistant_slot(home=home_p)
            self.assertEqual(slot["mode"], "command")
            self.assertEqual(slot["name"], "MyCLI")

            disp = launch_assistant_for_task("draw ligand", doc_path=doc_p, image_path=img_p, home=home_p, dry_run=True)
            self.assertTrue(disp["ok"], disp)
            self.assertIn("draw ligand", disp["rendered_command"])
            self.assertIn(str(doc_p.resolve()), disp["rendered_command"])

            # 2. Global offline inbox add -> list -> handoff prompt -> done -> delete
            rc, out = _run_cli(
                [
                    "inbox",
                    "add",
                    "画出 XPhos 配体结构",
                    "--kind",
                    "screenshot",
                    "--doc",
                    str(doc_p),
                    "--image",
                    str(img_p),
                    "--home",
                    str(home_p),
                ]
            )
            self.assertEqual(rc, 0, out)
            tid = json.loads(out)["task"]["id"]

            rc, out = _run_cli(["inbox", "list", "--home", str(home_p)])
            self.assertEqual(rc, 0, out)
            self.assertEqual(json.loads(out)["count"], 1)

            handoff = build_inbox_handoff_prompt(home=home_p)
            self.assertIn(tid, handoff)
            self.assertIn(str(img_p.resolve()), handoff)

            rc, out = _run_cli(["inbox", "done", tid, "--reply", "已画好", "--home", str(home_p)])
            self.assertEqual(rc, 0, out)
            self.assertEqual(json.loads(out)["task"]["status"], "done")

            rc, out = _run_cli(["inbox", "list", "--home", str(home_p)])
            self.assertEqual(json.loads(out)["count"], 0)

            rc, out = _run_cli(["assistant", "clear", "--home", str(home_p)])
            self.assertEqual(rc, 0, out)
            self.assertEqual(load_assistant_slot(home=home_p)["mode"], "")

            # 3. Self-contained AI-guided onboarding script & dismissal state
            from chemsmith.assistant_hub import is_onboarding_dismissed, mark_onboarding_dismissed

            rc, out = _run_cli(["onboard"])
            self.assertEqual(rc, 0, out)
            self.assertIn("cs guide", out)
            self.assertIn("cs studio --bg", out)
            self.assertIn("cs inbox", out)
            self.assertFalse(is_onboarding_dismissed(home=home_p))
            mark_onboarding_dismissed(True, home=home_p)
            self.assertTrue(is_onboarding_dismissed(home=home_p))

        guide = get_guide_text(include_local_prefs=False)
        self.assertLessEqual(len(guide.splitlines()), 40)
        self.assertIn("cs inbox", guide)
        self.assertIn("cs assistant", guide)

    def test_stage9_template_safe_clean_structure(self) -> None:
        """Verify template-aware Clean Up: fixes distorted 2D bonds, preserves 4C1 sugar chair & 3D cage, and upgrades flat pyranose."""
        import math
        from chemsmith.live import Mol as LiveMol
        from chemsmith.studio import StudioState

        # 1. Distorted ordinary organic molecule (benzoic acid): Clean restores uniform 1.0 BL bond lengths
        m_org = LiveMol("O=C(O)c1ccccc1")
        bl = float(m_org._wb.bond_length)
        nids = list(m_org._wb._nodes.keys())
        m_org._wb._nodes[nids[0]]["x"] += 2.3 * bl
        m_org._wb._nodes[nids[1]]["y"] -= 1.8 * bl
        res_org = m_org._wb.clean_structure(preserve_templates=True)
        self.assertTrue(res_org["ok"])
        self.assertTrue(res_org["changed"])
        self.assertEqual(res_org["preserved_templates"], [])
        for bd in m_org._wb._bonds:
            nu = m_org._wb._nodes[bd["b"]]
            nv = m_org._wb._nodes[bd["e"]]
            d = math.hypot(nv["x"] - nu["x"], nv["y"] - nu["y"])
            self.assertGreater(d, 0.80 * bl)
            self.assertLess(d, 1.25 * bl)

        # 2. 4C1 pyranose sugar chair with distorted peripheral substituent:
        #    Clean preserves exact 4C1 chair ring coordinates (0.00 pt drift) while cleaning distorted side chain!
        m_sug = LiveMol("a-D-Glcp", protect="Bn", c1="OMe:alpha")
        ring_ids = [m_sug._wb._role_ids[k] for k in ("C1", "C2", "C3", "C4", "C5", "O5")]
        ring_before = {nid: (m_sug._wb._nodes[nid]["x"], m_sug._wb._nodes[nid]["y"]) for nid in ring_ids}
        # Grow a severely stretched/skewed 2-bond side chain off C1 or an exterior atom
        ext_id = m_sug._wb.grow_bond(ring_ids[0], style="single", angle_deg=15.0)
        ext_id2 = m_sug._wb.grow_bond(ext_id, style="single", angle_deg=18.0)
        m_sug._wb._nodes[ext_id2]["x"] += 3.2 * bl
        m_sug._wb._nodes[ext_id2]["y"] -= 2.4 * bl
        res_sug = m_sug._wb.clean_structure(preserve_templates=True)
        self.assertTrue(res_sug["ok"])
        self.assertTrue(any("糖环" in t or "椅式" in t for t in res_sug["preserved_templates"]), res_sug)
        for nid, (bx, by) in ring_before.items():
            ax, ay = m_sug._wb._nodes[nid]["x"], m_sug._wb._nodes[nid]["y"]
            self.assertLess(math.hypot(ax - bx, ay - by), 0.01, f"Chair ring atom {nid} drifted!")
        # Distorted tail bond length should now be normalized near 1.0 BL
        d_tail = math.hypot(
            m_sug._wb._nodes[ext_id2]["x"] - m_sug._wb._nodes[ext_id]["x"],
            m_sug._wb._nodes[ext_id2]["y"] - m_sug._wb._nodes[ext_id]["y"],
        )
        self.assertLess(d_tail, 1.35 * bl)

        # 3. 3D adamantane cage: Clean locks cage core with zero flattening
        m_cage = LiveMol("adamantane")
        cage_before = {nid: (nd["x"], nd["y"]) for nid, nd in m_cage._wb._nodes.items()}
        res_cage = m_cage._wb.clean_structure(preserve_templates=True)
        self.assertTrue(res_cage["ok"])
        self.assertTrue(res_cage["preserved_templates"], res_cage)
        for nid, (bx, by) in cage_before.items():
            ax, ay = m_cage._wb._nodes[nid]["x"], m_cage._wb._nodes[nid]["y"]
            self.assertLess(math.hypot(ax - bx, ay - by), 0.01)

        # 4. Flattened pyranose ring upgraded via enforce_chair=True + StudioState round-trip with undo
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            doc_p = td_p / "clean_demo.csmith.json"
            st = StudioState(doc_p, preset="paper", home=td_p / "home")
            # Build a plain flat tetrahydropyran ring
            snap = st.stamp_template("mol", "C1CCOCC1", (2.0, 2.0))
            mn = snap["items"][0]["name"]
            cleaned = st.clean_structure([mn], preserve_templates=True, enforce_chair=True)
            self.assertTrue(cleaned["ok"])
            self.assertTrue(any("4C1" in t for t in cleaned["preserved_templates"]), cleaned)
            self.assertTrue(cleaned["can_undo"])

            # 5. Dual-route input: deterministic SMILES renders locally; natural language seamlessly hands off to AI inbox
            r_local = st.generate_or_handoff_ai("CC(=O)Oc1ccccc1C(=O)O")
            self.assertEqual(r_local.get("route"), "local")
            r_nl = st.generate_or_handoff_ai("画出 (S)-布洛芬并标出手性中心")
            self.assertEqual(r_nl.get("route"), "ai_handoff")
            self.assertIn("布洛芬", r_nl.get("prompt", ""))
            self.assertIn(str(doc_p.resolve()), r_nl.get("prompt", ""))

            # 6. Dedicated image/vector/CDX exports (300 DPI white PNG, 600 DPI transparent RGBA PNG, JPG, SVG, CDX)
            from PIL import Image

            r_png = st.export_single_file("png", td_p / "out_white.png", dpi=300, transparent=False)
            self.assertTrue(r_png["ok"] and Path(r_png["path"]).is_file())
            r_tpng = st.export_single_file("png", td_p / "out_trans.png", dpi=600, transparent=True)
            self.assertTrue(r_tpng["ok"] and Path(r_tpng["path"]).is_file())
            with Image.open(r_tpng["path"]) as im_t:
                self.assertEqual(im_t.mode, "RGBA")
                self.assertEqual(im_t.getpixel((0, 0))[3], 0)
            r_jpg = st.export_single_file("jpg", td_p / "out.jpg", dpi=300)
            self.assertTrue(r_jpg["ok"] and Path(r_jpg["path"]).is_file())
            r_svg = st.export_single_file("svg", td_p / "out.svg")
            self.assertTrue(r_svg["ok"] and "<svg" in Path(r_svg["path"]).read_text(encoding="utf-8"))
            r_cd = st.prepare_chemdraw_open()
            self.assertTrue(r_cd["ok"] and Path(r_cd["path"]).read_bytes().startswith(b"VjCD0100"))

    def test_stage10_standalone_shell_hub_and_mcp_app(self) -> None:
        """Verify standalone engine + thin host shell architecture: shell_hub heartbeat/outbox, MCP App UI & RPC, app-rpc CLI, and dual thin shells."""
        from chemsmith.mcp_server import dispatch_tool
        from chemsmith.shell_hub import (
            ack_shell_message,
            enqueue_shell_message,
            get_preferred_dispatch_shell,
            get_shell_message,
            list_active_shells,
            poll_shell_messages,
            register_or_heartbeat_shell,
            unregister_shell,
        )
        from chemsmith.studio import StudioState

        ROOT = Path(__file__).resolve().parent.parent
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            home_p = td_p / "home"
            doc_p = td_p / "shell_demo.csmith.json"
            st = StudioState(doc_p, preset="paper", home=home_p)
            st.generate_from_input("c1ccccc1O")

            # 1. shell_hub: capability priority (chat.sendMessage wins over view-only global shell) + zero-switch outbox round-trip
            register_or_heartbeat_shell(
                "agy_global_1",
                "Antigravity",
                host_id="antigravity",
                session_label="画板视图",
                capabilities=["ui.sidePane"],
                home=home_p,
            )
            register_or_heartbeat_shell(
                "agy_pane_2",
                "Antigravity",
                host_id="antigravity",
                session_label="当前会话",
                capabilities=["ui.sidePane", "chat.sendMessage", "chat.attachContext"],
                home=home_p,
            )
            self.assertEqual(len(list_active_shells(home=home_p)), 2)
            pref = get_preferred_dispatch_shell(home=home_p)
            self.assertIsNotNone(pref)
            self.assertEqual(pref["shell_id"], "agy_pane_2")

            msg = enqueue_shell_message(
                "把酚羟基改成甲氧基",
                doc_path=doc_p,
                target_shell_id="agy_pane_2",
                home=home_p,
            )
            # Global shell without matching id sees nothing; active pane shell receives message
            self.assertEqual(poll_shell_messages("agy_global_1", home=home_p), [])
            polled = poll_shell_messages("agy_pane_2", home=home_p)
            self.assertEqual(len(polled), 1)
            self.assertEqual(polled[0]["id"], msg["id"])
            ack_shell_message(msg["id"], shell_id="agy_pane_2", status="delivered", home=home_p)
            confirmed = get_shell_message(msg["id"], home=home_p)
            self.assertIsNotNone(confirmed)
            self.assertEqual(confirmed["status"], "delivered")
            self.assertEqual(poll_shell_messages("agy_pane_2", home=home_p), [])

            # Clean unregister drops live shell immediately (no stale green status)
            self.assertTrue(unregister_shell("agy_pane_2", home=home_p))
            self.assertTrue(unregister_shell("agy_global_1", home=home_p))
            self.assertIsNone(get_preferred_dispatch_shell(home=home_p))

            # 2. MCP App synchronous tools: chem_canvas + chem_app_rpc (add_note, poll heartbeat+outbox, ack, clean, export, unregister)
            c_res = dispatch_tool("chem_canvas", {"doc": str(doc_p), "home": str(home_p)})
            self.assertTrue(c_res.get("ok"), c_res)
            self.assertIn("<svg", c_res.get("svg_text", ""))
            self.assertEqual(c_res.get("item_count"), 1)

            rn = dispatch_tool(
                "chem_app_rpc",
                {
                    "action": "add_note",
                    "doc": str(doc_p),
                    "home": str(home_p),
                    "instruction": "把苯环水平居中",
                    "bbox_bl": [0.0, 0.0, 2.0, 2.0],
                },
            )
            self.assertTrue(rn.get("ok"), rn)
            self.assertEqual(rn.get("open_review_count"), 1)
            note_id = rn["review_notes"][0]["id"]

            m2 = enqueue_shell_message("请按红笔居中", doc_path=doc_p, target_shell_id="dsh_live_1", home=home_p)
            poll_res = dispatch_tool(
                "chem_app_rpc",
                {
                    "action": "poll",
                    "shell_id": "dsh_live_1",
                    "host_name": "DeepSeek Harness",
                    "host_id": "dsh",
                    "capabilities": ["ui.sidePane", "chat.sendMessage"],
                    "doc": str(doc_p),
                    "last_mtime_ns": 0,
                    "home": str(home_p),
                },
            )
            self.assertTrue(poll_res.get("ok"), poll_res)
            self.assertTrue(poll_res.get("changed"))
            self.assertEqual(len(poll_res.get("outbox") or []), 1)
            self.assertEqual(poll_res["outbox"][0]["id"], m2["id"])

            dispatch_tool(
                "chem_app_rpc",
                {"action": "ack_outbox", "shell_id": "dsh_live_1", "msg_id": m2["id"], "status": "delivered", "home": str(home_p)},
            )
            self.assertEqual(get_shell_message(m2["id"], home=home_p)["status"], "delivered")

            cl_res = dispatch_tool("chem_app_rpc", {"action": "clean", "doc": str(doc_p), "home": str(home_p)})
            self.assertTrue(cl_res.get("ok"), cl_res)
            ex_res = dispatch_tool("chem_app_rpc", {"action": "export", "doc": str(doc_p), "home": str(home_p)})
            self.assertTrue(ex_res.get("ok"), ex_res)
            rs_res = dispatch_tool(
                "chem_app_rpc",
                {"action": "resolve_note", "doc": str(doc_p), "note_id": note_id, "home": str(home_p)},
            )
            self.assertEqual(rs_res.get("open_review_count"), 0)
            dispatch_tool("chem_app_rpc", {"action": "unregister_shell", "shell_id": "dsh_live_1", "home": str(home_p)})
            self.assertEqual(list_active_shells(home=home_p), [])

            # 3. Black-box CLI `cs app-rpc` stdin bridge (consumed by DSH & third-party thin shells)
            env = os.environ.copy()
            env["PYTHONPATH"] = str(ROOT / "src")
            env["PYTHONUTF8"] = "1"
            rpc_proc = subprocess.run(
                [sys.executable, "-X", "utf8", "-m", "chemsmith", "app-rpc"],
                input=json.dumps({"action": "snapshot", "doc": str(doc_p), "home": str(home_p)}),
                capture_output=True,
                text=True,
                encoding="utf-8",
                env=env,
                timeout=20,
                check=False,
            )
            self.assertEqual(rpc_proc.returncode, 0, rpc_proc.stderr)
            rpc_out = json.loads(rpc_proc.stdout)
            self.assertTrue(rpc_out.get("ok"), rpc_out)
            self.assertIn("<svg", rpc_out.get("svg_text", ""))

            # 4. Live MCP stdio JSON-RPC resource + UI metadata verification
            mcp_proc = subprocess.Popen(
                [sys.executable, "-X", "utf8", "-m", "chemsmith", "mcp"],
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                encoding="utf-8",
                env=env,
            )
            try:
                def _rpc(obj: dict) -> dict:
                    assert mcp_proc.stdin is not None and mcp_proc.stdout is not None
                    mcp_proc.stdin.write(json.dumps(obj) + "\n")
                    mcp_proc.stdin.flush()
                    while True:
                        ln = mcp_proc.stdout.readline().strip()
                        if not ln:
                            continue
                        d = json.loads(ln)
                        if d.get("id") == obj.get("id"):
                            return d

                r_init = _rpc(
                    {
                        "jsonrpc": "2.0",
                        "id": 1,
                        "method": "initialize",
                        "params": {"protocolVersion": "2024-11-05", "capabilities": {}, "clientInfo": {"name": "t", "version": "1"}},
                    }
                )
                assert mcp_proc.stdin is not None
                mcp_proc.stdin.write(json.dumps({"jsonrpc": "2.0", "method": "notifications/initialized"}) + "\n")
                mcp_proc.stdin.flush()
                r_tools = _rpc({"jsonrpc": "2.0", "id": 2, "method": "tools/list", "params": {}})
                r_res = _rpc({"jsonrpc": "2.0", "id": 3, "method": "resources/list", "params": {}})
                r_read = _rpc({"jsonrpc": "2.0", "id": 4, "method": "resources/read", "params": {"uri": "ui://chemsmith/canvas.html"}})
                mcp_proc.stdin.close()
                mcp_proc.wait(timeout=10)
            finally:
                if mcp_proc.poll() is None:
                    mcp_proc.kill()
                for st_io in (mcp_proc.stdin, mcp_proc.stdout, mcp_proc.stderr):
                    if st_io is not None:
                        try:
                            st_io.close()
                        except OSError:
                            pass

            self.assertIn("resources", r_init["result"]["capabilities"])
            tools_by_name = {t["name"]: t for t in r_tools["result"]["tools"]}
            self.assertEqual(tools_by_name["chem_canvas"]["_meta"]["ui"]["resourceUri"], "ui://chemsmith/canvas.html")
            eps = tools_by_name["chem_canvas"]["_meta"]["com.google.antigravity/ui"]["entrypoints"]
            self.assertEqual({e["type"] for e in eps}, {"aux_pane", "global"})
            self.assertEqual(tools_by_name["chem_app_rpc"]["_meta"]["ui"]["visibility"], ["app"])

            res_list = r_res["result"]["resources"]
            self.assertEqual(len(res_list), 1)
            self.assertEqual(res_list[0]["uri"], "ui://chemsmith/canvas.html")
            self.assertEqual(res_list[0]["mimeType"], "text/html;profile=mcp-app")

            rc_item = r_read["result"]["contents"][0]
            self.assertEqual(rc_item["mimeType"], "text/html;profile=mcp-app")
            self.assertIn("ChemSmith", rc_item["text"])
            self.assertLess(len(rc_item["text"].encode("utf-8")), 1024 * 1024)

        # 5. Dual thin shells + Adapter Kit + Pro compiled module manifest check
        for rel in (
            "shells/antigravity/plugin.json",
            "shells/antigravity/mcp_config.json",
            "shells/antigravity/assets/logo.svg",
            "shells/antigravity/skills/chemsmith/SKILL.md",
            "shells/dsh/package.json",
            "shells/dsh/index.js",
            "shells/dsh/client/index.js",
            "shells/ADAPTER_KIT.md",
            "src/chemsmith/assets/mcp_app_canvas.html",
        ):
            self.assertTrue((ROOT / rel).is_file(), f"Missing thin-shell deliverable: {rel}")

        dist_audit = subprocess.run(
            [sys.executable, "-X", "utf8", str(ROOT / "scripts" / "build_pro_dist.py"), "--dry-run", "--json"],
            capture_output=True,
            text=True,
            encoding="utf-8",
            timeout=20,
            check=False,
        )
        self.assertEqual(dist_audit.returncode, 0, dist_audit.stderr)
        audit_payload = json.loads(dist_audit.stdout)
        self.assertTrue(audit_payload.get("ok"), audit_payload)
        self.assertIn("shell_hub.py", audit_payload.get("compiled_modules") or [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
