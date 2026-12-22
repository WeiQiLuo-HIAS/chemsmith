"""Comprehensive unit and black-box regression suite for the developer bug report fixes."""

from __future__ import annotations

import copy
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import tomllib
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest import mock

from PIL import Image
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from chemsmith import draw_from_ir, preview_file, verify_file
from chemsmith.canvas.vector_doc import cdxml_to_vector_doc
from chemsmith.core.ir import AtomIR, BondIR, ChemIR, DisplayIntent, ir_from_smiles, verify_ir
from chemsmith.core.sugar_truth import compile_sugar_spec
from chemsmith.gates.geometry_gate import run_geometry_gate
from chemsmith.gates.identity_gate import run_identity_gate
from chemsmith.io.cdxml_reader import read_cdxml_molecules
from chemsmith.layout import assemble_scene
from chemsmith.mcp_server import dispatch_tool, selftest as mcp_selftest
from chemsmith.recipe import render_recipe
from chemsmith.render.external import run_external_cdx

HELPER_PATH = ROOT / "scripts" / "dsh_install_helper.py"


def _load_helper_module():
    spec = importlib.util.spec_from_file_location("dsh_install_helper", str(HELPER_PATH))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _subprocess_env() -> dict[str, str]:
    env = os.environ.copy()
    cur_pp = env.get("PYTHONPATH", "")
    src_s = str(SRC_DIR)
    if src_s not in cur_pp.split(os.pathsep):
        env["PYTHONPATH"] = f"{src_s}{os.pathsep}{cur_pp}" if cur_pp else src_s
    return env


class TestDeveloperBugReportRegressions(unittest.TestCase):
    # ------------------------------------------------------------------
    # P0-1: mcp pin & live stdio JSON-RPC selftest
    # ------------------------------------------------------------------
    def test_p0_1_mcp_pin_and_live_stdio_selftest(self) -> None:
        pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
        opt_deps = pyproject["project"]["optional-dependencies"]
        self.assertIn("mcp>=1.0.0,<2.0.0", opt_deps["mcp"])
        self.assertIn("mcp>=1.0.0,<2.0.0", opt_deps["all"])

        helper = _load_helper_module()
        self.assertIn("mcp>=1.0.0,<2.0.0", helper._DEPENDENCY_SPECS)

        st = mcp_selftest()
        self.assertTrue(st.get("ok"), st)
        self.assertTrue(st.get("mcp_ok"), st)
        self.assertEqual(
            set(st.get("mcp_tools") or []),
            {
                "chem_draw",
                "draw_workbench",
                "chem_verify",
                "chem_read",
                "chem_catalog",
                "chem_stoich",
                "chem_inventory",
                "normalize_cdxml",
                "chem_canvas",
                "chem_app_rpc",
            },
        )

        # Black-box CLI invocation: python -X utf8 -m chemsmith mcp --selftest
        proc = subprocess.run(
            [sys.executable, "-X", "utf8", "-m", "chemsmith", "mcp", "--selftest"],
            capture_output=True,
            text=True,
            encoding="utf-8",
            env=_subprocess_env(),
            timeout=30,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertTrue(payload.get("ok"), payload)
        self.assertTrue(payload.get("mcp_ok"), payload)

        # Black-box live JSON-RPC stdio initialize + tools/list + tools/call
        init_msg = {
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {
                "protocolVersion": "2024-11-05",
                "capabilities": {},
                "clientInfo": {"name": "regression-test", "version": "1.0"},
            },
        }
        initialized_msg = {"jsonrpc": "2.0", "method": "notifications/initialized"}
        list_msg = {"jsonrpc": "2.0", "id": 2, "method": "tools/list", "params": {}}
        call_msg = {
            "jsonrpc": "2.0",
            "id": 3,
            "method": "tools/call",
            "params": {"name": "chem_catalog", "arguments": {"section": "styles"}},
        }

        def _read_until_id(proc: subprocess.Popen[str], target_id: int) -> dict:
            assert proc.stdout is not None
            while True:
                line = proc.stdout.readline()
                if line == "":
                    return {}
                line_s = line.strip()
                if not line_s:
                    continue
                obj = json.loads(line_s)
                if isinstance(obj, dict) and obj.get("id") == target_id:
                    return obj

        rpc_proc = subprocess.Popen(
            [sys.executable, "-X", "utf8", "-m", "chemsmith", "mcp"],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            bufsize=1,
            env=_subprocess_env(),
        )
        timer = threading.Timer(15.0, rpc_proc.kill)
        timer.start()
        resps: dict[int, dict] = {}
        rpc_stderr = ""
        try:
            assert rpc_proc.stdin is not None
            assert rpc_proc.stderr is not None

            rpc_proc.stdin.write(json.dumps(init_msg) + "\n")
            rpc_proc.stdin.flush()
            resps[1] = _read_until_id(rpc_proc, 1)

            rpc_proc.stdin.write(json.dumps(initialized_msg) + "\n")
            rpc_proc.stdin.write(json.dumps(list_msg) + "\n")
            rpc_proc.stdin.flush()
            resps[2] = _read_until_id(rpc_proc, 2)

            rpc_proc.stdin.write(json.dumps(call_msg) + "\n")
            rpc_proc.stdin.flush()
            resps[3] = _read_until_id(rpc_proc, 3)

            rpc_proc.stdin.close()
            try:
                rpc_proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                rpc_proc.kill()
                rpc_proc.wait()
            rpc_stderr = rpc_proc.stderr.read()
        finally:
            timer.cancel()
            for stream in (rpc_proc.stdin, rpc_proc.stdout, rpc_proc.stderr):
                if stream is not None:
                    try:
                        stream.close()
                    except OSError:
                        pass

        self.assertEqual(rpc_proc.returncode, 0, rpc_stderr)
        self.assertIn("result", resps.get(1, {}), resps)
        self.assertIn("result", resps.get(2, {}), resps)
        tool_names = {t["name"] for t in resps[2]["result"]["tools"]}
        self.assertEqual(
            tool_names,
            {
                "chem_draw",
                "draw_workbench",
                "chem_verify",
                "chem_read",
                "chem_catalog",
                "chem_stoich",
                "chem_inventory",
                "normalize_cdxml",
                "chem_canvas",
                "chem_app_rpc",
            },
        )
        self.assertIn("result", resps.get(3, {}), resps)
        call_payload = json.loads(resps[3]["result"]["content"][0]["text"])
        self.assertTrue(call_payload.get("ok"), call_payload)
        self.assertIn("standard_acs", call_payload.get("styles", {}))

    # ------------------------------------------------------------------
    # P0-2: Gate 1 bond-order & radical spin tamper detection
    # ------------------------------------------------------------------
    def test_p0_2_gate1_catches_bond_order_and_radical_spin_tampers(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)

            # Cl[Pd]Cl: tamper bond Order="1" -> "2" must fail Gate 1
            ir_pd = ir_from_smiles("Cl[Pd]Cl", prefix="pd")
            res_pd = draw_from_ir(ir_pd, tdp / "pd.cdxml", emit_svg=False, emit_png=False)
            self.assertTrue(res_pd["ok"], res_pd)

            root_pd = ET.fromstring((tdp / "pd.cdxml").read_text(encoding="utf-8"))
            bonds_pd = list(root_pd.iter("b"))
            self.assertGreaterEqual(len(bonds_pd), 1)
            bonds_pd[0].attrib["Order"] = "2"
            tampered_pd = tdp / "pd_tamper.cdxml"
            tampered_pd.write_text(ET.tostring(root_pd, encoding="unicode"), encoding="utf-8")
            g1_pd = run_identity_gate(tampered_pd, ir_pd)
            self.assertFalse(g1_pd["ok"], f"Tampered Cl[Pd]Cl unexpectedly passed Gate 1: {g1_pd}")

            # [CH2]: tamper Radical="Triplet" -> "Singlet" must fail Gate 1
            ir_ch2 = ir_from_smiles("[CH2]", prefix="ch2")
            res_ch2 = draw_from_ir(ir_ch2, tdp / "ch2.cdxml", emit_svg=False, emit_png=False)
            self.assertTrue(res_ch2["ok"], res_ch2)
            ch2_txt = (tdp / "ch2.cdxml").read_text(encoding="utf-8")
            self.assertIn('Radical="Triplet"', ch2_txt)
            tampered_ch2 = tdp / "ch2_tamper.cdxml"
            tampered_ch2.write_text(
                ch2_txt.replace('Radical="Triplet"', 'Radical="Singlet"'),
                encoding="utf-8",
            )
            g1_ch2 = run_identity_gate(tampered_ch2, ir_ch2)
            self.assertFalse(g1_ch2["ok"], f"Tampered [CH2] unexpectedly passed Gate 1: {g1_ch2}")

    # ------------------------------------------------------------------
    # P1-01, P1-02, P1-04, P2-01, P2-02: Installers & DSH patch safety
    # ------------------------------------------------------------------
    def test_p1_01_02_04_p2_01_02_installers_and_dsh_helper(self) -> None:
        install_sh = (ROOT / "install.sh").read_text(encoding="utf-8")
        self.assertIn("print(sys.executable)\" | tr -d '\\r'", install_sh)
        self.assertIn("resolve-profiles --dsh-home \"$DSH_HOME_VAL\" | tr -d '\\r'", install_sh)

        uninstall_ps1 = (ROOT / "uninstall.ps1").read_text(encoding="utf-8")
        self.assertIn('WindowsApps', uninstall_ps1)
        self.assertIn('exit 1', uninstall_ps1)

        # Black-box uninstall.ps1 test: when unregister fails, uninstall.ps1 must exit 1 and preserve files
        ps_exe = shutil.which("powershell") or shutil.which("pwsh")
        if ps_exe is not None:
            with tempfile.TemporaryDirectory() as td:
                dsh_home = Path(td)
                prof_patch = dsh_home / "profiles" / "default" / "cordis.patch.yml"
                prof_patch.parent.mkdir(parents=True, exist_ok=True)
                prof_patch.write_text("- id: chemsmith\n", encoding="utf-8")

                install_root = dsh_home / "chemsmith"
                install_root.mkdir(parents=True, exist_ok=True)
                # Failing helper forces unregister exit code 1 when a real python is present
                (install_root / "dsh_install_helper.py").write_text(
                    "import sys\nsys.exit(1)\n",
                    encoding="utf-8",
                )
                skill_dir = dsh_home / "skills" / "chemsmith"
                skill_dir.mkdir(parents=True, exist_ok=True)
                (skill_dir / "SKILL.md").write_text("keep", encoding="utf-8")

                proc_un = subprocess.run(
                    [ps_exe, "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", str(ROOT / "uninstall.ps1"), "-DshHome", str(dsh_home)],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(proc_un.returncode, 1, proc_un.stdout + proc_un.stderr)
                self.assertTrue((skill_dir / "SKILL.md").is_file(), "uninstall.ps1 deleted skills after unregister failure")
                self.assertTrue(prof_patch.is_file(), "cordis.patch.yml should remain untouched on abort")

        helper = _load_helper_module()
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            # P1-04: Detect existing `- id: chemsmith` as SKIPPED_EXISTING without modifying file
            custom_patch = tdp / "custom_cordis.patch.yml"
            custom_text = "- insert:\n    - id: chemsmith\n      name: custom-user-entry\n"
            custom_patch.write_text(custom_text, encoding="utf-8")
            res_reg = helper.register_patch(custom_patch, Path(sys.executable))
            self.assertTrue(res_reg.startswith("SKIPPED_EXISTING:"), res_reg)
            self.assertEqual(custom_patch.read_text(encoding="utf-8"), custom_text)

            # P1-04: Preserve `#` comments in comment-only cordis.patch.yml on unregister
            comment_patch = tdp / "comment_cordis.patch.yml"
            comment_patch.write_text("# User comment line 1\n# Keep me\n", encoding="utf-8")
            reg_status = helper.register_patch(comment_patch, Path(sys.executable))
            self.assertTrue(reg_status.startswith("REGISTERED:"), reg_status)
            unreg_status = helper.unregister_patch(comment_patch)
            self.assertTrue(unreg_status.startswith("UNREGISTERED:"), unreg_status)
            after_txt = comment_patch.read_text(encoding="utf-8")
            self.assertIn("# User comment line 1", after_txt)
            self.assertIn("# Keep me", after_txt)
            self.assertTrue(after_txt.endswith("[]\n"), repr(after_txt))

        # P2-01: Failure guidance mentions VPN, proxy, and PIP_INDEX_URL
        helper_src = HELPER_PATH.read_text(encoding="utf-8")
        install_ps1 = (ROOT / "install.ps1").read_text(encoding="utf-8")
        self.assertIn("VPN", helper_src)
        self.assertIn("proxy", helper_src.lower())
        self.assertIn("PIP_INDEX_URL", helper_src)
        self.assertIn("VPN", install_ps1)
        self.assertIn("PIP_INDEX_URL", install_ps1)

        # Verify actual stderr from pip_install when all mirrors fail
        with mock.patch.object(helper, "_rank_mirrors", return_value=list(helper._MIRRORS)):
            with mock.patch.object(helper.subprocess, "run", return_value=mock.MagicMock(returncode=1)):
                import io
                import contextlib
                out_buf = io.StringIO()
                err_buf = io.StringIO()
                with contextlib.redirect_stdout(out_buf), contextlib.redirect_stderr(err_buf):
                    rc = helper.pip_install(Path(sys.executable), ROOT, wall_timeout=10)
                self.assertEqual(rc, 1)
                err_txt = err_buf.getvalue()
                self.assertIn("VPN", err_txt)
                self.assertIn("PIP_INDEX_URL", err_txt)

        # P2-02: dsh-bundle/cordis.patch.yml uses quote-aware arg parsing
        bundle_yml = (ROOT / "dsh-bundle" / "cordis.patch.yml").read_text(encoding="utf-8")
        self.assertIn(r'(?:[^\s"' + "'" + r']+|"[^"]*"|' + "'[^']*')+", bundle_yml)
        self.assertIn("replace(/^[\"']|[\"']$/g, '')", bundle_yml)

    # ------------------------------------------------------------------
    # P1-06, P1-07, P1-08: Sugar linkages, bare UDP auto_fold=False, (1R)/(1S)
    # ------------------------------------------------------------------
    def test_p1_06_07_08_sugar_linkages_udp_and_phenylethoxy_stereo(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)

            # P1-06a: Hexofuranose C6 linkage (D-Glcf & D-Manf; D-Galf not in SUGAR_TRUTH_TABLE) builds C13H24O11 cleanly
            for fur_name in ("beta-D-Glcf", "beta-D-Manf"):
                ir_fur_c6 = compile_sugar_spec({
                    "residues": {
                        "a": {"sugar": "alpha-D-Glcp"},
                        "b": {"sugar": fur_name, "subs": {"C1": "OMe"}},
                    },
                    "linkages": [{"from": "a.C1", "to": "b.C6"}],
                })
                self.assertEqual(ir_fur_c6.identity.get("formula"), "C13H24O11")
                self.assertTrue(verify_ir(ir_fur_c6)["ok"])

            # P1-06b: D-Glcp C3+C4 dual-branch trisaccharide passes Gate 1 + Gate 2
            ir_dual = compile_sugar_spec({
                "residues": {
                    "a": {"sugar": "alpha-D-Glcp"},
                    "b": {"sugar": "alpha-D-Glcp"},
                    "c": {"sugar": "beta-D-Glcp", "subs": {"C1": "OMe"}},
                },
                "linkages": [
                    {"from": "a.C1", "to": "c.C3"},
                    {"from": "b.C1", "to": "c.C4"},
                ],
            })
            res_dual = draw_from_ir(ir_dual, tdp / "glcp_dual_34.cdxml", emit_svg=False, emit_png=False)
            self.assertTrue(res_dual["ok"], res_dual)
            self.assertTrue(res_dual["gate1"][0]["ok"], res_dual["gate1"])
            self.assertTrue(res_dual["gate2"]["ok"], res_dual["gate2"])

            # P1-07: Bare UDP on beta-D-Glcp with auto_fold=False passes Gate 1 + Gate 2
            ir_udp = compile_sugar_spec({"sugar": "beta-D-Glcp", "subs": {"C1": "UDP"}})
            res_udp = draw_from_ir(
                ir_udp,
                tdp / "beta_glcp_udp_nofold.cdxml",
                intent={"abbreviate": {"auto_fold": False}},
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res_udp["ok"], res_udp)
            self.assertTrue(res_udp["gate1"][0]["ok"], res_udp["gate1"])
            self.assertTrue(res_udp["gate2"]["ok"], res_udp["gate2"])

            # P1-08: (1R) vs (1S)-1-phenylethoxy on beta-D-Glcp preserve distinct, exact InChIKeys
            ir_1r = compile_sugar_spec({"sugar": "beta-D-Glcp", "subs": {"C1": "[*]O[C@H](C)c1ccccc1"}})
            ir_1s = compile_sugar_spec({"sugar": "beta-D-Glcp", "subs": {"C1": "[*]O[C@@H](C)c1ccccc1"}})
            self.assertEqual(ir_1r.identity.get("inchikey"), "FVJSVPNFQKQHOB-GFVQMNEGSA-N")
            self.assertEqual(ir_1s.identity.get("inchikey"), "FVJSVPNFQKQHOB-VWJSEBMVSA-N")
            self.assertNotEqual(ir_1r.identity["inchikey"], ir_1s.identity["inchikey"])
            res_1r = draw_from_ir(ir_1r, tdp / "pe_1r.cdxml", emit_svg=False, emit_png=False)
            res_1s = draw_from_ir(ir_1s, tdp / "pe_1s.cdxml", emit_svg=False, emit_png=False)
            self.assertTrue(res_1r["ok"], res_1r)
            self.assertTrue(res_1s["ok"], res_1s)

    # ------------------------------------------------------------------
    # P1-11, P1-14: Exact H counts on CDXML roundtrip & water dimer hbond
    # ------------------------------------------------------------------
    def test_p1_11_and_p1_14_explicit_h_roundtrip_and_water_dimer_hbond(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)

            expected_specs = [
                ("[Mg]", 0, "FYYHWMGAXLPEAU-UHFFFAOYSA-N"),
                ("[Bi]", 0, "JCXGWMGPZLAOME-UHFFFAOYSA-N"),
                ("[CH2]", 2, "HZVOZRGWRWCICA-UHFFFAOYSA-N"),
                ("C[C]C", 6, "IPZJQDSFZGZEOY-UHFFFAOYSA-N"),
                ("[BH4-]", 4, "CROBTXVXNQNKKO-UHFFFAOYSA-N"),
            ]
            for idx, (smi, exp_total_h, exp_ik) in enumerate(expected_specs):
                ir = ir_from_smiles(smi, prefix=f"h{idx}")
                cdxml_p = tdp / f"h_{idx}.cdxml"
                res = draw_from_ir(ir, cdxml_p, emit_svg=False, emit_png=False)
                self.assertTrue(res["ok"], f"{smi} failed: {res}")
                mols = read_cdxml_molecules(cdxml_p)["molecules"]
                self.assertEqual(len(mols), 1)
                self.assertEqual(mols[0].get("inchikey"), exp_ik)
                rmol = Chem.MolFromSmiles(mols[0]["smiles"])
                self.assertIsNotNone(rmol)
                total_h = sum(a.GetTotalNumHs() for a in rmol.GetAtoms())
                self.assertEqual(total_h, exp_total_h, f"{smi} H-count mismatch: {mols[0]}")

            # P1-14: water dimer hbond writes Order="hydrogen" and reads back as O.O (not peroxide OO)
            ir_dimer = ChemIR(
                atoms=[AtomIR("o1", "O", explicit_h=2), AtomIR("o2", "O", explicit_h=2)],
                bonds=[BondIR("hb1", "o1", "o2", kind="hbond", order=0.0)],
            )
            dimer_p = tdp / "water_dimer.cdxml"
            res_dimer = draw_from_ir(ir_dimer, dimer_p, emit_svg=False, emit_png=False)
            self.assertTrue(res_dimer["ok"], res_dimer)
            dimer_xml = dimer_p.read_text(encoding="utf-8")
            self.assertIn('Order="hydrogen"', dimer_xml)
            mols_dimer = read_cdxml_molecules(dimer_p)["molecules"]
            self.assertEqual(len(mols_dimer), 1)
            self.assertEqual(mols_dimer[0].get("smiles"), "O.O")
            self.assertNotEqual(mols_dimer[0].get("smiles"), "OO")

    # ------------------------------------------------------------------
    # P1-18: row without children & 0-molecule row ValueError
    # ------------------------------------------------------------------
    def test_p1_18_row_without_children_and_empty_row_error(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            ir1 = ir_from_smiles("CCO", prefix="a")
            ir2 = ir_from_smiles("c1ccccc1", prefix="b")
            cdxml_p = tdp / "row_no_children.cdxml"
            res = draw_from_ir(
                [ir1, ir2],
                cdxml_p,
                intent={"scene": {"kind": "row", "titles": ["Ethanol", "Benzene"]}},
                emit_svg=True,
                emit_png=False,
            )
            self.assertTrue(res["ok"], res)
            svg_txt = Path(res["svg"]).read_text(encoding="utf-8")
            self.assertIn("Ethanol", svg_txt)
            self.assertIn("Benzene", svg_txt)

            with self.assertRaises(ValueError):
                assemble_scene([], DisplayIntent.from_dict({"scene": {"kind": "row"}}))

    # ------------------------------------------------------------------
    # P1-20: Multi-<page> CDXML Gate 2, reader, and vertical stacking
    # ------------------------------------------------------------------
    def test_p1_20_multipage_cdxml_gate2_reader_and_vector_doc(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            ir1 = ir_from_smiles("CCO", prefix="p1")
            ir2 = ir_from_smiles("c1ccccc1", prefix="p2")
            sp_path = tdp / "single_page.cdxml"
            res = draw_from_ir([ir1, ir2], sp_path, intent={"scene": {"kind": "row"}}, emit_svg=False, emit_png=False)
            self.assertTrue(res["ok"], res)

            root = ET.fromstring(sp_path.read_text(encoding="utf-8"))
            page1 = root.find("page")
            self.assertIsNotNone(page1)
            page2 = copy.deepcopy(page1)
            page2.attrib["id"] = "99999"
            root.append(page2)

            mp_path = tdp / "multi_page.cdxml"
            mp_path.write_text(ET.tostring(root, encoding="unicode"), encoding="utf-8")

            g2_mp = run_geometry_gate(mp_path)
            self.assertTrue(g2_mp["ok"], g2_mp)

            mols_mp = read_cdxml_molecules(mp_path)["molecules"]
            self.assertEqual(len(mols_mp), 4)

            vdoc_sp = cdxml_to_vector_doc(sp_path)
            vdoc_mp = cdxml_to_vector_doc(mp_path)
            self.assertGreater(vdoc_mp.height, vdoc_sp.height * 1.8)
            self.assertEqual(len(vdoc_mp.items), len(vdoc_sp.items) * 2)

            # Inject a raw Unicode Greek error on page 2 -> Gate 2 catches it independently
            bad_root = copy.deepcopy(root)
            pages = bad_root.findall("page")
            bad_t = ET.SubElement(pages[1], "t", {"id": "88888", "Z": "999", "p": "50 50"})
            bad_s = ET.SubElement(bad_t, "s", {"font": "3", "size": "14"})
            bad_s.text = "\u03b1"
            bad_mp = tdp / "bad_multi_page.cdxml"
            bad_mp.write_text(ET.tostring(bad_root, encoding="unicode"), encoding="utf-8")
            g2_bad = run_geometry_gate(bad_mp)
            self.assertFalse(g2_bad["ok"])

    # ------------------------------------------------------------------
    # P1-21: run_external_cdx external_output_missing on exit 0 no-file
    # ------------------------------------------------------------------
    def test_p1_21_run_external_cdx_missing_output_on_exit_zero(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            src = tdp / "in.cdxml"
            src.write_text("<CDXML/>", encoding="utf-8")
            dst = tdp / "out.cdx"
            noop_cmd = f'"{sys.executable}" -c "import sys; sys.exit(0)"'
            with mock.patch.dict(os.environ, {"CHEMSMITH_CDX_CMD": noop_cmd}):
                res = run_external_cdx(src, dst)
            self.assertFalse(res["ok"])
            self.assertEqual(res.get("reason"), "external_output_missing")
            self.assertEqual(res.get("returncode"), 0)

    # ------------------------------------------------------------------
    # P1-22 & P1-23: Examples 05 & 07 Gate 1 + Gate 2 + rendered outputs
    # ------------------------------------------------------------------
    def test_p1_22_and_p1_23_examples_05_and_07(self) -> None:
        ex05 = ROOT / "examples" / "05_three_line_scope_balls.cdxml"
        ver05 = verify_file(ex05, expected_inchikey="ZQPVHVKWCGZNDW-LSTMQEDQSA-N")
        self.assertTrue(ver05["ok"], ver05)
        self.assertTrue(ver05["gate1"]["ok"], ver05["gate1"])
        self.assertTrue(ver05["gate2"]["ok"], ver05["gate2"])
        mols05 = read_cdxml_molecules(ex05)["molecules"]
        self.assertIn("ZQPVHVKWCGZNDW-LSTMQEDQSA-N", [m.get("inchikey") for m in mols05])

        ex07 = ROOT / "examples" / "07_condition_table.cdxml"
        ver07 = verify_file(
            ex07,
            expected_smiles=(
                "O[C@H]1[C@H](O)[C@@H](CO)O[C@@H](Oc2ccccc2)[C@@H]1O."
                "CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"
            ),
        )
        self.assertTrue(ver07["ok"], ver07)
        self.assertTrue(ver07["gate1"]["ok"], ver07["gate1"])
        self.assertTrue(ver07["gate2"]["ok"], ver07["gate2"])

        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            prev = preview_file(ex07, out_svg=tdp / "07.svg", out_png=tdp / "07.png")
            self.assertTrue(prev["ok"], prev)
            svg_txt = Path(prev["svg"]).read_text(encoding="utf-8")
            for token in ("TfOH (10 mol%)", "TMSOTf (5 mol%)", "Au(I)/AgOTf (2 mol%)", "No catalyst", "62", "78", "94", "&gt;20 : 1", "0"):
                self.assertIn(token, svg_txt, f"Missing table row token {token!r} in rendered SVG")
            with Image.open(prev["png"]) as im:
                self.assertGreater(im.width, 300)
                self.assertGreater(im.height, 200)

        # Also verify committed example SVG & PNG exist and match table rows
        ex07_svg = (ROOT / "examples" / "07_condition_table.svg").read_text(encoding="utf-8")
        for token in ("TfOH (10 mol%)", "TMSOTf (5 mol%)", "Au(I)/AgOTf (2 mol%)", "No catalyst", "62", "78", "94", "0"):
            self.assertIn(token, ex07_svg)
        with Image.open(ROOT / "examples" / "07_condition_table.png") as im07:
            self.assertGreater(im07.width, 300)
            self.assertGreater(im07.height, 200)

    # ------------------------------------------------------------------
    # P2-04 & P2-08: bad.pdf guard & verify_file multi-molecule details
    # ------------------------------------------------------------------
    def test_p2_04_and_p2_08_bad_pdf_and_multimol_verify(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            bad_pdf = tdp / "bad.pdf"
            res_bad = draw_from_ir(ir_from_smiles("CCO"), bad_pdf)
            self.assertFalse(res_bad["ok"])
            self.assertFalse(bad_pdf.exists())

            multi_cdxml = tdp / "multi.cdxml"
            res_m = draw_from_ir(
                [ir_from_smiles("CCO", prefix="a"), ir_from_smiles("c1ccccc1", prefix="b")],
                multi_cdxml,
                intent={"scene": {"kind": "row"}},
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res_m["ok"], res_m)

            # Single-SMILES mismatch attaches page_molecule_count, per_molecule_matches, and scope_note
            ver_bad = verify_file(multi_cdxml, expected_smiles="CC(=O)O")
            self.assertFalse(ver_bad["ok"])
            self.assertEqual(ver_bad["page_molecule_count"], 2)
            self.assertEqual(len(ver_bad["per_molecule_matches"]), 2)
            self.assertTrue(ver_bad["scope_note"])
            self.assertEqual(ver_bad["gate1"]["page_molecule_count"], 2)
            self.assertEqual(len(ver_bad["gate1"]["per_molecule_matches"]), 2)
            self.assertTrue(ver_bad["gate1"]["scope_note"])

            # Multi-component A.B passes verify_file
            ver_ok = verify_file(multi_cdxml, expected_smiles="CCO.c1ccccc1")
            self.assertTrue(ver_ok["ok"], ver_ok)

    # ------------------------------------------------------------------
    # Bucket 2: MCP dispatch_tool guards, CJK title rendering, strict schema
    # ------------------------------------------------------------------
    def test_bucket2_mcp_guards_cjk_title_and_strict_schema_guidance(self) -> None:
        res_empty_draw = dispatch_tool("chem_draw", {})
        self.assertFalse(res_empty_draw["ok"])
        self.assertIn("error", res_empty_draw)

        res_empty_verify = dispatch_tool("chem_verify", {})
        self.assertFalse(res_empty_verify["ok"])
        self.assertIn("error", res_empty_verify)

        res_unknown_param = dispatch_tool("chem_draw", {"bogus_param": 123})
        self.assertFalse(res_unknown_param["ok"])
        self.assertIn("Allowed parameters", res_unknown_param["error"])

        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            asp_cdxml = tdp / "aspirin.cdxml"
            res_asp = dispatch_tool(
                "chem_draw",
                {
                    "smiles": "CC(=O)Oc1ccccc1C(=O)O",
                    "title": "阿司匹林",
                    "out_cdxml": str(asp_cdxml),
                },
            )
            self.assertTrue(res_asp["ok"], res_asp)
            self.assertIn("阿司匹林", asp_cdxml.read_text(encoding="utf-8"))
            self.assertIn("阿司匹林", Path(res_asp["svg"]).read_text(encoding="utf-8"))

            with self.assertRaises(ValueError) as cm_label:
                DisplayIntent.from_dict({"scene": {"kind": "reaction", "arrows": [{"label": "x"}]}})
            self.assertIn("reagent", str(cm_label.exception))
            self.assertIn("condition", str(cm_label.exception))

            with self.assertRaises(ValueError) as cm_yield:
                DisplayIntent.from_dict({"scene": {"kind": "reaction", "arrows": [{"yield": "90%"}]}})
            self.assertIn("reagent", str(cm_yield.exception))
            self.assertIn("scene.subtitles", str(cm_yield.exception))

            with self.assertRaises(ValueError) as cm_title:
                DisplayIntent.from_dict({"title": "x"})
            self.assertIn("scene.titles", str(cm_title.exception))

            with self.assertRaises(ValueError) as cm_recipe:
                render_recipe({"smiles": "CCO", "output": str(tdp / "r.cdxml"), "unknown_key": 1})
            self.assertIn("Allowed fields", str(cm_recipe.exception))


if __name__ == "__main__":
    unittest.main(verbosity=2)
