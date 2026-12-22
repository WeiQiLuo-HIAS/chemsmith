"""ChemSmith Pro v0.8.8 Verification Suite:
Catalytic Cycle, Pericyclic Arrows, Reaction Balance Audit, Patent Query Atom/Bond,
Advanced Copolymer Brackets, Electrochemistry CV/GCD Curves & Thermodynamic Square Cycles.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

os.environ["CHEMSMITH_DISABLE_IPC"] = "1"
os.environ["QT_QPA_PLATFORM"] = "offscreen"

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from chemsmith.catalytic_and_pericyclic import add_pericyclic_arrows, build_catalytic_cycle
from chemsmith.core_dispatch import SUPPORTED_GESTURE_OPS, dispatch_core_gesture
from chemsmith.discover import discover_capabilities
from chemsmith.electrochem_and_thermo import add_cv_curve, add_gcd_curve, add_thermo_cycle
from chemsmith.live import Canvas as LiveCanvas, Mol as LiveMol, get_guide_text, run_action_script
from chemsmith.query_and_polymer import add_copolymer_brackets, set_query_atom, set_query_bond
from chemsmith.reaction_audit import audit_reaction_balance
from chemsmith.workbench.canvas import Canvas
from chemsmith.workbench.mol import Mol


class TestV088CatalyticQueryElectrochem(unittest.TestCase):
    def test_01_catalytic_cycle_and_pericyclic_arrows(self) -> None:
        wb = Canvas(preset="paper")
        res_cyc = build_catalytic_cycle(
            wb,
            [
                "Pd(0)L_{n}",
                {"label": "Ar-Pd-Br", "smiles": "Brc1ccccc1"},
                "Ar-Pd(II)-R",
            ],
            steps=[
                {"label": "OA", "in": "Ar-Br"},
                {"label": "TM", "in": "R-B(OH)_{2}", "out": "Br-B(OH)_{2}"},
                {"label": "RE", "out": "Ar-R"},
            ],
            title="Suzuki Catalytic Cycle",
            center_label="Pd cat.",
            name="suzuki_cyc",
        )
        self.assertTrue(res_cyc["ok"])
        self.assertEqual(res_cyc["node_count"], 3)
        self.assertEqual(len(res_cyc["nodes"]), 3)

        # Pericyclic concerted closed-loop arrows on a 6-membered ring (cyclohexene)
        wb2 = Canvas(preset="paper")
        wb2.place(Mol.stamp("C1=CCCCC1"), at=(0.0, 0.0), name="ring6")
        res_peri = add_pericyclic_arrows(wb2, "ring6", ring_id="R1", clockwise=True)
        self.assertTrue(res_peri["ok"])
        self.assertGreaterEqual(res_peri["arrow_count"], 3)

        # Render both to SVG to ensure zero renderer failures
        with tempfile.TemporaryDirectory() as td:
            res1 = LiveCanvas(_wb=wb).export(Path(td) / "cyc", formats=("svg",))
            res2 = LiveCanvas(_wb=wb2).export(Path(td) / "peri", formats=("svg",))
            self.assertGreater(Path(res1["svg"]).stat().st_size, 500)
            self.assertGreater(Path(res2["svg"]).stat().st_size, 300)

    def test_02_reaction_balance_audit_and_byproduct_inference(self) -> None:
        # Case A: Esterification (Benzoic acid + EtOH -> Ethyl benzoate, byproduct H2O)
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("O=C(O)c1ccccc1"), at=(0.0, 0.0), name="acid")
        h_etoh = wb.place(Mol.stamp("CCO"), at=(140.0, 0.0), name="etoh")
        h_ester = wb.place(Mol.stamp("CCOC(=O)c1ccccc1"), at=(340.0, 0.0), name="ester")
        wb.arrow(h_etoh, h_ester, above="H2SO4", name="arr1")
        rep = audit_reaction_balance(wb)
        self.assertTrue(rep["ok"])
        self.assertFalse(rep["balanced"])
        self.assertIn("H2O", rep["inferred_byproducts"])
        self.assertGreater(rep["atom_economy_pct"], 80.0)
        self.assertLess(rep["atom_economy_pct"], 95.0)

        # Case B: Suzuki coupling (PhBr + PhB(OH)2 -> Ph-Ph, byproduct B(OH)2Br)
        wb2 = Canvas(preset="paper")
        wb2.place(Mol.stamp("Brc1ccccc1"), at=(0.0, 0.0), name="arbr")
        h_bor = wb2.place(Mol.stamp("OB(O)c1ccccc1"), at=(140.0, 0.0), name="boronic")
        h_biph = wb2.place(Mol.stamp("c1ccc(-c2ccccc2)cc1"), at=(340.0, 0.0), name="biph")
        wb2.arrow(h_bor, h_biph, above="Pd", name="arr2")
        rep2 = audit_reaction_balance(wb2)
        self.assertTrue(rep2["ok"])
        self.assertIn("B(OH)2Br", rep2["inferred_byproducts"])

        # Case C: Strictly balanced Diels-Alder cycloaddition (100% AE)
        wb3 = Canvas(preset="paper")
        wb3.place(Mol.stamp("C=CC=C"), at=(0.0, 0.0), name="diene")
        h_ene = wb3.place(Mol.stamp("C=C"), at=(130.0, 0.0), name="ene")
        h_prod = wb3.place(Mol.stamp("C1=CCCCC1"), at=(320.0, 0.0), name="prod")
        wb3.arrow(h_ene, h_prod, name="arr3")
        rep3 = audit_reaction_balance(wb3)
        self.assertTrue(rep3["ok"])
        self.assertTrue(rep3["balanced"])
        self.assertAlmostEqual(rep3["atom_economy_pct"], 100.0, places=1)

    def test_03_query_atoms_bonds_and_copolymer_brackets(self) -> None:
        wb = Canvas(preset="paper")
        h = wb.place(Mol.stamp("Cc1ccccc1"), at=(0.0, 0.0), name="core")
        mol = h._item.mol
        first_bond = mol._bonds[0]
        b_ref = [str(first_bond["b"]), str(first_bond["e"])]

        qa = set_query_atom(wb, "core", 1, "Het")
        self.assertTrue(qa["ok"])
        self.assertEqual(qa["query_atom"], "Het")
        self.assertEqual(mol._nodes[qa["node_id"]].get("query_atom"), "Het")

        qa2 = set_query_atom(wb, "core", 2, "R1")
        self.assertEqual(qa2["label"], "R^{1}")

        qb = set_query_bond(wb, "core", b_ref, "single_or_double")
        self.assertTrue(qb["ok"])
        self.assertEqual(qb["query_bond"], "single_or_double")
        self.assertEqual(qb["badge"], "S/D")
        self.assertEqual(first_bond.get("query_bond"), "single_or_double")

        # Test all copolymer styles including dual-monomer block & graft with end groups
        wb.place(Mol.stamp("CCCCCC"), at=(0.0, 7.0), name="poly1")
        wb.place(Mol.stamp("CCOCC"), at=(8.0, 7.0), name="poly2")
        for st in ("homopolymer", "block", "random", "alternating", "graft", "crosslinked"):
            r_cp = add_copolymer_brackets(
                wb,
                "poly1",
                style=st,
                repeat_a="m",
                repeat_b="n",
                second_mol="poly2" if st == "block" else None,
                head="H" if st == "homopolymer" else None,
                tail="OH" if st == "homopolymer" else None,
            )
            self.assertTrue(r_cp["ok"])
            self.assertEqual(r_cp["style"], st)

        with tempfile.TemporaryDirectory() as td:
            res_svg = LiveCanvas(_wb=wb).export(Path(td) / "qp", formats=("svg",))
            self.assertGreater(Path(res_svg["svg"]).stat().st_size, 800)

    def test_04_electrochem_cv_gcd_and_thermo_cycle(self) -> None:
        wb = Canvas(preset="paper")
        r_cv = add_cv_curve(wb, e_ox=0.52, e_red=0.44, reversible=True, title="Ferrocene CV", at_bl=(0.0, 0.0))
        self.assertTrue(r_cv["ok"])
        self.assertAlmostEqual(r_cv["e_half"], 0.48, places=3)
        self.assertAlmostEqual(r_cv["delta_ep_mV"], 80.0, places=1)

        r_cv_irrev = add_cv_curve(wb, e_ox=0.65, reversible=False, target=r_cv["name"], side="right")
        self.assertTrue(r_cv_irrev["ok"])
        self.assertIsNone(r_cv_irrev["e_half"])

        r_gcd = add_gcd_curve(wb, charge_plateau=3.85, discharge_plateau=3.60, capacity_max=190.0, coulombic_eff=99.1, target=r_cv["name"], side="bottom", title="NCM811 0.5C")
        self.assertTrue(r_gcd["ok"])
        self.assertAlmostEqual(r_gcd["overpotential_mV"], 250.0, places=1)
        self.assertAlmostEqual(r_gcd["coulombic_eff_pct"], 99.1, places=1)

        r_tc = add_thermo_cycle(
            wb,
            {"label": "PhOH", "smiles": "Oc1ccccc1"},
            "PhO^{-} + H^{+}",
            "PhOH^{.+}",
            "PhO^{.}",
            top_label="pK_{a}",
            left_label="E^{\\circ}_{1}",
            right_label="E^{\\circ}_{2}",
            bottom_label="pK_{a}'",
            diag_label="BDE = 88 kcal/mol",
            title="PCET Square Scheme",
            at_bl=(16.0, 8.0),
        )
        self.assertTrue(r_tc["ok"])
        self.assertTrue(r_tc["has_diagonal"])
        self.assertEqual(len(r_tc["corners"]), 4)

        with tempfile.TemporaryDirectory() as td:
            res_svg = LiveCanvas(_wb=wb).export(Path(td) / "ec_thermo", formats=("svg",))
            self.assertGreater(Path(res_svg["svg"]).stat().st_size, 1500)

    def test_05_dispatch_discover_cs_do_budgets_and_manifest(self) -> None:
        for op in (
            "catalytic_cycle",
            "pericyclic_arrows",
            "audit_reaction",
            "query_atom",
            "query_bond",
            "copolymer_brackets",
            "cv_curve",
            "gcd_curve",
            "thermo_cycle",
        ):
            self.assertIn(op, SUPPORTED_GESTURE_OPS)

        # Self-describing zero-manual discovery (Chinese + English)
        for q, expected in (
            ("催化循环", "catalytic_cycle"),
            ("周环 弯箭", "pericyclic_arrows"),
            ("原子经济性 守恒", "audit_reaction"),
            ("专利 查询原子", "query_atom"),
            ("查询键", "query_bond"),
            ("嵌段 共聚物", "copolymer_brackets"),
            ("循环伏安 CV", "cv_curve"),
            ("电池 充放电 GCD", "gcd_curve"),
            ("热力学 方框循环 PCET", "thermo_cycle"),
        ):
            d = discover_capabilities(q)
            ops = [m["op"] for m in d.get("matches") or []]
            self.assertIn(expected, ops, f"Query {q!r} missed {expected!r}; got {ops}")

        # End-to-end `dispatch_core_gesture` + `cs do` action script
        with tempfile.TemporaryDirectory() as td:
            doc_p = Path(td) / "v088_e2e.csmith.json"
            r_script = run_action_script(
                """
new paper
mol m1 C1=CCCCC1 at=0,0
pericyclic m1 ring=R1
qatom m1 1 Het
qbond m1 1-2 single_or_double
copolymer m1 style=graft repeat_a=m repeat_b=n
catcycle cyc1 nodes="Pd(0)|Ar-Pd-Br|Ar-Pd-R" steps="OA|TM|RE" at=14,0
cvcurve cv1 e_ox=0.50 e_red=0.42 title="CV" at=0,10
gcdcurve gcd1 charge=3.85 discharge=3.65 capacity=185 title="GCD" at=10,10
thermocycle tc1 tl="AH" tr="A-" bl="AH.+" br="A." top="pKa" left="E1" right="E2" bottom="pKa'" diag="BDE" at=22,10
""",
                doc_path=doc_p,
                use_local_prefs=False,
            )
            self.assertTrue(r_script["ok"])
            self.assertGreaterEqual(r_script["actions_run"], 9)

            # Verify dispatch_core_gesture works on live doc
            g_res = dispatch_core_gesture(
                {"op": "cv_curve", "e_ox": 0.60, "e_red": 0.50, "at_bl": [0, 20]},
                doc_path=doc_p,
            )
            self.assertTrue(g_res["ok"])

        # Strict Agent-first API budget checks
        mol_pub = [m for m in dir(LiveMol) if not m.startswith("_")]
        cv_pub = [m for m in dir(LiveCanvas) if not m.startswith("_")]
        self.assertLessEqual(len(mol_pub), 10, f"LiveMol public methods exceeded 10: {mol_pub}")
        self.assertLessEqual(len(cv_pub), 14, f"LiveCanvas public methods exceeded 14: {cv_pub}")
        self.assertLessEqual(len(get_guide_text().splitlines()), 38)

        # Verify Pro binary distribution manifest includes all 48 compiled modules
        proc = subprocess.run(
            [sys.executable, "-X", "utf8", str(REPO_ROOT / "scripts" / "build_pro_dist.py"), "--dry-run", "--json"],
            capture_output=True,
            text=True,
            check=True,
        )
        manifest = json.loads(proc.stdout)
        self.assertTrue(manifest["ok"])
        self.assertEqual(manifest["missing_modules"], [])
        self.assertGreaterEqual(manifest["compiled_module_count"], 48)
        for mod in (
            "catalytic_and_pericyclic.py",
            "reaction_audit.py",
            "query_and_polymer.py",
            "electrochem_and_thermo.py",
        ):
            self.assertIn(mod, manifest["compiled_modules"])


if __name__ == "__main__":
    unittest.main()
