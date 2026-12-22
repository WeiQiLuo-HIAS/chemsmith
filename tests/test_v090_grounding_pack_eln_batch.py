"""ChemSmith Pro v0.9.0 Verification Suite:
Deterministic Chemistry Grounding Engine (Anti-Hallucination Brain for Weak Models),
Lab Team Pack (`.csmith-pack`), ELN Reverse Bridge & CDX Roundtrip / Batch Audit Pipeline.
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

from chemsmith.cdx_stress_and_batch import batch_layout_and_audit, verify_cdx_roundtrip
from chemsmith.chem_grounding import ground_canvas_knowledge
from chemsmith.chem_polish import list_custom_nicknames, register_custom_nickname
from chemsmith.core_dispatch import SUPPORTED_GESTURE_OPS, dispatch_core_gesture
from chemsmith.discover import discover_capabilities
from chemsmith.eln_bridge import build_eln_record
from chemsmith.live import Canvas as LiveCanvas, Mol as LiveMol, get_guide_text
from chemsmith.team_pack import export_team_pack, import_team_pack
from chemsmith.workbench.canvas import Canvas
from chemsmith.workbench.mol import Mol


class TestV090GroundingPackELNBatch(unittest.TestCase):
    def test_01_deterministic_grounding_anti_hallucination_brain(self) -> None:
        wb = Canvas(preset="paper")
        h_sm = wb.place(Mol.stamp("Brc1ccccc1"), at=(0.0, 0.0), name="arbr")
        h_bo = wb.place(Mol.stamp("OB(O)c1ccccc1"), at=(140.0, 0.0), name="boronic")
        h_pr = wb.place(Mol.stamp("c1ccc(-c2ccccc2)cc1"), at=(340.0, 0.0), name="biph")
        wb.arrow(h_bo, h_pr, above="Pd(PPh3)4 (5 mol%), K2CO3 (2 eq)", below="THF (0.1 M), 80 °C", name="arr1")

        g = ground_canvas_knowledge(wb, include_stoich_mmol=0.5, adduct="M+H")
        self.assertTrue(g["ok"])
        self.assertEqual(g["grounding_mode"], "deterministic_offline_rdkit")
        self.assertEqual(g["molecule_count"], 3)
        self.assertIsNotNone(g["reaction_audit"])
        self.assertIn("B(OH)2Br", g["reaction_audit"]["inferred_byproducts"])
        self.assertIsNotNone(g["stoichiometry"])

        # Verify weak-model hallucination guard explicitly flags the 1:1 Br isotope doublet
        arbr_facts = [m for m in g["molecules"] if m["name"] == "arbr"][0]
        self.assertIn("1:1", arbr_facts["hrms"]["isotope_signature"])
        self.assertAlmostEqual(arbr_facts["hrms"]["primary_calcd_mz"], 156.9647, places=2)
        self.assertTrue(any("Br" in w for w in g["hallucination_guards"]))
        self.assertIn("C12H10", g["ready_to_cite_zh"])
        self.assertIn("Calcd for", g["ready_to_cite_en"])

    def test_02_lab_team_pack_export_and_lossless_merge_import(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            home_a = Path(td) / "home_senior"
            home_b = Path(td) / "home_junior"
            pack_p = Path(td) / "sugar_lab.csmith-pack"

            # Senior student configures ABz custom nickname
            register_custom_nickname("ABz", "[*]C(=O)c1ccccc1C#Cc2ccccc2", note="o-alkynylbenzoyl", home=home_a)
            ex = export_team_pack(pack_p, home=home_a, pack_name="Sugar Lab Pack")
            self.assertTrue(ex["ok"])
            self.assertEqual(ex["counts"]["nicknames"], 1)
            self.assertTrue(pack_p.is_file())

            # Junior student imports in one click onto fresh machine
            im = import_team_pack(pack_p, home=home_b)
            self.assertTrue(im["ok"])
            self.assertEqual(im["merged"]["nicknames_added"], 1)
            j_nicks = list_custom_nicknames(home=home_b)
            entries_list = j_nicks.get("entries") or []
            self.assertTrue(any(e.get("abbr") == "ABz" for e in entries_list))

    def test_03_eln_reverse_bridge_scheme_stoich_and_si_draft(self) -> None:
        wb = Canvas(preset="paper")
        res = build_eln_record(
            wb,
            reactants=["O=C(O)c1ccccc1", "CCO"],
            products=["CCOC(=O)c1ccccc1"],
            reagents=["H2SO4 (5 mol%)"],
            solvent="EtOH (0.2 M)",
            temp="78 °C",
            time_str="8 h",
            scale_mmol=1.0,
            yield_pct=92.0,
            appearance="colorless oil",
            compound_id="2a",
            place_stoich_table=True,
        )
        self.assertTrue(res["ok"])
        self.assertIn("H2O", res["reaction_audit"]["inferred_byproducts"])
        self.assertAlmostEqual(res["theoretical_yield_mg"], 150.2, places=0)
        self.assertAlmostEqual(res["isolated_yield_mg"], 138.2, places=0)
        self.assertIn("Preparation of 2a:", res["si_experimental_en"])
        self.assertIn("HRMS (ESI)", res["si_experimental_en"])
        self.assertIn("Anal. Calcd", res["si_experimental_en"])

        with tempfile.TemporaryDirectory() as td:
            out = LiveCanvas(_wb=wb).export(Path(td) / "eln_fig", formats=("svg", "png"))
            self.assertGreater(Path(out["svg"]).stat().st_size, 1500)
            self.assertGreater(Path(out["png"]).stat().st_size, 5000)

    def test_04_cdx_roundtrip_and_batch_literature_audit(self) -> None:
        wb = Canvas(preset="paper")
        r_batch = batch_layout_and_audit(
            wb,
            [
                {"smiles": "c1ccccc1O", "label": "3a", "yield": "91%"},
                {"smiles": "COc1ccccc1", "label": "3b", "yield": "94%"},
                {"smiles": "Brc1ccc(F)cc1", "label": "3c", "yield": "87%"},
                {"smiles": "INVALID_OCR_SMILES(((", "label": "3d", "yield": "0%"},
            ],
            cols=3,
            title="Extracted Literature Scope",
        )
        self.assertTrue(r_batch["ok"])
        self.assertEqual(r_batch["placed_count"], 3)
        self.assertEqual(r_batch["failed_count"], 1)

        rt = verify_cdx_roundtrip(wb)
        self.assertTrue(rt["ok"])
        self.assertTrue(rt["lossless"], f"CDX roundtrip issues: {rt.get('issues')}")
        self.assertEqual(rt["cdx_roundtrip"]["mols"], rt["original"]["mols"])

    def test_05_dispatch_discover_budgets_and_55_pro_modules(self) -> None:
        for op in ("ground_knowledge", "export_team_pack", "import_team_pack", "eln_record", "verify_cdx_roundtrip", "batch_audit"):
            self.assertIn(op, SUPPORTED_GESTURE_OPS)

        for q, expected in (
            ("零幻觉 知识库 核验", "ground_knowledge"),
            ("课题组 分享包 导出", "export_team_pack"),
            ("实验记录 投料 草稿 ELN", "eln_record"),
            ("CDX 无损 往返", "verify_cdx_roundtrip"),
            ("批量 文献 网格 体检", "batch_audit"),
        ):
            d = discover_capabilities(q)
            ops = [m["op"] for m in d.get("matches") or []]
            self.assertIn(expected, ops, f"Query {q!r} missed {expected!r}; got {ops}")

        with tempfile.TemporaryDirectory() as td:
            doc_p = Path(td) / "v090.csmith.json"
            r1 = dispatch_core_gesture(
                {
                    "op": "eln_record",
                    "reactants": ["c1ccccc1O"],
                    "products": ["COc1ccccc1"],
                    "reagents": ["MeI (1.2 eq)", "K2CO3 (2.0 eq)"],
                    "scale_mmol": 0.5,
                    "yield_pct": 95.0,
                },
                doc_path=doc_p,
            )
            self.assertTrue(r1["ok"])
            r2 = dispatch_core_gesture({"op": "ground_knowledge", "scale_mmol": 0.5}, doc_path=doc_p)
            self.assertTrue(r2["ok"])
            self.assertEqual(r2["molecule_count"], 2)

        self.assertLessEqual(len([m for m in dir(LiveMol) if not m.startswith("_")]), 10)
        self.assertLessEqual(len([m for m in dir(LiveCanvas) if not m.startswith("_")]), 14)
        self.assertLessEqual(len(get_guide_text().splitlines()), 38)

        proc = subprocess.run(
            [sys.executable, "-X", "utf8", str(REPO_ROOT / "scripts" / "build_pro_dist.py"), "--dry-run", "--json"],
            capture_output=True,
            text=True,
            check=True,
        )
        manifest = json.loads(proc.stdout)
        self.assertTrue(manifest["ok"])
        self.assertGreaterEqual(manifest["compiled_module_count"], 55)


if __name__ == "__main__":
    unittest.main()
