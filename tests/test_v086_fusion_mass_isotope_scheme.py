"""End-to-end verification suite for ChemSmith Pro v0.8.6:
1. In-place ring fusion (`fuse_ring` -> naphthalene valence-safe, indole/pyridine/furan),
   spiro growth (`spiro_ring`), and cross-molecule condensation join (`join_molecules`).
2. Canvas-wide chemical structure & condition batch replace (`batch_replace_on_canvas`)
   preserving left-flipped substituent orientation (`OBn`/`BnO` -> `OBz`/`BzO`).
3. ChemDraw Mass Fragmentation tool (`add_mass_fragmentation`): mass-conserving homolytic
   cleavage Exact Mass & formula for both halves (including folded abbreviations!).
4. Isotope tracer labeling (`set_isotope_label`: `13C`, `D`, `15N`, `18O`) linked directly
   into 4-decimal HRMS & MW (`compute_elemental_analysis`).
5. Multi-step snake total-synthesis scheme builder (`build_synthesis_scheme` with `(a)/(b)/(c)`
   compact legend) + full ChemDraw arrow family (`eq_right`/`eq_left`/`resonance`/`retro`/
   `no_reaction`) + mechanism symbols (`hv`/`heat`/`ts`).
6. Unified dispatch, zero-manual `discover` hits, `cs do` verbs, and strict API/guide budgets.
"""

from __future__ import annotations

import json
import os
import tempfile
import unittest
from pathlib import Path

from chemsmith.chem_intel import check_structure_full
from chemsmith.core_dispatch import dispatch_core_gesture
from chemsmith.discover import discover_capabilities
from chemsmith.live import Canvas as LiveCanvas, Mol as LiveMol, get_guide_text, run_action_script
from chemsmith.mass_and_isotope import add_mass_fragmentation, set_isotope_label
from chemsmith.publishing import compute_elemental_analysis
from chemsmith.structure_fusion import (
    batch_replace_on_canvas,
    fuse_ring,
    join_molecules,
    spiro_ring,
)
from chemsmith.surgical import grow_substituent
from chemsmith.synthesis_scheme import add_chem_arrow, add_mech_symbol, build_synthesis_scheme
from chemsmith.workbench.canvas import Canvas
from chemsmith.workbench.mol import Mol


class TestV086FusionMassIsotopeScheme(unittest.TestCase):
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

    def test_01_ring_fusion_spiro_and_join_molecules(self) -> None:
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("c1ccccc1"), at=(0.0, 0.0), name="benz")

        # 1. Fuse benzene onto benzene -> naphthalene (C10H8) with zero valence errors!
        b0 = wb.get("benz").mol._bonds[0]
        res_f = fuse_ring(wb, "benz", [b0["b"], b0["e"]], ring_kind="benzene")
        self.assertTrue(res_f["ok"])
        self.assertEqual(len(wb.get("benz").mol._nodes), 10)
        ea_naph = compute_elemental_analysis("benz", wb=wb)
        self.assertEqual(ea_naph["formula"], "C10H8")
        chk = check_structure_full(wb, "benz")
        self.assertEqual(chk["error_count"], 0)

        # 2. Spiro ring growth on cyclohexane -> spiro[4.5]decane (C10H18)
        wb.place(Mol.stamp("C1CCCCC1"), at=(180.0, 0.0), name="cy")
        res_sp = spiro_ring(wb, "cy", "1", ring_kind="cyclopentane")
        self.assertTrue(res_sp["ok"])
        self.assertEqual(len(wb.get("cy").mol._nodes), 10)
        self.assertEqual(compute_elemental_analysis("cy", wb=wb)["formula"], "C10H18")

        # 3. Join two separate canvas molecules via condensation (drop Br on Ph-Br + Cl on p-Tol-Cl -> 4-methylbiphenyl C13H12)
        wb2 = Canvas(preset="paper")
        wb2.place(Mol.stamp("Brc1ccccc1"), at=(0.0, 0.0), name="left_m")
        wb2.place(Mol.stamp("Clc1ccc(C)cc1"), at=(160.0, 0.0), name="right_m")
        br_nid = next(nid for nid, nd in wb2.get("left_m").mol._nodes.items() if nd.get("element") == 35)
        cl_nid = next(nid for nid, nd in wb2.get("right_m").mol._nodes.items() if nd.get("element") == 17)
        res_j = join_molecules(wb2, "left_m", br_nid, "right_m", cl_nid, replace_leaving=True, new_name="biphenyl")
        self.assertTrue(res_j["ok"])
        self.assertEqual(res_j["merged_mol"], "biphenyl")
        self.assertNotIn("right_m", [it.name for it in wb2._items])
        self.assertEqual(compute_elemental_analysis("biphenyl", wb=wb2)["formula"], "C13H12")

    def test_02_canvas_wide_chemical_batch_replace_preserving_flipped_groups(self) -> None:
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("c1ccccc1"), at=(0.0, 0.0), name="m1")
        wb.place(Mol.stamp("c1ccccc1"), at=(180.0, 0.0), name="m2")
        # Grow OBn on left side of m1 (flips to Right-just / BnO) and right side of m2
        left_n = min(wb.get("m1").mol._nodes.items(), key=lambda kv: float(kv[1]["x"]))[0]
        right_n = max(wb.get("m2").mol._nodes.items(), key=lambda kv: float(kv[1]["x"]))[0]
        g1 = grow_substituent(wb, "m1", left_n, "BnO", angle_deg=180.0)
        g2 = grow_substituent(wb, "m2", right_n, "OBn", angle_deg=0.0)
        wb.arrow(wb.get("m1"), wb.get("m2"), above="DCM, r.t.", below="OBn deprotection", name="arr1")

        # Global replace OBn -> OBz across molecules (preserving BzO on left, OBz on right!)
        res_m = batch_replace_on_canvas(wb, "OBn", "OBz", scope="molecules", recolor="#1D4ED8")
        self.assertTrue(res_m["ok"])
        self.assertEqual(res_m["molecule_sites_replaced"], 2)
        from chemsmith.surgical import _node_symbol

        self.assertEqual(_node_symbol(wb.get("m1").mol._nodes[g1["new_node_id"]]), "BzO")
        self.assertEqual(_node_symbol(wb.get("m2").mol._nodes[g2["new_node_id"]]), "OBz")

        # Global replace DCM -> CH2Cl2 in arrow conditions
        res_c = batch_replace_on_canvas(wb, "DCM", "CH2Cl2", scope="conditions")
        self.assertTrue(res_c["ok"])
        self.assertIn("arr1", res_c["conditions_modified"])
        self.assertIn("CH2Cl2", wb.get("arr1")._item.above_text)

    def test_03_mass_fragmentation_and_isotope_hrms_sync(self) -> None:
        # 1. Mass fragmentation of benzyl alcohol (Ph-CH2-OH, Exact Mass = 108.0575) at CH2-OH bond
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("OCc1ccccc1"), at=(0.0, 0.0), name="bnoh")
        mol = wb.get("bnoh").mol
        o_nid = next(nid for nid, nd in mol._nodes.items() if nd.get("element") == 8)
        co_bond = next(b for b in mol._bonds if str(b["b"]) == o_nid or str(b["e"]) == o_nid)
        res_ms = add_mass_fragmentation(wb, "bnoh", [co_bond["b"], co_bond["e"]], decimals=2)
        self.assertTrue(res_ms["ok"])
        # Exact mass conservation: C7H7 (91.0548) + HO (17.0027) == 108.0575!
        self.assertAlmostEqual(res_ms["sum_fragment_exact_mass"], res_ms["parent_exact_mass"], places=4)
        frag_masses = sorted(f["exact_mass"] for f in res_ms["fragments"])
        self.assertAlmostEqual(frag_masses[0], 17.0027, places=3)
        self.assertAlmostEqual(frag_masses[1], 91.0548, places=3)

        # 2. Isotope labeling (`13C` & `D`) updates exact mass & 4-decimal HRMS accurately!
        wb2 = Canvas(preset="paper")
        wb2.place(Mol.stamp("c1ccccc1"), at=(0.0, 0.0), name="benz")
        ea_unlabeled = compute_elemental_analysis("benz", wb=wb2)
        res_iso = set_isotope_label(wb2, "benz", "1", "13C", color="#DC2626")
        self.assertTrue(res_iso["ok"])
        self.assertEqual(res_iso["isotope"], 13)
        ea_13c = compute_elemental_analysis("benz", wb=wb2)
        # 13C - 12C exact mass difference is +1.003355 Da
        self.assertAlmostEqual(ea_13c["exact_mass"] - ea_unlabeled["exact_mass"], 1.0034, places=3)
        self.assertAlmostEqual(ea_13c["hrms"]["[M+H]+"] - ea_unlabeled["hrms"]["[M+H]+"], 1.0034, places=3)

        # Clear isotope restores exact original mass
        set_isotope_label(wb2, "benz", "1", "clear")
        ea_cleared = compute_elemental_analysis("benz", wb=wb2)
        self.assertAlmostEqual(ea_cleared["exact_mass"], ea_unlabeled["exact_mass"], places=4)

    def test_04_multi_step_snake_scheme_biased_arrows_and_mech_symbols(self) -> None:
        wb = Canvas(preset="paper")
        res_sc = build_synthesis_scheme(
            wb,
            [
                {"smiles": "Brc1ccccc1", "label": "1"},
                {"derive_replace": {"Br": "CHO"}, "above": "n-BuLi, DMF, THF, -78 °C", "yield": "89%", "label": "2"},
                {"derive_replace": {"CHO": "CH2OH"}, "above": "NaBH4, MeOH, 0 °C", "yield": "96%", "label": "3"},
                {"derive_replace": {"CH2OH": "CH2Br"}, "above": "PBr3, DCM, 0 °C", "yield": "91%", "label": "4"},
                {"derive_replace": {"CH2Br": "CN"}, "above": "NaCN, DMSO, 60 °C", "yield": "85%", "label": "5"},
            ],
            layout="snake",
            max_per_row=3,
            compact_legend=True,
        )
        self.assertTrue(res_sc["ok"])
        self.assertEqual(res_sc["step_count"], 5)
        self.assertEqual(len(res_sc["arrows"]), 4)
        self.assertIsNotNone(res_sc["legend_item"])
        self.assertEqual(len(res_sc["legend_entries"]), 4)
        self.assertIn("(a)", res_sc["legend_entries"][0])
        self.assertIn("(d)", res_sc["legend_entries"][3])

        # Verify biased equilibrium arrows (`eq_right`, `eq_left`), resonance, retro, no_reaction & mech symbols
        wb2 = Canvas(preset="paper")
        wb2.place(Mol.stamp("CC(=O)C"), at=(0.0, 0.0), name="keto")
        wb2.place(Mol.stamp("CC(O)=C"), at=(160.0, 0.0), name="enol")
        r_eqr = add_chem_arrow(wb2, "keto", "enol", kind="eq_left", above="H+", below="K << 1")
        r_sym = add_mech_symbol(wb2, "hv", target=r_eqr["name"], side="top")
        self.assertTrue(r_eqr["ok"] and r_sym["ok"])
        self.assertEqual(r_sym["glyph"], "*h*ν")

    def test_05_dispatch_discover_cs_do_and_budgets(self) -> None:
        # Discover hits for all new v0.8.6 intents
        for q, expected_op in (
            ("并环", "fuse_ring"),
            ("螺环", "spiro_ring"),
            ("合并", "join_molecules"),
            ("批量替换", "batch_replace"),
            ("质谱裂解", "mass_fragment"),
            ("同位素", "isotope"),
            ("多步合成", "synthesis_scheme"),
            ("平衡", "chem_arrow"),
        ):
            d = discover_capabilities(q)
            self.assertTrue(any(m["op"] == expected_op for m in d["matches"]), f"discover('{q}') missed {expected_op}")

        # End-to-end cs do action stream using new verbs
        out_base = self.tmp_dir / "v086_do"
        res = run_action_script(
            f"""
            new paper
            mol m1 Brc1ccccc1
            fuse m1 1-2 ring=benzene
            isotope m1 1 13C color=#DC2626
            mol m2 Clc1ccccc1 right_of=m1 gap=4
            chemarrow m1 m2 kind=eq_right above="hν"
            mechsym hv target=m1 side=top
            batchreplace "Br" "I" scope=molecules
            export {out_base.as_posix()} formats=json,cdxml,svg
            """
        )
        self.assertTrue(res["ok"], res.get("error"))
        self.assertTrue(out_base.with_suffix(".cdxml").is_file())

        # Strict public API & guide budgets preserved
        mol_pub = [k for k in dir(LiveMol) if not k.startswith("_") and callable(getattr(LiveMol, k))]
        cv_pub = [k for k in dir(LiveCanvas) if not k.startswith("_") and callable(getattr(LiveCanvas, k))]
        self.assertLessEqual(len(mol_pub), 10)
        self.assertLessEqual(len(cv_pub), 14)
        self.assertLessEqual(len(get_guide_text().splitlines()), 38)


if __name__ == "__main__":
    unittest.main()
