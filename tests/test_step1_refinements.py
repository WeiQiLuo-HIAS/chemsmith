"""Regression tests for subblock orientations, diacetonide 4C1 chairs, Ph2P(O)H/label-bond Gate 2, and silyl abbreviations."""

from __future__ import annotations

import math
from pathlib import Path
import tempfile
import unittest
import xml.etree.ElementTree as ET

from chemsmith.core.ir import DisplayIntent, ir_from_smiles, normalize_and_validate_intent
from chemsmith.core.sugar_truth import compile_sugar_spec
from chemsmith.gates.geometry_gate import run_geometry_gate
from chemsmith.packs import load_packs
from chemsmith.pipeline import draw_from_ir
from chemsmith.scaffolds import default_scaffold_registry
from chemsmith.superatom import AbbreviationRegistry


class TestStep1Refinements(unittest.TestCase):
    def test_composite_subblock_orientations_and_sequential_furanose_mapping(self) -> None:
        fur_smi = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O"
        irs = [ir_from_smiles(fur_smi, prefix=f"f{i}_") for i in range(3)]

        # Unknown orientation key inside subblock must be rejected
        with self.assertRaises(ValueError):
            normalize_and_validate_intent({
                "scene": {
                    "kind": "composite",
                    "blocks": [{"mol_indices": [0], "orientations": {"fur_1": {"bad_key": 1}}}],
                }
            })

        # Subblock orientations + sequential fur_1 / fur_2 / fur_3 across molecules
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            res_seq = draw_from_ir(
                irs,
                tmp_p / "seq_fur.cdxml",
                intent={
                    "orientations": {
                        "fur_1": {"rotate_deg": 0},
                        "fur_2": {"rotate_deg": 90},
                        "fur_3": {"view": "left_anomer"},
                    },
                    "scene": {
                        "kind": "composite",
                        "layout": "row",
                        "blocks": [
                            {"mol_indices": [0]},
                            {"mol_indices": [1]},
                            {"mol_indices": [2]},
                        ],
                    },
                },
                emit_cdx=False,
                emit_svg=True,
                emit_png=False,
            )
            self.assertTrue(res_seq["ok"], f"seq_fur failed: {res_seq}")
            self.assertTrue(all(g["ok"] for g in res_seq["gate1"]))
            self.assertTrue(res_seq["gate2"]["ok"])

            # Subblock orientations overrides parent for its own molecule without leaking
            res_sub = draw_from_ir(
                irs[:2],
                tmp_p / "sub_fur.cdxml",
                intent={
                    "orientations": {"fur_1": {"rotate_deg": 0}},
                    "scene": {
                        "kind": "composite",
                        "layout": "row",
                        "blocks": [
                            {"mol_indices": [0]},
                            {"mol_indices": [1], "orientations": {"fur_1": {"rotate_deg": 90}}},
                        ],
                    },
                },
                emit_cdx=False,
                emit_svg=False,
                emit_png=False,
            )
            self.assertTrue(res_sub["ok"], f"sub_fur failed: {res_sub}")
            self.assertTrue(all(g["ok"] for g in res_sub["gate1"]))
            self.assertTrue(res_sub["gate2"]["ok"])

            # Verify mol 1's Bold C3-C2 edge is vertical (rotated 90 deg) while mol 0's is horizontal
            root = ET.parse(res_sub["cdxml"]).getroot()
            frags = root.findall(".//page/fragment")
            self.assertEqual(len(frags), 2)
            for idx_f, expect_horiz in ((0, True), (1, False)):
                nodes_f = {n.attrib["id"]: tuple(map(float, n.attrib["p"].split())) for n in frags[idx_f].findall("n")}
                bold_b = next(b for b in frags[idx_f].findall("b") if b.attrib.get("Display") == "Bold")
                p1, p2 = nodes_f[bold_b.attrib["B"]], nodes_f[bold_b.attrib["E"]]
                dx, dy = abs(p2[0] - p1[0]), abs(p2[1] - p1[1])
                if expect_horiz:
                    self.assertGreater(dx, dy * 3.0)
                else:
                    self.assertGreater(dy, dx * 3.0)

    def test_diacetonide_4c1_chair_and_sugar_spec(self) -> None:
        reg = default_scaffold_registry()
        ir_spec = compile_sugar_spec({"sugar": "alpha-D-Galp", "acetals": [["C1", "C2"], ["C3", "C4"]]})
        ir_gal = ir_from_smiles("CC1(C)O[C@H]2[C@@H](O1)[C@@H](CO)O[C@@H]1OC(C)(C)O[C@@H]12")
        ir_all = ir_from_smiles("CC2(C)O[C@H]1O[C@H](CO)[C@H]3OC(C)(C)O[C@H]3[C@H]1O2")
        ir_topiramate = ir_from_smiles("CC1(C)O[C@@H]2[C@@H](CO[C@@]3(COS(N)(=O)=O)OC(C)(C)O[C@@H]23)O1")

        self.assertEqual([m.plugin_name for _, m in reg.match_all(ir_spec)], ["pyranose"])
        self.assertEqual([m.plugin_name for _, m in reg.match_all(ir_gal)], ["pyranose"])
        self.assertEqual([m.plugin_name for _, m in reg.match_all(ir_all)], ["pyranose"])
        self.assertEqual(reg.match_all(ir_topiramate), [])

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            for tag, ir in (("gal_spec", ir_spec), ("gal_smi", ir_gal), ("all_smi", ir_all)):
                res = draw_from_ir(ir, tmp_p / f"{tag}.cdxml", emit_cdx=False, emit_svg=True, emit_png=False)
                self.assertTrue(res["ok"], f"{tag} failed: {res}")
                self.assertTrue(all(g["ok"] for g in res["gate1"]), f"{tag} gate1: {res['gate1']}")
                self.assertTrue(res["gate2"]["ok"], f"{tag} gate2: {res['gate2']}")
                self.assertEqual(res["gate2"]["warnings"], [], f"{tag} warnings: {res['gate2']['warnings']}")
                root = ET.parse(res["cdxml"]).getroot()
                self.assertTrue(any(b.attrib.get("Display") == "Bold" for b in root.iter("b")), f"{tag} missing Bold chair edge")

    def test_ph2poh_furanose_ch2poph2_and_geometry_gate_label_bond_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            ir_p = ir_from_smiles("O=[PH](c1ccccc1)c1ccccc1")
            res_p = draw_from_ir(ir_p, tmp_p / "ph2poh.cdxml", emit_cdx=False, emit_svg=True, emit_png=False)
            self.assertTrue(res_p["ok"], f"Ph2POH failed: {res_p}")
            self.assertTrue(all(g["ok"] for g in res_p["gate1"]))
            self.assertTrue(res_p["gate2"]["ok"])
            root_p = ET.parse(res_p["cdxml"]).getroot()
            h_nodes = [n for n in root_p.iter("n") if n.attrib.get("Element") == "1"]
            self.assertEqual(len(h_nodes), 1, "Expected explicit open-sector P-H bond on Ph2P(O)H")

            for tag, smi, intent in [
                ("fur_r", "O[C@@]1(CP(=O)(c2ccccc2)c2ccccc2)O[C@H](CO)[C@@H](O)[C@H]1O", {}),
                ("fur_diac_r", "CC1(C)O[C@@H]2[C@H](O1)[C@@](O)(CP(=O)(c1ccccc1)c1ccccc1)O[C@@H]2[C@H]1COC(C)(C)O1", {}),
                ("fur_diac_s", "CC1(C)O[C@@H]2[C@H](O1)[C@](O)(CP(=O)(c1ccccc1)c1ccccc1)O[C@@H]2[C@H]1COC(C)(C)O1", {}),
                ("fur_diac_s_330", "CC1(C)O[C@@H]2[C@H](O1)[C@](O)(CP(=O)(c1ccccc1)c1ccccc1)O[C@@H]2[C@H]1COC(C)(C)O1", {"orientations": {"fur_1": {"view": "envelope_330"}}}),
            ]:
                res_f = draw_from_ir(ir_from_smiles(smi), tmp_p / f"{tag}.cdxml", intent=intent, emit_cdx=False, emit_svg=True, emit_png=False)
                self.assertTrue(res_f["ok"], f"{tag} failed: {res_f}")
                self.assertTrue(all(g["ok"] for g in res_f["gate1"]), f"{tag} gate1: {res_f['gate1']}")
                self.assertTrue(res_f["gate2"]["ok"], f"{tag} gate2: {res_f['gate2']}")

            # Synthetic Gate 2 check: non-incident bond cutting across implicit OH and PH bboxes must fail
            bad_cdxml = tmp_p / "bad_label_bond.cdxml"
            bad_cdxml.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="25.2" LabelSize="14.0">
  <colortable><color r="0" g="0" b="0"/></colortable>
  <fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>
  <page id="1" Width="300" Height="300">
    <fragment id="2">
      <n id="10" p="100.0 100.0" Z="1"/>
      <n id="11" p="125.2 100.0" Z="2" Element="8"/>
      <n id="12" p="135.0 75.0" Z="3"/>
      <n id="13" p="135.0 125.0" Z="4"/>
      <b id="20" B="10" E="11" Z="5"/>
      <b id="21" B="12" E="13" Z="6"/>
    </fragment>
  </page>
</CDXML>
""",
                encoding="utf-8",
            )
            g2_bad = run_geometry_gate(bad_cdxml)
            self.assertFalse(g2_bad["ok"])
            self.assertTrue(any(e["code"] == "label_bond_overlap" and e["label"] == "OH" for e in g2_bad["errors"]))

    def test_seventy_four_abbreviations_and_silyl_groups(self) -> None:
        reg = AbbreviationRegistry(load_packs(include_user_packs=False))
        self.assertEqual(len(reg.entries), 85)
        labels = {e.label for e in reg.entries}
        self.assertTrue({"OTIPS", "OTES", "TIPS", "TES", "CCl3", "N2"}.issubset(labels))
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            for tag, smi in [
                ("otips", "CC(C)[Si](O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O)(C(C)C)C(C)C"),
                ("otes", "CC[Si](CC)(CC)OCc1ccccc1"),
                ("tips", "CC(C)[Si](C#Cc1ccccc1)(C(C)C)C(C)C"),
                ("tes", "CC[Si](CC)(CC)C#Cc1ccccc1"),
            ]:
                res = draw_from_ir(ir_from_smiles(smi), tmp_p / f"{tag}.cdxml", emit_cdx=False, emit_svg=False, emit_png=False)
                self.assertTrue(res["ok"], f"{tag} failed: {res}")
                self.assertIn(tag.upper(), Path(res["cdxml"]).read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
