"""Regression tests for ChemSmith v0.5.2 field bugfixes."""

from __future__ import annotations

import io
import os
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from chemsmith import Canvas, Mol, __version__, verify_file
from chemsmith.scaffolds.pyranose_chair import PyranoseChairPlugin
from chemsmith.core.ir import ir_from_smiles


_MNBA_SMILES = "Cc1cccc([N+](=O)[O-])c1C(=O)OC(=O)c1c(C)cccc1[N+](=O)[O-]"
_TRUE_GAL_DISACCH_SMILES = (
    "CC1(C)O[C@H]2[C@@H](O1)[C@@H](CO[C@@]1(CC(F)(F)F)O[C@H]([C@H]3COC(C)(C)O3)"
    "[C@@H]3OC(C)(C)O[C@@H]31)O[C@@H]1OC(C)(C)O[C@@H]12"
)
_C_GLYCOSIDE_SMILES = "[*]C[C@@H]1O[C@H](C[*])[C@@H]([*])[C@H]([*])[C@H]1[*]"
_DISACCH_LACTONE_SMILES = (
    "O=C1O[C@H](CO)[C@H](O[C@@H]2O[C@H](CO)[C@H](O)[C@H](O)[C@H]2O)[C@H](O)[C@H]1O"
)


class TestV052FieldBugfixes(unittest.TestCase):
    def test_01_version_is_0_5_x(self) -> None:
        self.assertGreaterEqual(tuple(int(x) for x in __version__.split(".")[:2]), (0, 5))

    def test_02_mnba_symmetric_anhydride_full_and_ortho_no2_separated(self) -> None:
        """Mol.stamp(MNBA) must render the complete 21-node symmetric anhydride without colliding ortho-NO2 labels."""
        with tempfile.TemporaryDirectory(prefix="cs_v052_mnba_") as td:
            cdx = Path(td) / "mnba.cdxml"
            cv = Canvas()
            cv.place(Mol.stamp(_MNBA_SMILES), name="mnba", x=120, y=120)
            cv.save(cdx, emit_cdx=False, emit_png=False)

            vr = verify_file(str(cdx), expected_smiles=_MNBA_SMILES)
            self.assertTrue(vr["ok"], f"MNBA verify failed: {vr}")
            self.assertTrue(vr["gate1"]["ok"])

            root = ET.parse(cdx).getroot()
            nodes = root.findall(".//page/fragment/n")
            self.assertEqual(len(nodes), 21, "MNBA must keep full symmetric anhydride (21 nodes with 2 folded NO2)")

            # Both ortho NO2 superatoms should be reflected outward (above carbonyls, well separated horizontally)
            no2_xs = []
            for n in nodes:
                if n.attrib.get("NodeType") == "Fragment":
                    txt = "".join(s.text or "" for s in n.findall("./t/s"))
                    if "NO2" in txt or "O2N" in txt:
                        px, _py = [float(v) for v in n.attrib["p"].split()]
                        no2_xs.append(px)
            self.assertEqual(len(no2_xs), 2)
            self.assertGreater(abs(no2_xs[1] - no2_xs[0]), 60.0, "Both ortho NO2 groups should face outward cleanly")

    def test_03_true_diacetonide_gal_disaccharide_roundtrip_and_chair(self) -> None:
        """True CAS 4064-06-6 1,2:3,4-di-O-isopropylidene-alpha-D-Galp disaccharide must pass Gate 1 & Gate 2 cleanly."""
        with tempfile.TemporaryDirectory(prefix="cs_v052_gal_") as td:
            cdx = Path(td) / "gal_disacch.cdxml"
            cv = Canvas()
            cv.place(Mol.stamp(_TRUE_GAL_DISACCH_SMILES), name="gal_disacch", x=180, y=160)
            cv.save(cdx, emit_cdx=False, emit_png=False)

            vr = verify_file(str(cdx), expected_smiles=_TRUE_GAL_DISACCH_SMILES)
            self.assertTrue(vr["ok"], f"True Gal disaccharide failed verify: {vr}")
            self.assertTrue(vr["gate1"]["ok"])
            self.assertTrue(vr["gate2"]["ok"])
            self.assertEqual(vr["gate2"].get("errors", []), [])

    def test_04_beta_c_glycoside_c1_c5_disambiguation_4c1(self) -> None:
        """PyranoseChairPlugin must not swap C1/C5 when C1 bears -CH2-R and C5 bears -CH2-OBn."""
        ir = ir_from_smiles(_C_GLYCOSIDE_SMILES)
        dummy_labels = ["R", "BnO", "BnO", "BnO", "BnO"]
        idx = 0
        for a in ir.atoms:
            if a.element in ("*", "R"):
                a.label = dummy_labels[idx]
                idx += 1
        matches = PyranoseChairPlugin().match(ir)
        self.assertEqual(len(matches), 1)
        m = matches[0]
        self.assertEqual(m.params.get("conformer"), "4C1")

        # Verify C1's exocyclic branch leads to 'R', while C5's exocyclic branch leads to 'BnO'
        adj = {a.id: ir.neighbor_ids(a.id) for a in ir.atoms}
        c1_id = m.atom_map["C1"]
        c5_id = m.atom_map["C5"]
        core = set(m.core_atom_ids)

        def _branch_dummy_label(ring_atom: str) -> str:
            q = [n for n in adj[ring_atom] if n not in core]
            seen = set(core) | {ring_atom}
            while q:
                cur = q.pop()
                if cur in seen:
                    continue
                seen.add(cur)
                air = ir.atom_by_id(cur)
                if air.label:
                    return air.label
                q.extend(adj[cur])
            return ""

        self.assertEqual(_branch_dummy_label(c1_id), "R")
        self.assertEqual(_branch_dummy_label(c5_id), "BnO")

        with tempfile.TemporaryDirectory(prefix="cs_v052_cglyc_") as td:
            cdx = Path(td) / "c_glyc.cdxml"
            cv = Canvas()
            cv.place(Mol.stamp(_C_GLYCOSIDE_SMILES, dummy_labels=["R", "BnO", "BnO", "BnO", "BnO"]), x=120, y=120)
            cv.save(cdx, emit_cdx=False, emit_png=False)
            vr = verify_file(str(cdx))
            self.assertTrue(vr["ok"])

    def test_05_canvas_blocked_arrow_unicode_scripts_and_disacch_protect_tes(self) -> None:
        """style='blocked', Unicode subscripts/superscripts, and concrete protect='TES' on disaccharides must all work."""
        with tempfile.TemporaryDirectory(prefix="cs_v052_ux_") as td:
            cdx = Path(td) / "disacch_tes_blocked.cdxml"
            cv = Canvas()
            m_lac = Mol.stamp(_DISACCH_LACTONE_SMILES, protect="TES")
            m_mono = Mol.stamp("O=C1O[C@H](CO)[C@H](O)[C@H](O)[C@H]1O", protect="TES")
            h1 = cv.place(m_lac, name="lac", x=120, y=140)
            h2 = cv.place(m_mono, name="mono", right_of=h1, gap=140)
            cv.arrow(h1, h2, style="blocked", above="Cp₂TiMe₂, Ph₃PAuNTf₂", below="49%ᵃ (N.R. at 25 °C)")
            cv.save(cdx, emit_cdx=False, emit_png=False)

            vr = verify_file(str(cdx))
            self.assertTrue(vr["ok"], f"Disaccharide TES + blocked + Unicode verify failed: {vr}")

            root = ET.parse(cdx).getroot()
            # 1. Native CDXML subscript (32) and superscript (64) faces emitted, zero raw Unicode sub/sup chars left
            faces = {s.attrib.get("face", "") for s in root.findall(".//t/s")}
            self.assertIn("32", faces)
            self.assertIn("64", faces)
            all_txt = "".join(s.text or "" for s in root.findall(".//t/s"))
            for ch in "₂₃ᵃ":
                self.assertNotIn(ch, all_txt)

            # 2. Crossed-out ('blocked') arrow emits NoGo="Cross" or cross graphic strokes
            arrow_els = root.findall(".//arrow")
            self.assertTrue(
                any(a.attrib.get("NoGo") == "Cross" for a in arrow_els)
                or len(root.findall(".//graphic[@GraphicType='Line']")) >= 2,
                "style='blocked' must emit crossed-arrow geometry",
            )

            # 3. Disaccharide lactone retains both rings and all 7 free -OH capped as TESO/OTES
            lac_frag = root.findall(".//page/fragment")[0]
            tes_labels = [
                "".join(s.text or "" for s in n.findall("./t/s"))
                for n in lac_frag.findall("./n")
                if "TES" in "".join(s.text or "" for s in n.findall("./t/s"))
            ]
            self.assertEqual(len(tes_labels), 7, f"Expected 7 TES-protected OH on lactose lactone, got {tes_labels}")

    def test_06_bicyclic_330_furanosyl_oxocarbenium_all_four_diastereomers(self) -> None:
        """All 4 diastereomers of 2,3:5,6-di-O-isopropylidene furanosyl oxocarbenium must render cleanly as [3.3.0]."""
        cases = [
            ("cis_dn_c4_dn", "CC1(C)O[C@H]2C=[O+][C@@H]([C@H]3COC(C)(C)O3)[C@H]2O1"),
            ("cis_up_c4_up", "CC1(C)O[C@@H]2C=[O+][C@H]([C@@H]3COC(C)(C)O3)[C@@H]2O1"),
            ("d_manf_cis_dn_c4_up", "CC1(C)O[C@H]2C=[O+][C@H]([C@H]3COC(C)(C)O3)[C@H]2O1"),
            ("cis_up_c4_dn", "CC1(C)O[C@@H]2C=[O+][C@@H]([C@@H]3COC(C)(C)O3)[C@@H]2O1"),
        ]
        with tempfile.TemporaryDirectory(prefix="cs_v052_oxo330_") as td:
            for name, smi in cases:
                cdx = Path(td) / f"{name}.cdxml"
                cv = Canvas()
                cv.place(Mol.stamp(smi, oxocarbenium_conformer="bicyclic_330"), name=name, x=140, y=140)
                cv.save(cdx, emit_cdx=False, emit_png=False)

                vr = verify_file(str(cdx), expected_smiles=smi)
                self.assertTrue(vr["ok"], f"[3.3.0] {name} failed verify: {vr}")
                self.assertTrue(vr["gate1"]["ok"], f"[3.3.0] {name} Gate 1 stereo failed")
                self.assertTrue(vr["gate2"]["ok"], f"[3.3.0] {name} Gate 2 failed: {vr['gate2']}")
                self.assertEqual(vr["gate2"].get("errors", []), [], f"[3.3.0] {name} Gate 2 errors")


if __name__ == "__main__":
    unittest.main()
