"""End-to-end verification suite for ChemSmith Pro v0.8.7:
1. Stereochemical Projection Suite (`chair_flip` 4C1 <-> 1C4 preserving up/down face & swapping
   axial <-> equatorial, `add_newman_projection`, `add_fischer_projection` preset + SMILES,
   `add_haworth_projection`, `add_zimmerman_traxler_ts`).
2. Offline Chem3D Engine (`generate_3d_projection` with ETKDGv3 + MMFF94 + right-handed PCA
   auto-optimal view + 3D crossings + Z-depth fade, and `export_xyz_3d` for Gaussian/ORCA).
3. ChemDraw TLC Plate Tool (`add_tlc_plate`) & 12-Piece Pure-Vector Lab Glassware (`add_labware`)
   with translation-tracking magnetic anchor snapping (`condenser:bottom` -> `rbf:neck_top`).
4. Single-Bond Conformational Flip (`flip_fragment_around_bond`), Radical Homolysis Fishhook Pair
   (`add_homolysis_arrows`), and Exact Distance/Angle Measurement (`measure_geometry`).
5. Zero-manual `discover` intent matching, `cs do` action verbs, and strict API/guide budgets.
"""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path

from chemsmith.chem3d_bridge import export_xyz_3d, generate_3d_projection
from chemsmith.conformation_and_mech import (
    add_homolysis_arrows,
    flip_fragment_around_bond,
    measure_geometry,
)
from chemsmith.discover import discover_capabilities
from chemsmith.labware_and_tlc import LABWARE_KINDS, add_labware, add_tlc_plate
from chemsmith.live import Canvas as LiveCanvas, Mol as LiveMol, get_guide_text, run_action_script
from chemsmith.snap_align import get_object_anchors, snap_attach
from chemsmith.stereo_projections import (
    add_fischer_projection,
    add_haworth_projection,
    add_newman_projection,
    add_zimmerman_traxler_ts,
    chair_flip,
)
from chemsmith.workbench.canvas import Canvas
from chemsmith.workbench.mol import Mol


class TestV087Stereo3DTLCLabware(unittest.TestCase):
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

    def test_01_stereo_projections_and_chair_flip(self) -> None:
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("D-glucose", conformer="chair_4C1"), at=(0.0, 0.0), name="glc_4c1")

        # 1. True 4C1 -> 1C4 chair flip clone with equilibrium arrow
        res_cf = chair_flip(wb, "glc_4c1", clone_name="glc_1c4", add_equilibrium=True)
        self.assertTrue(res_cf["ok"])
        self.assertEqual(res_cf["flipped_mol"], "glc_1c4")
        self.assertGreaterEqual(res_cf["swapped_substituents"], 4)
        self.assertIsNotNone(res_cf["arrow"])

        # 2. Newman (staggered & eclipsed), Fischer (preset & SMILES), Haworth (5 & 6), Zimmerman-Traxler TS
        r_new = add_newman_projection(wb, front=["Ph", "H", "Me"], back=["OH", "H", "H"], target="glc_1c4", side="right", label="staggered")
        r_fis1 = add_fischer_projection(wb, preset="D-glucose", target=r_new["name"], side="right")
        r_fis2 = add_fischer_projection(wb, smiles="C[C@H](O)C(=O)O", target=r_fis1["name"], side="right", label="L-lactic")
        r_haw = add_haworth_projection(wb, ring_size=6, target=r_fis2["name"], side="right", label="beta-D-Glcp")
        r_zt = add_zimmerman_traxler_ts(wb, metal="Li", r_enol="Ph", r_alpha="Me", r_ald="iPr", target=r_haw["name"], side="bottom", label="TS-1")
        self.assertTrue(all(r["ok"] for r in (r_new, r_fis1, r_fis2, r_haw, r_zt)))
        self.assertEqual(r_fis1["center_count"], 4)
        self.assertEqual(r_fis2["center_count"], 1)

    def test_02_offline_chem3d_projection_and_xyz_export(self) -> None:
        wb = Canvas(preset="paper")
        xyz_p = self.tmp_dir / "adamantane.xyz"
        res_3d = generate_3d_projection(
            wb,
            "adamantane",
            view="auto",
            depth_fade=True,
            export_xyz_path=xyz_p,
            name="adam_3d",
        )
        self.assertTrue(res_3d["ok"])
        self.assertEqual(res_3d["heavy_atom_count"], 10)
        self.assertIn(res_3d["force_field"], ("MMFF94", "UFF"))
        self.assertTrue(xyz_p.is_file())
        lines = xyz_p.read_text(encoding="utf-8").splitlines()
        self.assertEqual(int(lines[0].strip()), 26)  # C10H16 = 26 atoms

        # Direct standalone XYZ export
        xyz2 = self.tmp_dir / "aspirin.xyz"
        res_xyz = export_xyz_3d("aspirin", xyz2)
        self.assertTrue(res_xyz["ok"] and xyz2.is_file())
        self.assertEqual(res_xyz["heavy_atom_count"], 13)

    def test_03_tlc_plate_and_12_labware_magnetic_assembly(self) -> None:
        self.assertEqual(len(LABWARE_KINDS), 12)
        wb = Canvas(preset="paper")

        # 1. TLC Plate with multi-spot lanes & custom color/tailing
        res_tlc = add_tlc_plate(
            wb,
            [
                {"label": "SM", "spots": [0.72]},
                {"label": "Co", "spots": [0.72, 0.34]},
                {"label": "Rxn", "spots": [{"rf": 0.34, "color": "#2563EB", "tail": True}]},
            ],
            title="Reaction Monitor",
            eluent="PE / EA = 4:1",
            name="tlc1",
        )
        self.assertTrue(res_tlc["ok"])
        self.assertEqual(res_tlc["rfs"], [0.34, 0.72])

        # 2. Snap a reflux condenser directly onto a round-bottom flask neck, sitting on a hotplate!
        r_hp = add_labware(wb, "hotplate", at_bl=(8.0, 4.0), name="hp1")
        r_fl = add_labware(wb, "rbf", at_bl=(14.0, 0.0), label="50 mL", name="rbf1")
        r_cd = add_labware(wb, "condenser", at_bl=(20.0, 0.0), name="cond1")
        self.assertTrue(r_hp["ok"] and r_fl["ok"] and r_cd["ok"])

        sn1 = snap_attach(wb, "rbf1:bottom", "hp1:surface_top", mode="move_to_anchor")
        sn2 = snap_attach(wb, "cond1:bottom", "rbf1:neck_top", mode="move_to_anchor")
        self.assertTrue(sn1["ok"] and sn2["ok"])
        # Verify condenser bottom sits flush on rbf neck_top after snapping!
        pt_neck = get_object_anchors(wb, "rbf1")["anchors_pt"]["neck_top"]
        pt_cond = get_object_anchors(wb, "cond1")["anchors_pt"]["bottom"]
        self.assertAlmostEqual(pt_neck[0], pt_cond[0], delta=0.8)
        self.assertAlmostEqual(pt_neck[1], pt_cond[1], delta=0.8)

    def test_04_fragment_flip_homolysis_and_measure_geometry(self) -> None:
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("CCC(=O)OCC"), at=(0.0, 0.0), name="ester")
        mol = wb.get("ester").mol
        # Pick the acyclic C-C bond adjacent to the carbonyl
        c_bonds = [
            b for b in mol._bonds
            if str(b.get("order", "1")) == "1"
            and mol._nodes[str(b["b"])]["element"] == 6
            and mol._nodes[str(b["e"])]["element"] == 6
        ]
        self.assertTrue(len(c_bonds) >= 1)
        b_pick = c_bonds[0]
        res_fl = flip_fragment_around_bond(wb, "ester", [b_pick["b"], b_pick["e"]], side="smaller")
        self.assertTrue(res_fl["ok"])
        self.assertGreaterEqual(res_fl["flipped_atom_count"], 1)

        # Radical homolysis pair of fishhook arrows
        res_hom = add_homolysis_arrows(wb, "ester", [b_pick["b"], b_pick["e"]])
        self.assertTrue(res_hom["ok"])
        self.assertEqual(res_hom["electrons_per_arrow"], 1)

        # Geometry measurements: 2-atom distance & 3-atom angle
        nids = list(mol._nodes.keys())
        res_d = measure_geometry(wb, "ester", [b_pick["b"], b_pick["e"]], annotate=True)
        self.assertTrue(res_d["ok"])
        self.assertAlmostEqual(res_d["distance_bl"], 1.0, delta=0.25)
        res_a = measure_geometry(wb, "ester", [nids[0], nids[1], nids[2]], annotate=True)
        self.assertTrue(res_a["ok"])
        self.assertGreater(res_a["angle_deg"], 10.0)
        self.assertLess(res_a["angle_deg"], 180.0)

    def test_05_discover_cs_do_and_budgets(self) -> None:
        for q, expected_op in (
            ("椅式翻转", "chair_flip"),
            ("纽曼", "newman"),
            ("费歇尔", "fischer"),
            ("哈沃斯", "haworth"),
            ("过渡态", "zt_ts"),
            ("3d", "project_3d"),
            ("tlc", "tlc_plate"),
            ("冷凝管", "labware"),
            ("单键翻转", "flip_fragment"),
            ("均裂", "homolysis"),
            ("测量", "measure"),
        ):
            d = discover_capabilities(q)
            self.assertTrue(any(m["op"] == expected_op for m in d["matches"]), f"discover('{q}') missed {expected_op}")

        out_base = self.tmp_dir / "v087_do"
        res = run_action_script(
            f"""
            new paper
            proj3d adamantane view=auto name=adam3d
            newman n1 front=Me,H,H back=OH,H,H target=adam3d
            fischer D-glucose target=n1 name=f1
            haworth 6 target=f1 name=h1
            ztts z1 metal=Li target=h1
            labware fl1 rbf target=z1 label="RBF"
            export {out_base.as_posix()} formats=json,cdxml,svg
            """
        )
        self.assertTrue(res["ok"], res.get("error"))
        self.assertTrue(out_base.with_suffix(".cdxml").is_file())

        mol_pub = [k for k in dir(LiveMol) if not k.startswith("_") and callable(getattr(LiveMol, k))]
        cv_pub = [k for k in dir(LiveCanvas) if not k.startswith("_") and callable(getattr(LiveCanvas, k))]
        self.assertLessEqual(len(mol_pub), 10)
        self.assertLessEqual(len(cv_pub), 14)
        self.assertLessEqual(len(get_guide_text().splitlines()), 38)


if __name__ == "__main__":
    unittest.main()
