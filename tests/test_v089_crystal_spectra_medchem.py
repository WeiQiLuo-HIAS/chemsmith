"""ChemSmith Pro v0.8.9 Verification Suite:
Single-Crystal CIF/PDB Projection, HRMS Isotope Cluster, Chiral HPLC, UV-Vis/IR Spectra,
2D Protein-Ligand Interaction Diagram (LigPlot/MOE) & Cyclic/Disulfide/HELM Peptides.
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

from chemsmith.core_dispatch import SUPPORTED_GESTURE_OPS, dispatch_core_gesture
from chemsmith.crystal_and_pdb import import_cif_structure, import_pdb_ligand
from chemsmith.discover import discover_capabilities
from chemsmith.live import Canvas as LiveCanvas, Mol as LiveMol, get_guide_text, run_action_script
from chemsmith.medchem_bio import add_ligand_interaction_2d, build_cyclic_or_helm_peptide, parse_helm_peptide
from chemsmith.spectra_and_chrom import (
    add_chiral_hplc_trace,
    add_hrms_isotope_plot,
    add_spectrum_plot,
    simulate_hrms_isotope_cluster,
)
from chemsmith.workbench.canvas import Canvas
from chemsmith.workbench.mol import Mol

_SAMPLE_CIF = """data_pd_complex
_symmetry_space_group_name_H-M   'P 21/c'
_cell_length_a   10.000(3)
_cell_length_b   10.000(3)
_cell_length_c   10.000(3)
_cell_angle_alpha 90.00
_cell_angle_beta  90.00
_cell_angle_gamma 90.00
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Pd1 Pd 0.500 0.500 0.500
Cl1 Cl 0.730 0.500 0.500
Cl2 Cl 0.270 0.500 0.500
N1  N  0.500 0.705 0.500
N2  N  0.500 0.295 0.500
C1  C  0.500 0.850 0.500
"""

_SAMPLE_PDB = """HETATM    1  C1  LIG A 101       0.000   0.000   0.000  1.00 20.00           C
HETATM    2  C2  LIG A 101       1.400   0.000   0.000  1.00 20.00           C
HETATM    3  O1  LIG A 101       2.100   1.150   0.000  1.00 20.00           O
HETATM    4  O   HOH A 201       8.000   8.000   8.000  1.00 30.00           O
CONECT    1    2
CONECT    2    3
END
"""


class TestV089CrystalSpectraMedchem(unittest.TestCase):
    def test_01_cif_and_pdb_publication_projections(self) -> None:
        wb = Canvas(preset="paper")
        r_ortep = import_cif_structure(wb, _SAMPLE_CIF, style="ortep", annotate_bonds=True, name="pd_ortep")
        self.assertTrue(r_ortep["ok"])
        self.assertEqual(r_ortep["atom_count"], 6)
        self.assertGreaterEqual(r_ortep["bond_count"], 5)
        self.assertEqual(r_ortep["space_group"], "P 21/c")
        self.assertGreaterEqual(len(r_ortep["annotated_bonds"]), 1)

        r_wf = import_cif_structure(wb, _SAMPLE_CIF, style="wireframe", target="pd_ortep", side="right", name="pd_wf")
        self.assertTrue(r_wf["ok"])
        self.assertEqual(r_wf["style"], "wireframe")

        r_pdb = import_pdb_ligand(wb, _SAMPLE_PDB, style="ball_stick", target="pd_wf", side="right", name="lig_pdb")
        self.assertTrue(r_pdb["ok"])
        self.assertEqual(r_pdb["resname"], "LIG")
        self.assertEqual(r_pdb["atom_count"], 3)  # HOH water cleanly filtered!

        with tempfile.TemporaryDirectory() as td:
            out = LiveCanvas(_wb=wb).export(Path(td) / "cryst", formats=("svg", "png"))
            self.assertGreater(Path(out["svg"]).stat().st_size, 1200)
            self.assertGreater(Path(out["png"]).stat().st_size, 3000)

    def test_02_hrms_isotope_chiral_hplc_and_spectra(self) -> None:
        # Bromobenzene [M+H]+ must show classic ~1:1 Br79 / Br81 doublet
        sim_br = simulate_hrms_isotope_cluster("Brc1ccccc1", adduct="M+H")
        self.assertTrue(sim_br["ok"])
        pks = sim_br["peaks"]
        self.assertGreaterEqual(len(pks), 3)
        self.assertAlmostEqual(pks[0]["mz"], 156.9647, places=2)
        m_plus_2 = [p for p in pks if abs(p["mz"] - (pks[0]["mz"] + 1.998)) < 0.05]
        self.assertTrue(len(m_plus_2) == 1 and m_plus_2[0]["rel_intensity"] > 90.0)

        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("Brc1ccccc1"), at=(0.0, 0.0), name="phbr")
        r_hr = add_hrms_isotope_plot(wb, "phbr", adduct="M+H", measured_mz=156.9649, target_anchor="phbr", side="right")
        self.assertTrue(r_hr["ok"])
        self.assertIsNotNone(r_hr["error_ppm"])
        self.assertLess(abs(r_hr["error_ppm"]), 5.0)

        r_hplc = add_chiral_hplc_trace(wb, rt_major=11.2, rt_minor=14.6, ee_pct=96.0, title="Chiralpak IA", target=r_hr["name"], side="right")
        self.assertTrue(r_hplc["ok"])
        self.assertAlmostEqual(r_hplc["area_major_pct"], 98.0, places=1)
        self.assertAlmostEqual(r_hplc["area_minor_pct"], 2.0, places=1)

        # Test CSV direct import into IR spectrum + reversed wavenumber axis check
        with tempfile.TemporaryDirectory() as td:
            csv_p = Path(td) / "ir_sample.csv"
            csv_p.write_text("400,0.95\n1200,0.60\n1715,0.12\n2950,0.55\n4000,0.96\n", encoding="utf-8")
            r_ir = add_spectrum_plot(wb, kind="ir", data_path=csv_p, title="FT-IR (KBr)", target=r_hr["name"], side="bottom")
            self.assertTrue(r_ir["ok"])
            self.assertTrue(r_ir["reversed_x_axis"])

            r_uv = add_spectrum_plot(wb, kind="uv_vis", title="UV-Vis", target=r_ir["name"], side="right")
            self.assertTrue(r_uv["ok"])
            self.assertFalse(r_uv["reversed_x_axis"])

            out = LiveCanvas(_wb=wb).export(Path(td) / "spec", formats=("svg", "png"))
            self.assertGreater(Path(out["svg"]).stat().st_size, 2000)
            self.assertGreater(Path(out["png"]).stat().st_size, 5000)

    def test_03_ligplot_and_cyclic_helm_peptides(self) -> None:
        wb = Canvas(preset="paper")
        r_lp = add_ligand_interaction_2d(
            wb,
            "CC(=O)Oc1ccccc1C(=O)O",
            [
                {"residue": "Asp189", "atom_ref": "O", "kind": "hbond", "dist": "2.8 Å"},
                {"residue": "Trp215", "kind": "pi_pi"},
                {"residue": "Lys145", "kind": "salt_bridge", "dist": "3.0 Å"},
                {"residue": "Val213", "kind": "hydrophobic"},
            ],
            title="COX-1 Pocket 2D Map",
        )
        self.assertTrue(r_lp["ok"])
        self.assertEqual(r_lp["interaction_count"], 4)

        parsed = parse_helm_peptide("PEPTIDE1{A.G.C.F.W.C.K}$PEPTIDE1,PEPTIDE1,3:R3-6:R3|PEPTIDE1,PEPTIDE1,1:R1-7:R2$$$")
        self.assertTrue(parsed["cyclic"])
        self.assertEqual(parsed["disulfides"], [(3, 6)])
        self.assertEqual(len(parsed["monomers"]), 7)

        r_cp = build_cyclic_or_helm_peptide(
            wb,
            "PEPTIDE1{A.G.C.F.W.C.K}$PEPTIDE1,PEPTIDE1,3:R3-6:R3$$$",
            cyclic=True,
            target=r_lp["name"],
            side="right",
            title="Cyclic Disulfide",
        )
        self.assertTrue(r_cp["ok"])
        self.assertTrue(r_cp["cyclic"])
        self.assertEqual(r_cp["disulfides"], [(3, 6)])

        r_nn = build_cyclic_or_helm_peptide(
            wb,
            "Ac-D-Ala-Aib-Cys-PEG4-Cys-MMAE",
            cyclic=False,
            disulfides=[(4, 6)],
            target=r_cp["name"],
            side="bottom",
            title="ADC Payload Chain",
        )
        self.assertTrue(r_nn["ok"])
        self.assertEqual(r_nn["monomer_count"], 7)

        with tempfile.TemporaryDirectory() as td:
            out = LiveCanvas(_wb=wb).export(Path(td) / "bio", formats=("svg", "png"))
            self.assertGreater(Path(out["svg"]).stat().st_size, 1500)
            self.assertGreater(Path(out["png"]).stat().st_size, 4000)

    def test_04_dispatch_discover_cs_do_budgets_and_manifest(self) -> None:
        for op in ("import_cif", "import_pdb", "hrms_plot", "chiral_hplc", "spectrum_plot", "ligand_interaction", "cyclic_peptide"):
            self.assertIn(op, SUPPORTED_GESTURE_OPS)

        for q, expected in (
            ("单晶 CIF ORTEP", "import_cif"),
            ("PDB 配体", "import_pdb"),
            ("HRMS 同位素峰簇", "hrms_plot"),
            ("手性 HPLC ee", "chiral_hplc"),
            ("IR 红外 光谱", "spectrum_plot"),
            ("蛋白 配体 相互作用 LigPlot", "ligand_interaction"),
            ("环肽 二硫键 HELM", "cyclic_peptide"),
        ):
            d = discover_capabilities(q)
            ops = [m["op"] for m in d.get("matches") or []]
            self.assertIn(expected, ops, f"Query {q!r} missed {expected!r}; got {ops}")

        with tempfile.TemporaryDirectory() as td:
            cif_p = Path(td) / "pd.cif"
            cif_p.write_text(_SAMPLE_CIF, encoding="utf-8")
            doc_p = Path(td) / "v089.csmith.json"
            r = run_action_script(
                f"""
new paper
cif "{cif_p}" style=ortep at=0,0
hrmsplot Brc1ccccc1 adduct=M+H measured=156.9650 at=12,0
hplc h1 rt1=10.5 rt2=14.2 ee=95 title="OD-H" at=24,0
spectrum ir s_ir title="FT-IR" at=0,10
cycpep "Ac-D-Ala-Cys-Phe-Cys-NH2" cyclic=true ss=3-5 at=14,10
""",
                doc_path=doc_p,
                use_local_prefs=False,
            )
            self.assertTrue(r["ok"], r.get("error"))
            self.assertGreaterEqual(r["actions_run"], 6)

            g = dispatch_core_gesture(
                {"op": "ligand_interaction", "smiles": "Oc1ccccc1", "interactions": [{"residue": "Ser120", "kind": "hbond", "dist": "2.9 Å"}], "at_bl": [26, 10]},
                doc_path=doc_p,
            )
            self.assertTrue(g["ok"])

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
        self.assertGreaterEqual(manifest["compiled_module_count"], 51)


if __name__ == "__main__":
    unittest.main()
