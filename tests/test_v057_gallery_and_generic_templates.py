"""Regression tests for ChemSmith v0.5.7:
1. Bare 5/6-ring oxocarbenium SMILES strictly respect explicit conformers (4H3, 3H4, 3E, etc.).
2. generic_haworth oxocarbenium attaches explicit anomeric_group (e.g. CH2E) and shifts counterion cleanly.
3. First-class one-line generic (OPG)n templates (4C1, exo/endo-glycal, 4H3/3H4/4H3_sideon/3E oxocarbeniums,
   anomeric radicals & carbenes, truncated Haworth oxo) + concrete pg='Bn'|'Ac' + lossless page-level CirclePlus/Line extraction.
4. Built-in Visual Template Gallery PNG sheets, CLI `chemsmith gallery`, MCP `chem_catalog(section='gallery')`,
   and verbatim literal text rendering (`Canvas.text(..., literal=True)`).
"""

from __future__ import annotations

import json
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from chemsmith.cli import main as cli_main
from chemsmith.core.ir import DisplayIntent, ir_from_generic_haworth, ir_from_smiles
from chemsmith.io.cdxml_writer import scene_to_cdxml_text
from chemsmith.layout import assemble_scene
from chemsmith.mcp_server import dispatch_tool
from chemsmith.workbench import (
    Canvas,
    Mol,
    generate_template_gallery,
    get_builtin_gallery_paths,
)


class TestV057GalleryAndGenericTemplates(unittest.TestCase):
    def test_01_bare_ring_respects_explicit_4h3_and_3e_conformers(self) -> None:
        # Unhydroxylated pyranosyl oxocarbenium with explicit conformer="4H3" MUST stay 4H3 + CirclePlus
        m_pyr = Mol.stamp("CC1=[O+]CCCC1", conformer="4H3")
        insp_pyr = m_pyr.inspect()
        self.assertTrue(
            any(s.get("conformer") == "4H3" for s in insp_pyr["scaffolds"]),
            f"Expected bare CC1=[O+]CCCC1 with conformer='4H3' to match pyranose 4H3, got: {insp_pyr}",
        )
        sym_types = [d.get("symbol_type") for d in m_pyr._decorations if d.get("kind") == "symbol"]
        self.assertIn("CirclePlus", sym_types, "Mol.stamp must preserve page-level CirclePlus on oxocarbenium O5+")

        # Unhydroxylated furanosyl oxocarbenium with explicit conformer="3E" MUST match furanose scaffold
        ir_fur = ir_from_smiles("CC1=[O+]CCC1")
        sc_fur = assemble_scene([ir_fur], intent=DisplayIntent.from_dict({"conformer": "3E", "scene": {"kind": "single"}}))
        self.assertEqual(len(sc_fur.molecules), 1)
        matched_plugins = [sm.plugin_name for sm in (sc_fur.molecules[0].scaffold_matches or ())]
        self.assertIn("furanose", matched_plugins)

    def test_02_generic_haworth_oxo_attaches_anomeric_group_and_workbench_stamp(self) -> None:
        ir_gh = ir_from_generic_haworth(
            {
                "variant": "oxocarbenium",
                "pg_label": "(OPG)n",
                "anomeric_group": "CH2E",
                "circled_charge": True,
                "counterion": "OTf-",
            }
        )
        sc_gh = assemble_scene([ir_gh], intent=DisplayIntent.from_dict({"scene": {"kind": "single"}}))
        cdxml_gh = scene_to_cdxml_text(sc_gh)
        root_gh = ET.fromstring(cdxml_gh)
        node_texts = ["".join(s.text or "" for s in t.findall("s")) for t in root_gh.findall(".//fragment/n/t")]
        self.assertIn("CH2E", node_texts, f"Expected CH2E attached on generic_haworth oxo, found: {node_texts}")
        self.assertIn("CirclePlus", cdxml_gh)

        # One-line Workbench stamp preserves wavy left scission line, CirclePlus, and CH2E
        m_gh = Mol.stamp("generic_haworth_oxo", c1="CH2E")
        kinds = {d.get("kind") for d in m_gh._decorations}
        self.assertIn("line", kinds, "Expected left wavy scission line decoration on generic_haworth_oxo")
        self.assertIn("symbol", kinds, "Expected CirclePlus symbol decoration on generic_haworth_oxo")
        with tempfile.TemporaryDirectory(prefix="cs_v057_gh_") as tmpd:
            out_cdxml = Path(tmpd) / "gh_oxo.cdxml"
            cv = Canvas(preset="paper", use_local_prefs=False)
            cv.place(m_gh, align_cx=150.0, align_y=120.0)
            res = cv.save(out_cdxml, emit_cdx=False, emit_png=False, emit_doc=True)
            self.assertTrue(res["gate2"]["ok"], f"generic_haworth_oxo Gate 2 failed: {res['gate2']}")
            doc_p = Path(res["doc"])
            cv2 = Canvas.from_doc(doc_p)
            out_cdxml2 = Path(tmpd) / "gh_oxo_rt.cdxml"
            cv2.save(out_cdxml2, emit_cdx=False, emit_png=False)
            self.assertEqual(out_cdxml.read_text(encoding="utf-8"), out_cdxml2.read_text(encoding="utf-8"))

    def test_03_generic_opg_one_line_templates_and_concrete_pg(self) -> None:
        cases = [
            Mol.stamp("generic_pyranose_4c1", c1="OABz", c1_dir="wavy"),
            Mol.stamp("generic_exo_glycal"),
            Mol.stamp("generic_endo_glycal"),
            Mol.stamp("generic_4h3_oxo"),
            Mol.stamp("generic_4h3_oxo", c1="CH2E"),
            Mol.stamp("generic_3h4_oxo"),
            Mol.stamp("generic_4h3_sideon_oxo"),
            Mol.stamp("generic_furanose_oxo"),
            Mol.stamp("generic_c1_radical"),
            Mol.stamp("generic_c1_radical", c1="CH2E"),
            Mol.stamp("generic_c1_carbene"),
            Mol.stamp("oxo_4h3", pg="Bn"),
            Mol.stamp("oxo_4h3", pg="Ac"),
        ]
        # Verify concrete pg="Bn" / pg="Ac" on oxo_4h3 preserves real ring substituents AND CirclePlus
        m_bn = cases[-2]
        bn_labels = [
            "".join(sp.text for sp in (nd.get("label_spans") or ()))
            for nd in m_bn._nodes.values()
        ]
        self.assertGreaterEqual(sum(1 for lb in bn_labels if lb in ("OBn", "BnO")), 3)
        self.assertIn("CirclePlus", [d.get("symbol_type") for d in m_bn._decorations if d.get("kind") == "symbol"])

        m_ac = cases[-1]
        ac_labels = [
            "".join(sp.text for sp in (nd.get("label_spans") or ()))
            for nd in m_ac._nodes.values()
        ]
        self.assertGreaterEqual(sum(1 for lb in ac_labels if lb in ("OAc", "AcO")), 3)

        # Render all 13 in one canvas and confirm Gate 2 reports 0 errors
        with tempfile.TemporaryDirectory(prefix="cs_v057_gen_") as tmpd:
            cv = Canvas(preset="paper", use_local_prefs=False)
            for idx, mol in enumerate(cases):
                r, c = divmod(idx, 4)
                cv.place(mol, align_cx=150.0 + c * 250.0, align_y=120.0 + r * 190.0)
            res = cv.save(Path(tmpd) / "all_generic.cdxml", emit_cdx=False, emit_png=False)
            self.assertEqual(res["gate2"]["error_count"], 0, f"Unexpected Gate 2 errors: {res['gate2']['errors']}")

    def test_04_visual_template_gallery_builtin_cli_mcp_and_literal_text(self) -> None:
        # 1. Built-in pre-rendered gallery sheets exist & are fast to look up
        builtin = get_builtin_gallery_paths(ensure_exists=True)
        self.assertTrue(builtin["ok"])
        self.assertEqual(builtin["source"], "builtin")
        self.assertEqual(len(builtin["images"]), 2)
        for img in builtin["images"]:
            p = Path(img["png"])
            self.assertTrue(p.is_file() and p.stat().st_size > 10_000, f"Missing/empty gallery PNG: {p}")

        # 2. MCP chem_catalog(section="gallery") & section="templates" expose visual_gallery
        cat_gal = dispatch_tool("chem_catalog", {"section": "gallery"})
        self.assertTrue(cat_gal.get("ok"))
        self.assertEqual(len(cat_gal.get("images") or []), 2)

        cat_tpl = dispatch_tool("chem_catalog", {"section": "templates"})
        self.assertTrue(cat_tpl.get("ok"))
        self.assertIn("visual_gallery", cat_tpl)
        self.assertIn("generic_4h3_oxo", cat_tpl["workbench_templates"])
        self.assertIn("generic_c1_carbene", cat_tpl["workbench_templates"])

        # 3. Literal text preserves underscores verbatim (no subscript swallowing on code snippets)
        with tempfile.TemporaryDirectory(prefix="cs_v057_lit_") as tmpd:
            cv = Canvas(preset="paper", use_local_prefs=False)
            code_line = 'Mol.stamp("generic_4h3_oxo", c1="CH2E")'
            cv.text(code_line, at=(80.0, 60.0), just="Left", size=10.0, literal=True)
            out_cdxml = Path(tmpd) / "lit.cdxml"
            cv.save(out_cdxml, emit_cdx=False, emit_png=False)
            root = ET.fromstring(out_cdxml.read_text(encoding="utf-8"))
            s_elems = root.findall(".//page/t/s")
            self.assertEqual(len(s_elems), 1)
            self.assertEqual(s_elems[0].text, code_line)
            self.assertEqual(s_elems[0].attrib.get("face", "0"), "0")

            # 4. On-demand gallery regeneration + CLI subcommand work cleanly with 0 Gate 2 errors
            gal_out = Path(tmpd) / "gallery_build"
            gen = generate_template_gallery(gal_out, width_px=1200)
            self.assertTrue(gen["ok"])
            self.assertEqual(len(gen["images"]), 2)
            for item in gen["images"]:
                self.assertTrue(Path(item["png"]).is_file())
                self.assertEqual(item["gate2"]["error_count"], 0, f"Gallery Gate 2 errors: {item['gate2']}")

            rc = cli_main(["gallery", "--json"])
            self.assertEqual(rc, 0)


if __name__ == "__main__":
    unittest.main()
