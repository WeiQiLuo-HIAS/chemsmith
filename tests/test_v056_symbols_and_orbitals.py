"""Regression tests for ChemSmith v0.5.6: BL/LW-scaled LonePair & Electron symbols, shaded/double-lobe Orbital clouds, native Mol.decorate, and anti-shortcut lint."""

from __future__ import annotations

import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith import __version__
from chemsmith.canvas.vector_doc import VDot, VOrbital, cdxml_to_vector_doc
from chemsmith.gates.geometry_gate import run_geometry_gate
from chemsmith.render.svg_renderer import render_svg
from chemsmith.workbench import Canvas, Mol


class TestV056SymbolsAndOrbitals(unittest.TestCase):
    def test_01_version_is_0_5_x(self) -> None:
        self.assertGreaterEqual(tuple(int(x) for x in __version__.split(".")[:2]), (0, 5))

    def test_02_lonepair_and_electron_scale_with_bond_length_and_line_width(self) -> None:
        """LonePair and Electron dot radii scale proportionally with document BondLength/LineWidth (never needle-tiny at BL=25.2)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdp = Path(tmp)
            p_big = tdp / "big_bl.cdxml"
            p_acs = tdp / "acs_bl.cdxml"

            def _write_probe(path: Path, bl: float, lw: float) -> None:
                path.write_text(
                    f"""<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="{bl:.2f}" LineWidth="{lw:.2f}" LabelSize="12.0">
  <colortable>
    <color r="1" g="1" b="1"/><color r="0" g="0" b="0"/>
    <color r="0.49" g="0.23" b="0.93"/>
  </colortable>
  <page id="1" Width="300" Height="200">
    <fragment id="2"><n id="10" p="100 100"/><n id="11" p="{100 + bl:.2f} 100"/><b id="12" B="10" E="11"/></fragment>
    <graphic id="20" Z="10" GraphicType="Symbol" SymbolType="LonePair" BoundingBox="100 88 106 88" color="4"/>
    <graphic id="21" Z="11" GraphicType="Symbol" SymbolType="Electron" BoundingBox="130 88 134 92" color="4"/>
  </page>
</CDXML>
""",
                    encoding="utf-8",
                )

            _write_probe(p_big, 25.2, 1.59)
            _write_probe(p_acs, 14.4, 0.60)

            dots_big = [it for it in cdxml_to_vector_doc(p_big).items if isinstance(it, VDot)]
            dots_acs = [it for it in cdxml_to_vector_doc(p_acs).items if isinstance(it, VDot)]
            self.assertEqual(len(dots_big), 3)
            self.assertEqual(len(dots_acs), 3)
            # At BL=25.2 / LW=1.59, LonePair dots (~1.95 pt) and Electron dot (~2.07 pt) are bold and well-proportioned
            lp_r_big = min(d.r for d in dots_big)
            el_r_big = max(d.r for d in dots_big)
            self.assertGreaterEqual(lp_r_big, 1.85)
            self.assertGreaterEqual(el_r_big, 1.95)
            self.assertGreater(lp_r_big, max(d.r for d in dots_acs))

    def test_03_orbital_shaded_double_lobe_empty_svg_png_and_native_decorate_roundtrip(self) -> None:
        """Mol.decorate emits native Symbol/Orbital elements (carbene, lone_pair, radical, p_shaded, lobe) with SVG gradients, PNG rendering, and byte-exact .csmith.json round-trip."""
        with tempfile.TemporaryDirectory() as tmp:
            tdp = Path(tmp)
            base = Mol.stamp("beta-D-Glcp", protect="Bn", subs={"C1": "OMe"}, style_pack="thesis_clean")
            m_carb = base.clone().clear_site("C1").decorate("C1", "carbene", color="#2563EB")
            m_p = base.clone().decorate("C1", "p_shaded", pos="above", color="#0D9488").decorate("C1", "radical", pos="above", color="#DC2626")
            m_empty = base.clone().clear_site("C1").decorate("C1", "lobe", color="#475569")

            cv = Canvas(preset="paper", bond_length=25.2, line_width=1.59)
            h1 = cv.place(m_carb, at=(80, 140), name="carbene")
            h2 = cv.place(m_p, right_of=h1, gap=55, name="p_rad")
            cv.place(m_empty, right_of=h2, gap=55, name="empty_lobe")

            out_cdxml = tdp / "reactive.cdxml"
            res = cv.save(out_cdxml, emit_cdx=False, emit_png=True, emit_svg=True, emit_doc=True)
            self.assertTrue(res["ok"])
            self.assertTrue(Path(res["png"]).is_file())
            self.assertTrue(Path(res["svg"]).is_file())

            # Verify native CDXML GraphicType='Symbol' and GraphicType='Orbital' (zero fake ':'/'•' <t> text!)
            root = ET.fromstring(out_cdxml.read_text(encoding="utf-8"))
            sym_types = {g.attrib.get("SymbolType") for g in root.findall(".//graphic[@GraphicType='Symbol']")}
            orb_types = {g.attrib.get("OrbitalType") for g in root.findall(".//graphic[@GraphicType='Orbital']")}
            self.assertIn("LonePair", sym_types)
            self.assertIn("Electron", sym_types)
            self.assertIn("lobeShaded", orb_types)
            self.assertIn("pShaded", orb_types)
            self.assertIn("lobe", orb_types)

            # Verify VectorDoc orbital flags and SVG radialGradient + empty fill="none"
            vdoc = cdxml_to_vector_doc(out_cdxml)
            orbs = [it for it in vdoc.items if isinstance(it, VOrbital)]
            self.assertEqual(len(orbs), 3)
            self.assertTrue(any(o.shaded and not o.double_lobe for o in orbs))
            self.assertTrue(any(o.shaded and o.double_lobe for o in orbs))
            self.assertTrue(any(o.fill is None and not o.shaded for o in orbs))
            svg_txt = Path(res["svg"]).read_text(encoding="utf-8")
            self.assertIn("radialGradient", svg_txt)
            self.assertIn('fill="none"', svg_txt)

            # Byte-identical .csmith.json round-trip
            cv_rt = Canvas.from_doc(tdp / "reactive.csmith.json")
            self.assertEqual(cv_rt.to_cdxml_text()[0], out_cdxml.read_text(encoding="utf-8"))

    def test_04_anti_shortcut_lint_warns_on_floating_colon_or_bullet_near_atom(self) -> None:
        """Geometry gate warns when floating ':' or '•' text is placed beside a molecule atom instead of native Symbol elements."""
        with tempfile.TemporaryDirectory() as tmp:
            tdp = Path(tmp)
            cv = Canvas(preset="paper")
            h = cv.place(Mol.stamp("pyranose_4c1"), at=(100, 140), name="m1")
            c1x, c1y = h.site("C1")
            cv.text(":", at=(c1x + 8.0, c1y + 4.0))
            out_p = tdp / "lint.cdxml"
            res = cv.save(out_p, emit_cdx=False, emit_png=False)
            codes = [w.get("code") for w in (res.get("gate2") or {}).get("warnings", [])]
            self.assertIn("text_pseudo_electronic_symbol", codes)


if __name__ == "__main__":
    unittest.main()
