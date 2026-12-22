"""ChemSmith Pro v0.9.1 Verification Suite:
Multi-Page Documents (with Real Multi-Page PDF Export), True Semantic Layer Visibility/Locking,
Offline Edge-Safe White-Matte Background Removal & Desktop UX Wiring.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from PIL import Image, ImageDraw

os.environ["CHEMSMITH_DISABLE_IPC"] = "1"
os.environ["QT_QPA_PLATFORM"] = "offscreen"

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from chemsmith.core_dispatch import SUPPORTED_GESTURE_OPS, dispatch_core_gesture
from chemsmith.discover import discover_capabilities
from chemsmith.image_matte import remove_image_background
from chemsmith.live import Canvas as LiveCanvas, Mol as LiveMol, get_guide_text
from chemsmith.pages_and_layers import manage_layers, manage_pages
from chemsmith.top_journal_primitives import make_vector_text, register_canvas_item
from chemsmith.workbench.canvas import Canvas, _BoxItem
from chemsmith.workbench.mol import Mol


class TestV091PagesLayersMatteUX(unittest.TestCase):
    def test_01_multipage_switch_and_real_pdf_export(self) -> None:
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("c1ccccc1"), at=(0.0, 0.0), name="p1_benz")

        r_add = manage_pages(wb, "add", title="Scheme 2")
        self.assertTrue(r_add["ok"])
        self.assertEqual(r_add["active_index"], 1)
        self.assertEqual(len(wb._items), 0)  # Fresh blank page 2

        wb.place(Mol.stamp("CCO"), at=(0.0, 0.0), name="p2_etoh")
        wb.place(Mol.stamp("CC(=O)O"), at=(160.0, 0.0), name="p2_acoh")

        # Switch back to Page 1 -> must restore p1_benz without leaking Page 2 items
        r_sw0 = manage_pages(wb, "switch", page_index=0)
        self.assertTrue(r_sw0["ok"])
        self.assertEqual([it.name for it in wb._items], ["p1_benz"])

        r_list = manage_pages(wb, "list")
        self.assertEqual(r_list["page_count"], 2)
        self.assertEqual(r_list["pages"][0]["item_count"], 1)
        self.assertEqual(r_list["pages"][1]["item_count"], 2)

        with tempfile.TemporaryDirectory() as td:
            pdf_p = Path(td) / "si_multipage.pdf"
            r_pdf = manage_pages(wb, "export_pdf", out_pdf_path=pdf_p, width_px=900)
            self.assertTrue(r_pdf["ok"])
            self.assertEqual(r_pdf["page_count"], 2)
            self.assertTrue(pdf_p.is_file())
            self.assertTrue(r_pdf.get("vector"))
            self.assertTrue(r_pdf.get("searchable_text"))
            self.assertTrue(pdf_p.read_bytes().startswith(b"%PDF-"))
            self.assertGreater(pdf_p.stat().st_size, 1000)

    def test_02_semantic_layers_true_hide_restore_and_lock(self) -> None:
        wb = Canvas(preset="paper")
        wb.place(Mol.stamp("c1ccccc1O"), at=(0.0, 0.0), name="phenol")
        ti = make_vector_text("Compound 1", 0.0, 60.0, size=10.5, bold=True)
        ti.name = "lbl1"
        register_canvas_item(wb, ti)
        bx = _BoxItem(-40, -40, 40, 40, fill="#DBEAFE", fill_opacity=0.2, border="#2563EB", name="hl_box")
        register_canvas_item(wb, bx, to_back=True)

        # Hide highlights & annotations -> must truly disappear from live items!
        r_h1 = manage_layers(wb, "set_visible", layer="highlights", visible=False)
        r_h2 = manage_layers(wb, "set_visible", layer="annotations", visible=False)
        self.assertEqual(r_h1["affected_count"], 1)
        self.assertEqual(r_h2["affected_count"], 1)
        self.assertEqual([it.name for it in wb._items], ["phenol"])

        # Restore both -> lossless roundtrip
        manage_layers(wb, "set_visible", layer="highlights", visible=True)
        manage_layers(wb, "set_visible", layer="annotations", visible=True)
        self.assertEqual(set(it.name for it in wb._items), {"phenol", "lbl1", "hl_box"})

        # Lock structures layer
        r_lk = manage_layers(wb, "set_locked", layer="structures", locked=True)
        self.assertEqual(r_lk["affected_count"], 1)
        self.assertIn("locked", wb._by_name["phenol"].tags)

    def test_03_edge_safe_white_background_cutout_preserves_interior_white(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            src = Path(td) / "white_pill.png"
            out = Path(td) / "white_pill_nobg.png"
            home = Path(td) / "home"

            # Create a 120x120 white canvas with a closed dark outline enclosing a PURE WHITE interior!
            im = Image.new("RGB", (120, 120), (255, 255, 255))
            dr = ImageDraw.Draw(im)
            dr.ellipse((24, 24, 96, 96), fill=(255, 255, 255), outline=(20, 40, 160), width=6)
            im.save(src)

            res = remove_image_background(src, out_path=out, autocrop=False, save_to_vault_alias="clean_pill", home=home)
            self.assertTrue(res["ok"])
            self.assertTrue(out.is_file())
            self.assertIsNotNone(res["vault_asset"])

            with Image.open(out) as check_im:
                rgba = check_im.convert("RGBA")
                # Outer corner MUST be fully transparent (alpha == 0)
                self.assertEqual(rgba.getpixel((2, 2))[3], 0)
                # Interior white center inside the dark ring MUST stay fully opaque (alpha == 255)!
                self.assertEqual(rgba.getpixel((60, 60))[3], 255)

    def test_04_dispatch_discover_budgets_and_57_pro_modules(self) -> None:
        for op in ("pages", "layers", "remove_bg"):
            self.assertIn(op, SUPPORTED_GESTURE_OPS)

        for q, expected in (
            ("多页 PDF 文档", "pages"),
            ("图层 隐藏 锁定", "layers"),
            ("去白底 抠图 透明", "remove_bg"),
        ):
            d = discover_capabilities(q)
            ops = [m["op"] for m in d.get("matches") or []]
            self.assertIn(expected, ops, f"Query {q!r} missed {expected!r}; got {ops}")

        with tempfile.TemporaryDirectory() as td:
            doc_p = Path(td) / "mp.csmith.json"
            r1 = dispatch_core_gesture({"op": "pages", "action": "add", "title": "Page 2"}, doc_path=doc_p)
            self.assertTrue(r1["ok"])
            r2 = dispatch_core_gesture({"op": "layers", "action": "list"}, doc_path=doc_p)
            self.assertTrue(r2["ok"])
            self.assertGreaterEqual(len(r2["layers"]), 4)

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
        self.assertGreaterEqual(manifest["compiled_module_count"], 57)


if __name__ == "__main__":
    unittest.main()
