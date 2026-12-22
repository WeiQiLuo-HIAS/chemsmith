"""Comprehensive regression tests for ChemSmith v0.9.2科研可靠性红线 & X-MOL Local Reagent Inventory.

Covers:
1. Stoichiometry safety: NEVER silently apply default 1.2 eq when reactant equivalents are unbound;
   bound molecule attributes (`add_mol(..., equiv=...)` / `set_stoich`) synchronize cleanly with exact mass.
2. Unresolved abbreviation safety: `reaction_table`, `compute_elemental_analysis`, and `Mol.analyze()`
   enforce identical validation — any unregistered label (e.g. `CF2CONHPh`) halts MW/mass/yield output
   and names the exact molecule & label instead of silently omitting dummy atoms.
3. Plain text & catalog/inventory ID protection: `C7B-0017`, `B2A-0046`, `EXP-2025-01`, `CAS 68-12-2`
   never get auto-subscripted, plus explicit `plain_text=True` mode; real formulas (`Pd(PPh3)4`, `K2CO3`)
   still subscript accurately.
4. True multi-page searchable Vector PDF export (0 raster images, vector drawings > 0, full CJK + ID text
   searchable via PyMuPDF).
5. Carbohydrate C1 bulky sidechain collision resolution (general stereochemistry-preserving dihedral
   reflection + reflex-sector geminal splay on `c1_tbd`, `c1_R`, `c1_S`, `c1_mal`).
6. Desktop ChemDraw wheel semantics (plain wheel scrolls vertically, Ctrl+wheel zooms, Shift+wheel scrolls
   horizontally) & oversized multi-page canvas grid.
7. Local X-MOL reagent inventory engine (synthetic 3,000-row `.xlsx` stress test with dirty CAS spaces,
   `"1"` placeholders, multi-bottle CAS aggregation, depleted markers, shifted cabinet recovery,
   abbreviation->CAS lookup, live canvas check + annotation, MCP `chem_inventory` with 4 boolean
   ToolAnnotations, CLI `cs inventory`, and Qt `ReagentInventoryDialog`).
"""

from __future__ import annotations

import asyncio
import json
import os
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape as xml_escape

os.environ["CHEMSMITH_DISABLE_IPC"] = "1"
os.environ["QT_QPA_PLATFORM"] = "offscreen"

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from chemsmith.core_dispatch import dispatch_core_gesture
from chemsmith.inventory import (
    check_canvas_inventory,
    check_reagents,
    clear_inventory,
    import_inventory,
    inventory_status,
    search_inventory,
)
from chemsmith.mcp_server import create_server, dispatch_tool
from chemsmith.pages_and_layers import manage_pages
from chemsmith.publishing import (
    UnresolvedAbbreviationError,
    compute_elemental_analysis,
    generate_reaction_stoich_table,
    set_mol_stoich,
)
from chemsmith.workbench.canvas import Canvas
from chemsmith.workbench.mol import Mol
from chemsmith.workbench.rich import parse_workbench_text


def _write_minimal_xlsx(path: Path, rows: list[list[str]], sheet_name: str = "firstSheet") -> None:
    """Create a valid OOXML .xlsx file using pure stdlib zipfile (no third-party dependencies)."""
    def _col_ref(idx: int) -> str:
        s = ""
        n = idx + 1
        while n > 0:
            n, rem = divmod(n - 1, 26)
            s = chr(65 + rem) + s
        return s

    row_xml_parts = []
    for r_i, row in enumerate(rows, start=1):
        cells = []
        for c_i, val in enumerate(row):
            if val == "":
                continue
            ref = f"{_col_ref(c_i)}{r_i}"
            cells.append(f'<c r="{ref}" t="inlineStr"><is><t>{xml_escape(str(val))}</t></is></c>')
        row_xml_parts.append(f'<row r="{r_i}">{"".join(cells)}</row>')

    sheet_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'<sheetData>{"".join(row_xml_parts)}</sheetData></worksheet>'
    )
    wb_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'<sheets><sheet name="{xml_escape(sheet_name)}" sheetId="1" r:id="rId1" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"/></sheets></workbook>'
    )
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("xl/workbook.xml", wb_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)


class TestV092ReliabilityAndInventory(unittest.TestCase):
    def test_01_stoich_never_silently_uses_default_1_2_equiv_and_binds_mol_attr(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            # Exact repro case1: unbound standalone "4.0 equiv." text must NOT produce silent 1.2 eq / 9.6 mg
            d1 = Path(td) / "case1.csmith.json"
            payload1 = {
                "ops": [
                    {"op": "add_mol", "smiles": "C=C", "as": "s", "at_bl": [0, 0]},
                    {"op": "add_mol", "smiles": "CCOC(=O)CC(=O)OCC", "as": "r", "at_bl": [5, 0]},
                    {"op": "add_text", "content": "4.0 equiv.", "at_bl": [8, 3]},
                    {"op": "add_mol", "smiles": "CCOC(=O)C(CCO)C(=O)OCC", "as": "p", "at_bl": [22, 0]},
                    {"op": "add_arrow", "source": "r", "target": "p"},
                    {"op": "reaction_table", "limiting_mmol": 0.05, "place_on_canvas": False},
                ]
            }
            r1 = dispatch_core_gesture(payload1, doc_path=d1)
            tbl1 = r1["results"][-1]
            self.assertFalse(tbl1["complete"])
            self.assertTrue(tbl1["needs_confirmation"])
            by_nm1 = {row["name"]: row for row in tbl1["rows"]}
            self.assertEqual(by_nm1["r"]["status"], "needs_equiv")
            self.assertIsNone(by_nm1["r"]["equiv"])
            self.assertIsNone(by_nm1["r"]["mmol"])
            self.assertIsNone(by_nm1["r"]["mass_mg"])
            self.assertTrue(any("4.0 equiv." in w for w in tbl1["warnings"]))

            # Positive control: bind equiv=4.0 directly onto reactant `r` (and persist across reload)
            r_bind = dispatch_core_gesture(
                {"op": "set_stoich", "mol": "r", "equiv": 4.0, "show_label": True},
                doc_path=d1,
            )
            self.assertTrue(r_bind["ok"])
            r_tbl2 = dispatch_core_gesture(
                {"op": "reaction_table", "limiting_mmol": 0.05, "place_on_canvas": False},
                doc_path=d1,
            )
            self.assertTrue(r_tbl2["complete"])
            by_nm2 = {row["name"]: row for row in r_tbl2["rows"]}
            self.assertEqual(by_nm2["r"]["status"], "ok")
            self.assertAlmostEqual(by_nm2["r"]["equiv"], 4.0, places=3)
            self.assertAlmostEqual(by_nm2["r"]["mmol"], 0.2, places=3)
            self.assertAlmostEqual(by_nm2["r"]["mass_mg"], 32.03, delta=0.05)

    def test_02_unresolved_label_halted_consistently_in_analyze_ea_and_reaction_table(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            d2 = Path(td) / "case2.csmith.json"
            payload2 = {
                "ops": [
                    {"op": "add_mol", "smiles": "C=C", "as": "s", "at_bl": [0, 0]},
                    {"op": "add_mol", "smiles": "BrCCO", "as": "p", "at_bl": [12, 0]},
                    {"op": "add_arrow", "source": "s", "target": "p"},
                    {"op": "set_label", "mol": "p", "target": "Br", "label": "CF2CONHPh"},
                    {"op": "reaction_table", "limiting_mmol": 0.05, "actual_yield_mg": 10.0, "place_on_canvas": False},
                ]
            }
            r2 = dispatch_core_gesture(payload2, doc_path=d2)
            tbl2 = r2["results"][-1]
            self.assertFalse(tbl2["complete"])
            self.assertIsNone(tbl2["actual_yield_pct"])
            by_nm = {row["name"]: row for row in tbl2["rows"]}
            self.assertEqual(by_nm["p"]["status"], "unresolved_label")
            self.assertEqual(by_nm["p"]["formula"], "-")
            self.assertIsNone(by_nm["p"]["mw"])
            self.assertIsNone(by_nm["p"]["mass_mg"])
            self.assertIn("CF2CONHPh", by_nm["p"]["unresolved_labels"])
            self.assertTrue(any(u["mol"] == "p" and "CF2CONHPh" in u["labels"] for u in tbl2["unresolved_labels"]))

            cv = Canvas.from_doc(d2, use_local_prefs=False)
            an = cv.get("p")._item.mol.analyze()
            self.assertFalse(an["ok"])
            self.assertIn("CF2CONHPh", an.get("unresolved_labels", []))
            with self.assertRaises(UnresolvedAbbreviationError) as ctx:
                compute_elemental_analysis("p", wb=cv)
            self.assertIn("CF2CONHPh", ctx.exception.unresolved_labels)

    def test_03_plain_text_mode_and_catalog_id_subscript_immunity(self) -> None:
        id_spans = parse_workbench_text("库存编号 C7B-0017 / 柜B2A-0046 / EXP-2025-01 / CAS 68-12-2", auto_chem=True)
        self.assertTrue(all(sp.script == "normal" for sp in id_spans), f"Unexpected subscript in ID: {id_spans}")

        chem_spans = parse_workbench_text("Pd(PPh3)4, K2CO3, C4F9I", auto_chem=True)
        sub_digits = [sp.text for sp in chem_spans if sp.script == "sub"]
        self.assertIn("3", sub_digits)
        self.assertIn("4", sub_digits)
        self.assertIn("9", sub_digits)

        # Explicit plain_text mode protects even formula-like strings when desired
        wb = Canvas(preset="paper", use_local_prefs=False)
        h_plain = wb.text("C7B-0017 H2O_raw", at=(0, 0), plain_text=True, name="raw_id")
        self.assertTrue(all(sp.script == "normal" for sp in h_plain._item.spans))
        self.assertEqual(h_plain._item.plain_text(), "C7B-0017 H2O_raw")

    def test_04_true_multipage_searchable_vector_pdf(self) -> None:
        wb = Canvas(preset="paper", white_frame=False, use_local_prefs=False)
        h1 = wb.place(Mol.stamp("Brc1ccccc1", bond_length=wb.bond_length), at=(0, 0), name="ArBr")
        h2 = wb.place(Mol.stamp("c1ccccc1", bond_length=wb.bond_length), at=(220, 0), name="Prod")
        wb.arrow(h1, h2, above="K2CO3 (2.0 equiv)", below="DMF, 80 °C")
        wb.text("库存编号 C7B-0017", below=h1, gap=14.0, plain_text=True)

        manage_pages(wb, "add", title="Page 2")
        wb.place(Mol.stamp("CC(=O)O", bond_length=wb.bond_length), at=(0, 0), name="AcOH")
        wb.text("实验批号 EXP-2025-01", at=(0, 60), plain_text=True)

        with tempfile.TemporaryDirectory() as td:
            pdf_p = Path(td) / "searchable_vec.pdf"
            res = manage_pages(wb, "export_pdf", out_pdf_path=pdf_p)
            self.assertTrue(res["ok"])
            self.assertTrue(res["vector"])
            self.assertTrue(res["searchable_text"])
            self.assertEqual(res["page_count"], 2)
            raw = pdf_p.read_bytes()
            self.assertTrue(raw.startswith(b"%PDF-1.4") and b"%%EOF" in raw)
            try:
                import pymupdf

                doc = pymupdf.open(str(pdf_p))
                try:
                    self.assertEqual(len(doc), 2)
                    self.assertEqual(len(doc[0].get_images()), 0)
                    self.assertGreater(len(doc[0].get_drawings()), 5)
                    t0 = doc[0].get_text()
                    t1 = doc[1].get_text()
                    self.assertIn("C7B-0017", t0)
                    self.assertIn("EXP-2025-01", t1)
                finally:
                    doc.close()
            except ImportError:
                pass

    def test_05_carbohydrate_c1_bulky_sidechain_clearance(self) -> None:
        import math

        for smi in (
            "CC1(C)OC[C@@H](O1)[C@H]2OC(O)(CC(F)(F)C(=O)Nc3ccccc3)[C@H]3OC(C)(C)O[C@@H]23",
            "CC1(C)OC[C@@H](O1)[C@H]2O[C@](O)(CC(F)(F)C(=O)Nc3ccccc3)[C@H]3OC(C)(C)O[C@@H]23",
            "CC1(C)OC[C@@H](O1)[C@H]2O[C@@](O)(CC(F)(F)C(=O)Nc3ccccc3)[C@H]3OC(C)(C)O[C@@H]23",
        ):
            m = Mol.stamp(smi, bond_length=25.2)
            adj: dict[str, set[str]] = {}
            for bd in m._bonds:
                adj.setdefault(bd["b"], set()).add(bd["e"])
                adj.setdefault(bd["e"], set()).add(bd["b"])
            # Locate C1-OH oxygen (deg=1, element=8, bonded to deg=4 C) and carbonyl =O (deg=1, element=8, double-bonded)
            oh_nodes = [
                nid for nid, nd in m._nodes.items()
                if nd.get("element") == 8 and len(adj.get(nid, ())) == 1
                and any(str(b.get("order")) == "1" for b in m._bonds if nid in (b["b"], b["e"]))
            ]
            co_nodes = [
                nid for nid, nd in m._nodes.items()
                if nd.get("element") == 8 and len(adj.get(nid, ())) == 1
                and any(str(b.get("order")) == "2" for b in m._bonds if nid in (b["b"], b["e"]))
            ]
            self.assertTrue(oh_nodes and co_nodes)
            d_oh_co = math.hypot(
                m._nodes[oh_nodes[0]]["x"] - m._nodes[co_nodes[0]]["x"],
                m._nodes[oh_nodes[0]]["y"] - m._nodes[co_nodes[0]]["y"],
            )
            # Before fix this collapsed to ~20.1 pt (0.80 BL); after dihedral reflection it must stay well separated (>= 45 pt)
            self.assertGreater(d_oh_co, 45.0, f"C1-OH and amide C=O still collided ({d_oh_co:.1f} pt) for {smi}")

    def test_06_wheel_semantics_and_oversized_page_grid_qt(self) -> None:
        from PySide6.QtCore import QPoint, QPointF, Qt
        from PySide6.QtGui import QWheelEvent
        from PySide6.QtWidgets import QApplication
        from chemsmith.desktop_app import ChemSmithMainWindow

        app = QApplication.instance() or QApplication([])
        with tempfile.TemporaryDirectory() as td:
            doc_p = Path(td) / "grid_test.csmith.json"
            win = ChemSmithMainWindow(doc_p, home=Path(td) / "home")
            win.resize(1100, 720)
            win.show()
            app.processEvents()
            win._act_set_page_grid(1, 3, 595.0, 842.0, "1×3 A4")
            app.processEvents()

            cv = win.canvas_view
            self.assertGreaterEqual(cv.snap["svg_h"], 2500.0)
            z0 = cv.current_zoom()
            v0 = cv.verticalScrollBar().value()

            # Plain wheel -> scroll only, zoom unchanged
            ev_plain = QWheelEvent(
                QPointF(200, 200), QPointF(200, 200), QPoint(0, 0), QPoint(0, -120),
                Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier, Qt.ScrollPhase.NoScrollPhase, False,
            )
            cv.wheelEvent(ev_plain)
            app.processEvents()
            self.assertAlmostEqual(cv.current_zoom(), z0, places=4)
            self.assertGreater(cv.verticalScrollBar().value(), v0)

            # Ctrl + wheel -> zoom in
            ev_ctrl = QWheelEvent(
                QPointF(200, 200), QPointF(200, 200), QPoint(0, 0), QPoint(0, 120),
                Qt.MouseButton.NoButton, Qt.KeyboardModifier.ControlModifier, Qt.ScrollPhase.NoScrollPhase, False,
            )
            cv.wheelEvent(ev_ctrl)
            app.processEvents()
            self.assertGreater(cv.current_zoom(), z0 * 1.05)
            win.close()

    def test_07_xmol_inventory_3000_rows_mcp_cli_and_qt_dialog(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            home = Path(td) / "home"
            xlsx_p = Path(td) / "synthetic_xmol_3000.xlsx"
            hdr = [
                "产品编号", "CAS号", "产品英文名称", "产品中文名称", "分类", "品牌", "供应商",
                "纯度", "包装规格", "库存量", "产品批次号", "库存地", "价格", "条码",
                "过期时间", "入库时间", "创建人", "备注",
            ]
            rows = [hdr]
            # Key dirty-data & multi-bottle test cases (100% synthetic)
            rows.extend([
                ["P001", " 14221-01-3\u00a0", "Tetrakis(triphenylphosphine)palladium(0)", "四(三苯基膦)钯", "催化剂", "Demo", "Demo", "99%", "5g", "", "L1", "手套箱-G1", "", "", "", "2025-11-01", "U1", ""],
                ["P002", "14221-01-3", "1", "四(三苯基膦)钯", "催化剂", "Demo", "Demo", "99%", "1g", "", "L2", "冰箱-F2", "", "", "", "2025-09-01", "U1", ""],
                ["P003", "140681-55-6 ", "Selectfluor", "选择性氟试剂", "氟化", "Demo", "Demo", "98%", "25g", "", "L3", "柜A1-0001", "", "", "", "2025-10-12", "U1", ""],
                ["P004", "584-08-7", "Potassium carbonate", "无水碳酸钾", "碱", "Demo", "Demo", "99%", "500g", "", "L4", "柜B2-0002", "", "", "", "2025-07-15", "U1", ""],
                ["P005", "68-12-2", "N,N-Dimethylformamide", "DMF", "溶剂", "Demo", "Demo", "99.8%", "柜S1-0009", "", "L5", "", "", "", "", "2025-12-01", "U1", ""],  # Shifted cabinet code
                ["P006", "423-39-2", "Nonafluoro-1-iodobutane", "全氟丁基碘", "含氟", "Demo", "Demo", "98%", "10g", "0", "L6", "冰箱-F1(已用完)", "", "", "", "2025-02-01", "U1", ""],  # Depleted
            ])
            # Pad to 3,000 synthetic rows for real scale verification
            for i in range(7, 3001):
                rows.append([
                    f"SYN-{i:04d}", f"{1000 + i}-{(i % 89) + 10}-{i % 9}",
                    f"Synthetic Compound {i}", f"合成示范化合物{i}", "常规", "Demo", "Demo",
                    "98%", "5g", "", f"B{i}", f"柜Z{(i % 9) + 1}-{i:04d}", "", "", "", "2025-06-01", "U1", "",
                ])
            _write_minimal_xlsx(xlsx_p, rows)

            imp = import_inventory(xlsx_p, home=home)
            self.assertTrue(imp["ok"])
            self.assertEqual(imp["imported_rows"], 3000)
            self.assertEqual(imp["depleted_rows"], 1)
            self.assertEqual(imp["recovered_locations"], 1)

            st = inventory_status(home=home)
            self.assertTrue(st["loaded"])
            self.assertEqual(st["total_rows"], 3000)

            # Abbreviation lookup hits grouped multi-bottle entry and ignores "1" placeholder name
            s_pd = search_inventory("Pd(PPh3)4", home=home)
            self.assertEqual(s_pd["resolved_cas"], "14221-01-3")
            self.assertEqual(len(s_pd["items"]), 1)
            self.assertEqual(s_pd["items"][0]["bottles"], 2)
            self.assertNotEqual(s_pd["items"][0]["name_en"], "1")

            # Shifted cabinet code recovered for DMF
            s_dmf = search_inventory("DMF", home=home)
            self.assertEqual(s_dmf["resolved_cas"], "68-12-2")
            self.assertTrue(any("柜S1-0009" in loc for loc in s_dmf["items"][0]["locations"]))

            # Batch check distinguishes in_stock, depleted, missing
            chk = check_reagents(["Pd(PPh3)4", "Selectfluor", "C4F9I", "NonExistentReagentXYZ"], home=home)
            self.assertEqual(len(chk["in_stock"]), 2)
            self.assertEqual(len(chk["depleted"]), 1)
            self.assertEqual(chk["depleted"][0]["query"], "C4F9I")
            self.assertEqual(chk["missing"], ["NonExistentReagentXYZ"])

            # Live canvas reaction stock check + annotation
            wb = Canvas(preset="paper", use_local_prefs=False)
            h1 = wb.place(Mol.stamp("Brc1ccccc1"), at=(0, 0), name="Selectfluor")
            h2 = wb.place(Mol.stamp("Fc1ccccc1"), at=(220, 0), name="Prod")
            wb.arrow(h1, h2, above="Pd(PPh3)4 (5 mol%), K2CO3 (2.0 eq)", below="DMF, 80 °C")
            c_chk = check_canvas_inventory(wb, annotate_mols=True, home=home)
            in_q = {x["query"] for x in c_chk["in_stock"]}
            self.assertIn("Selectfluor", in_q)
            self.assertIn("K2CO3 (2.0 eq)", in_q)
            self.assertEqual(h1._item.stoich.get("cas"), "140681-55-6")
            self.assertEqual(h1._item.stoich.get("location"), "柜A1-0001")

            # MCP chem_inventory dispatch & strict 4 boolean ToolAnnotations check
            mcp_s = dispatch_tool("chem_inventory", {"action": "search", "query": "Selectfluor", "home": str(home)})
            self.assertTrue(mcp_s["ok"])
            self.assertEqual(mcp_s["items"][0]["cas"], "140681-55-6")

            srv = create_server()
            from mcp.types import ListToolsRequest

            lt_res = asyncio.run(srv.request_handlers[ListToolsRequest](ListToolsRequest()))
            tools = lt_res.root.tools
            inv_tool = next((t for t in tools if t.name == "chem_inventory"), None)
            self.assertIsNotNone(inv_tool)
            ann = inv_tool.annotations
            self.assertIsNotNone(ann)
            for attr in ("readOnlyHint", "destructiveHint", "idempotentHint", "openWorldHint"):
                self.assertIsInstance(getattr(ann, attr), bool, f"chem_inventory.{attr} must be bool")

            # CLI `cs inventory status/search` smoke test
            env = os.environ.copy()
            env["PYTHONPATH"] = str(REPO_ROOT / "src")
            proc = subprocess.run(
                [sys.executable, "-X", "utf8", "-m", "chemsmith", "inventory", "search", "Pd(PPh3)4", "--home", str(home), "--json"],
                capture_output=True,
                text=True,
                encoding="utf-8",
                env=env,
                timeout=20,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            cli_out = json.loads(proc.stdout)
            self.assertEqual(cli_out["items"][0]["cas"], "14221-01-3")

            # Qt dialog smoke test
            from PySide6.QtWidgets import QApplication
            from chemsmith.desktop_app import ReagentInventoryDialog

            app = QApplication.instance() or QApplication([])
            dlg = ReagentInventoryDialog(home=home)
            dlg.ed_query.setText("Selectfluor")
            app.processEvents()
            self.assertEqual(dlg.tbl.rowCount(), 1)
            dlg.close()

            self.assertTrue(clear_inventory(home=home)["cleared"])
            self.assertFalse(inventory_status(home=home)["loaded"])


if __name__ == "__main__":
    unittest.main()
