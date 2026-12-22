"""End-to-end verification tests for ChemSmith Pro v0.8 First-Principles Architecture.

Covers the 4 orthogonal primitives:
- Stage 1: Hard Invariants + Physical Facts Lens + Zoom Crops + Freeze Locks + Tracing-Paper Freehand/Arrow + AI Visual Diff & Rollback
- Stage 2: Bidirectional PPTX/DOCX Container Bridge + Asset Vault + Formal Image Layer & Citation Formatter
- Stage 3: Folder-as-Book + Eyedropper Style Lock + Elastic Overrides + Cross-Book Term Sync + Zero-Jitter Frame Sequence + Book Audit Wall
"""

from __future__ import annotations

import json
import math
import os
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))


class TestV080FirstPrinciples(unittest.TestCase):
    def test_stage1_invariants_freeze_lock_tracing_paper_and_visual_diff(self) -> None:
        from chemsmith.invariants import audit_molecule_invariants, enforce_vertical_bonds, measure_physical_facts
        from chemsmith.live import Canvas as LiveCanvas, Mol as LiveMol
        from chemsmith.mcp_server import dispatch_tool
        from chemsmith.studio import StudioState
        from chemsmith.visual_diff import (
            ANNOTATION_COLOR_ISOLATION_NOTICE,
            compute_visual_diff,
            get_latest_checkpoint,
            record_pre_ai_checkpoint,
            revert_last_ai_turn,
            revert_single_item,
        )

        # 1. Hard invariant: tilted vertical terminal bond snaps back to exact 90.0 deg
        m_tilt = LiveMol("c1ccccc1O")
        bl = float(m_tilt._wb.bond_length)
        o_nid = next(nid for nid, nd in m_tilt._wb._nodes.items() if int(nd.get("element", 6)) == 8)
        nbr_nid = next(
            (bd["e"] if bd["b"] == o_nid else bd["b"])
            for bd in m_tilt._wb._bonds
            if bd["b"] == o_nid or bd["e"] == o_nid
        )
        px, py = float(m_tilt._wb._nodes[nbr_nid]["x"]), float(m_tilt._wb._nodes[nbr_nid]["y"])
        # Place oxygen at 4.5 deg off strict vertical
        ang = math.radians(4.5)
        m_tilt._wb._nodes[o_nid]["x"] = px + bl * math.sin(ang)
        m_tilt._wb._nodes[o_nid]["y"] = py - bl * math.cos(ang)
        pre_issues = audit_molecule_invariants(m_tilt._wb, "phenol")
        self.assertTrue(any(i["kind"] == "tilted_vertical_bond" for i in pre_issues), pre_issues)
        fixed_cnt = enforce_vertical_bonds(m_tilt._wb, tol_deg=8.0)
        self.assertGreaterEqual(fixed_cnt, 1)
        self.assertAlmostEqual(float(m_tilt._wb._nodes[o_nid]["x"]), px, places=3)

        # 2. Hard invariant: CH vs CH2 hydrogen conservation typo & abnormal short bond caught cleanly
        m_typo = LiveMol("CCC")
        nids = list(m_typo._wb._nodes.keys())
        mid_nid = nids[1]  # connected to 2 carbons -> should be CH2, tamper label to CH
        m_typo._wb._nodes[mid_nid]["label"] = "CH"
        m_typo._wb._nodes[nids[0]]["x"] = float(m_typo._wb._nodes[mid_nid]["x"]) - 0.35 * bl
        m_typo._wb._nodes[nids[0]]["y"] = float(m_typo._wb._nodes[mid_nid]["y"])
        typo_issues = audit_molecule_invariants(m_typo._wb, "propane_typo")
        kinds = {i["kind"] for i in typo_issues}
        self.assertIn("hydrogen_mismatch", kinds, typo_issues)
        self.assertIn("bond_length_anomaly", kinds, typo_issues)

        # 3. Physical Facts + Auto Zoom Crop + Physical Freeze Lock + Tracing-Paper Freehand/Arrow + Visual Diff Rollback
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            home_p = td_p / "home"
            doc_p = td_p / "stage1_fig.csmith.json"

            cv = LiveCanvas(preset="paper")
            cv.add(LiveMol("c1ccccc1O"), name="left_good", at=(0.0, 0.0))
            cv.add(m_typo, name="right_bad", at=(4.0, 0.0))
            # Lock the approved left molecule physically
            cv.edit("left_good", locked=True)
            bb_before = cv._wb.resolve("left_good")._item.bbox()

            # Attempt to move, recolor, and delete locked molecule -> physically blocked!
            cv.move("left_good", dx=3.0, dy=2.0)
            cv.edit("left_good", color="#FF0000")
            cv.edit("left_good", remove=True)
            self.assertIn("left_good", [it.name for it in cv._wb._items])
            self.assertEqual(cv._wb.resolve("left_good")._item.bbox(), bb_before)

            # Freehand & arrow annotations on tracing-paper overlay
            cv._wb.add_review_note(
                "拉一条弯折箭头把质子连过去",
                kind="freehand",
                strokes_bl=[[[1.0, 0.5], [2.0, 0.9], [3.2, 0.4]]],
            )
            cv._wb.add_review_note(
                "向右移一点",
                kind="arrow",
                arrow_bl={"from": [3.5, 0.0], "to": [4.8, 0.0]},
            )
            insp = cv.inspect(sight=td_p / "stage1_sight.png", zoom_crops=True)
            self.assertIn("left_good", insp["locked_items"])
            self.assertEqual(insp["annotation_layer_note"], ANNOTATION_COLOR_ISOLATION_NOTICE)
            pf = insp["physical_facts"]
            self.assertGreater(pf["issue_count"], 0)
            self.assertTrue(pf["zoom_crops"], pf)
            self.assertTrue(Path(pf["zoom_crops"][0]["crop_png"]).is_file())

            # Export initial truth -> then perform an AI edit -> verify automatic pre-AI checkpoint & Visual Diff!
            cv.export(doc_p, formats=("json", "cdxml"))
            self.assertTrue(doc_p.is_file())
            # Ensure formal CDXML never leaks tracing-paper notes
            cdxml_txt = (td_p / "stage1_fig.cdxml").read_text(encoding="utf-8")
            self.assertNotIn("拉一条弯折箭头", cdxml_txt)

            # Simulate AI moving right_bad and adding a new label, then exporting over doc_p
            cv2 = LiveCanvas.open(doc_p)
            # Locked flag survives lossless .csmith.json round-trip
            self.assertTrue(cv2._wb.resolve("left_good")._item.locked)
            cv2.move("right_bad", dx=1.5, dy=0.5)
            cv2.text("AI 新增说明", at=(2.0, -2.0), name="ai_note")
            cv2.export(doc_p, formats=("json",))

            cp = get_latest_checkpoint(doc_p)
            self.assertIsNotNone(cp)
            cur_doc = json.loads(doc_p.read_text(encoding="utf-8"))
            vd = compute_visual_diff(cp["snapshot"], cur_doc)
            self.assertGreaterEqual(vd["changed_count"], 2, vd)
            self.assertEqual([x["name"] for x in vd["added"]], ["ai_note"])
            self.assertIn("right_bad", [x["name"] for x in vd["modified"]])

            # StudioState & MCP App RPC expose ghost SVG diff, context badges, and one-click revert
            st = StudioState(doc_p, preset="paper", home=home_p)
            snap = st.svg_snapshot()
            self.assertTrue(snap["has_ai_checkpoint"])
            self.assertIn("<svg", snap["ai_diff"]["ghost_svg_text"])
            badge_kinds = {b["kind"] for b in snap["context_badges"]}
            self.assertIn("lock", badge_kinds)
            self.assertIn("notes", badge_kinds)

            # Revert ONLY right_bad while keeping ai_note intact!
            r_one = dispatch_tool(
                "chem_app_rpc",
                {"action": "revert_item", "doc": str(doc_p), "item_name": "right_bad", "home": str(home_p)},
            )
            self.assertTrue(r_one.get("ok"), r_one)
            doc_after_one = json.loads(doc_p.read_text(encoding="utf-8"))
            self.assertIn("ai_note", [o.get("name") for o in doc_after_one["objects"]])

            # Revert whole AI turn cleanly -> ai_note disappears
            r_all = dispatch_tool(
                "chem_app_rpc",
                {"action": "revert_ai", "doc": str(doc_p), "home": str(home_p)},
            )
            self.assertTrue(r_all.get("ok"), r_all)
            doc_after_all = json.loads(doc_p.read_text(encoding="utf-8"))
            self.assertNotIn("ai_note", [o.get("name") for o in doc_after_all["objects"]])

    def test_stage2_office_container_bridge_vault_and_formal_image(self) -> None:
        """Verify bidirectional .pptx/.docx ChemDraw OLE2 round-trip, Asset Vault dedup + alias reuse, formal image flatten/crop, citation & safe vertical crop."""
        import io
        import zipfile
        from PIL import Image
        from chemsmith.container_bridge import (
            export_editable_docx,
            export_editable_pptx,
            export_safe_cropped_figure,
            extract_cdx_from_ole2_bytes,
            extract_chemdraw_from_container,
            format_citation_rich,
            import_to_asset_vault,
            list_vault_assets,
            prepare_formal_image,
            rename_vault_asset,
        )
        from chemsmith.live import Canvas as LiveCanvas, Mol as LiveMol
        from chemsmith.studio import StudioState

        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            home_p = td_p / "home"

            cv = LiveCanvas(preset="paper")
            cv.add(LiveMol("c1ccccc1O"), name="phenol", at=(0.0, 0.0))
            cv.add(LiveMol("CC(=O)Oc1ccccc1C(=O)O"), name="aspirin", at=(4.5, 0.0))

            # 1. Editable PPTX & DOCX export + OLE2 verification + lossless reverse extraction
            pptx_p = td_p / "deck.pptx"
            docx_p = td_p / "paper.docx"
            rp = export_editable_pptx([cv], pptx_p, slide_titles=["Reaction Scheme"])
            rd = export_editable_docx([cv], docx_p, captions=["Fig 1. Scheme"], crop_vertical_white=True)
            self.assertTrue(rp["ok"] and pptx_p.is_file())
            self.assertTrue(rd["ok"] and docx_p.is_file())

            with zipfile.ZipFile(pptx_p) as zf:
                ole_bin = zf.read("ppt/embeddings/oleObject1.bin")
            cdx_raw = extract_cdx_from_ole2_bytes(ole_bin)
            self.assertIsNotNone(cdx_raw)
            self.assertTrue(cdx_raw.startswith(b"VjCD0100"))

            rev_pptx = extract_chemdraw_from_container(pptx_p)
            rev_docx = extract_chemdraw_from_container(docx_p)
            self.assertEqual(len(rev_pptx), 1)
            self.assertEqual(len(rev_pptx[0]["doc"]["mols"]), 2)
            self.assertEqual(len(rev_docx[0]["doc"]["mols"]), 2)

            # 2. Safe vertical crop locks horizontal width while trimming vertical height
            sc = export_safe_cropped_figure(cv._wb, td_p / "a4_safe", target_width_pt=425.2)
            self.assertTrue(sc["ok"])
            self.assertAlmostEqual(sc["locked_width_pt"], 425.2, delta=0.5)
            self.assertTrue(Path(sc["cdx"]).read_bytes().startswith(b"VjCD0100"))
            self.assertTrue(Path(sc["png"]).is_file())

            # 3. Asset Vault import from PPTX + DOCX deduplicates identical molecules & supports Chinese alias reuse
            v1 = import_to_asset_vault(pptx_p, dedup=True, home=home_p)
            v2 = import_to_asset_vault(docx_p, dedup=True, home=home_p)
            self.assertEqual(v1["added"], 3)  # 2 molecules + 1 scheme
            self.assertGreaterEqual(v2["deduplicated"], 2)
            mols_v = list_vault_assets(kind="molecule", home=home_p)
            self.assertEqual(len(mols_v), 2)
            rename_vault_asset(mols_v[0]["id"], "基准苯酚底物", home=home_p)

            # Reuse directly via StudioState & live.Canvas.import_from(pptx)
            doc_p = td_p / "reuse_canvas.csmith.json"
            st = StudioState(doc_p, preset="paper", home=home_p)
            s_ins = st.insert_vault_asset("基准苯酚底物")
            self.assertTrue(s_ins["ok"])
            self.assertGreaterEqual(len(s_ins["items"]), 1)

            cv_imp = LiveCanvas(preset="paper")
            cv_imp.import_from(pptx_p)
            self.assertGreaterEqual(len(cv_imp._wb._items), 2)

            # 4. Formal experimental spectrum image (transparent black-bg fix + crop) & standard citation
            raw_spec = td_p / "noesy_transparent.png"
            im_t = Image.new("RGBA", (120, 80), (0, 0, 0, 0))
            im_t.putpixel((60, 40), (20, 40, 200, 255))
            im_t.save(raw_spec)
            clean_spec = prepare_formal_image(raw_spec, out_dir=td_p / "clean", crop_box=[0.1, 0.1, 0.9, 0.9], flatten_white_bg=True)
            with Image.open(clean_spec) as cim:
                self.assertEqual(cim.mode, "RGB")
                self.assertEqual(cim.getpixel((0, 0)), (255, 255, 255))
                self.assertLess(cim.size[0], 120)

            s_img = st.insert_formal_image(raw_spec, flatten_white_bg=True)
            self.assertTrue(any(i["type"] == "image" for i in s_img["items"]))
            s_cit = st.insert_citation("J. Am. Chem. Soc.", 2024, 146, "1234-1240")
            self.assertTrue(s_cit["ok"])
            self.assertEqual(format_citation_rich("Angew. Chem. Int. Ed.", 2025, 64, "e20250001"), "*Angew. Chem. Int. Ed.* **2025**, *64*, e20250001")

    def test_stage3_book_eyedropper_overrides_term_sync_frames_and_audit_wall(self) -> None:
        """Verify Folder-as-Book, 3-sec eyedropper style lock, Figma elastic override + reset, cross-book term sync, zero-jitter frames & audit wall."""
        from chemsmith.book import (
            apply_book_style_to_doc,
            audit_book_consistency,
            bind_book_style_from_file,
            export_frame_sequence,
            list_book_docs,
            mark_doc_style_override,
            replace_book_term,
            scan_book_terms,
        )
        from chemsmith.live import Canvas as LiveCanvas, Mol as LiveMol

        with tempfile.TemporaryDirectory() as td:
            book_dir = Path(td) / "midterm_book"
            book_dir.mkdir()

            # 1. Create benchmark figure (fig1-1) & two sibling figures in the same folder
            cv1 = LiveCanvas(preset="paper")
            cv1.add(LiveMol("c1ccccc1O"), name="m1", at=(0.0, 0.0))
            cv1.text("异头位全取代糖 0.2 M", at=(0.0, 2.2), name="cap1")
            f1 = book_dir / "fig1_01.csmith.json"
            cv1.export(f1, formats=("json", "cdx"))

            cv2 = LiveCanvas(preset="slide")  # Deliberately different BL/preset + out-of-palette color!
            cv2.add(LiveMol("c1ccccc1N"), name="m2", at=(0.0, 0.0))
            cv2.edit("m2", color="#FF00FF")
            cv2.text("异头位全取代糖 条件 0.2 M", at=(0.0, 2.2), name="cap2")
            f2 = book_dir / "fig1_02.csmith.json"
            cv2.export(f2, formats=("json",))

            # 2. Eyedropper style lock from benchmark `.cdx`
            bk = bind_book_style_from_file(book_dir, book_dir / "fig1_01.cdx", book_name="中期报告画册")
            self.assertTrue(bk["has_style_lock"])
            self.assertEqual(len(list_book_docs(book_dir)), 2)

            # Audit wall catches scale drift & out-of-palette magenta on fig1_02
            wall1 = audit_book_consistency(book_dir)
            self.assertEqual(wall1["figure_count"], 2)
            row2 = next(r for r in wall1["figures"] if r["name"] == "fig1_02")
            self.assertGreater(row2["out_of_palette_count"], 0, row2)

            # 3. Figma-style elastic local override suppresses false alarm, and one-click reset brings fig1_02 back to book baseline
            mark_doc_style_override(f2, ["palette", "scale"], note="NOESY 特例图")
            wall2 = audit_book_consistency(book_dir)
            row2_ov = next(r for r in wall2["figures"] if r["name"] == "fig1_02")
            self.assertEqual(row2_ov["out_of_palette_count"], 0, row2_ov)
            self.assertIn("palette", row2_ov["style_override_fields"])

            r_reset = apply_book_style_to_doc(f2, reset_overrides=True)
            self.assertTrue(r_reset["ok"])
            f2_after = json.loads(f2.read_text(encoding="utf-8"))
            self.assertEqual(f2_after["metrics"]["bond_length"], bk["style_lock"]["bond_length"])

            # 4. Cross-book terminology & concentration sync across both figures
            hits = scan_book_terms(book_dir, "0.2 M")
            self.assertEqual(len(hits), 2)
            rep_res = replace_book_term(book_dir, "0.2 M", "0.1 M")
            self.assertEqual(rep_res["updated_file_count"], 2)
            self.assertGreaterEqual(rep_res["total_replacements"], 2)
            self.assertEqual(scan_book_terms(book_dir, "0.2 M"), [])
            self.assertEqual(len(scan_book_terms(book_dir, "0.1 M")), 2)

            # 5. Same-canvas zero-jitter progressive reveal frames (PDF pseudo-animation -> PNGs + multi-slide editable PPTX)
            cv_slide = LiveCanvas(preset="slide")
            cv_slide.add(LiveMol("c1ccccc1"), name="top_scheme", at=(0.0, 0.0))
            cv_slide.text("左侧偏离简表", at=(-2.0, 3.0), name="left_tbl")
            cv_slide.text("右侧偏离简表", at=(3.0, 3.0), name="right_tbl")
            cv_slide.edit("top_scheme", frame_step=1)
            cv_slide.edit("left_tbl", frame_step=2)
            cv_slide.edit("right_tbl", frame_step=3)
            fr = export_frame_sequence(cv_slide._wb, book_dir / "frames_out", stem="p05", emit_png=True, emit_pptx=True)
            self.assertTrue(fr["ok"], fr)
            self.assertEqual(fr["frame_count"], 3)
            self.assertTrue(fr["zero_jitter"], f"Frames pixel dimensions drifted: {fr['pixel_dimensions']}")
            self.assertTrue(fr["pptx"] and Path(fr["pptx"]).is_file())


if __name__ == "__main__":
    unittest.main(verbosity=2)
