"""Bidirectional Office Container Bridge (.pptx/.docx <-> ChemDraw OLE2), Asset Vault,
Formal Experimental Image Processor & Safe Vertical-Crop Publisher for ChemSmith Pro.

Zero external Office/ChemDraw runtime required for offline read/write:
- Reads embedded `oleObject*.bin` (OLE2 `CONTENTS` / `VjCD0100`) from existing `.pptx` / `.docx`
  presentations and theses into lossless editable `.csmith.json` structures & Asset Vault items.
- Writes pure offline MS-CFB (OLE2) `CS ChemDraw Drawing` packages paired with HD previews into
  standard `.pptx` and `.docx` deliverables so double-clicking any figure in Word/PowerPoint opens
  it directly in ChemDraw for editing.
- Supports safe vertical whitespace cropping while locking horizontal frame width (prevents Word
  cross-page voids without changing physical molecule scale).
"""

from __future__ import annotations

import copy
import hashlib
import io
import json
import os
import re
import struct
import tempfile
import time
import uuid
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union
from xml.sax.saxutils import escape as xml_escape

from .workbench.paths import get_chemsmith_home

__all__ = [
    "CHEMDRAW_CLSID_BYTES",
    "build_chemdraw_ole2_bytes",
    "extract_cdx_from_ole2_bytes",
    "extract_chemdraw_from_container",
    "get_vault_dir",
    "import_to_asset_vault",
    "add_asset_to_vault",
    "save_canvas_selection_to_vault",
    "place_vault_asset",
    "list_vault_assets",
    "rename_vault_asset",
    "delete_vault_asset",
    "load_vault_asset_doc",
    "prepare_formal_image",
    "format_citation_rich",
    "export_safe_cropped_figure",
    "export_editable_pptx",
    "export_editable_docx",
]

# Standard CS ChemDraw Drawing CLSID {41BA6D21-A02E-11CE-8FD9-0020AFD1F20C} (little-endian mixed GUID)
CHEMDRAW_CLSID_BYTES = bytes.fromhex("216dba412ea0ce118fd90020afd1f20c")

# Exact standard OLE2 CompObj & Ole streams for ChemDraw.Document.6.0
_COMPOBJ_STREAM = bytes.fromhex(
    "0100feff030a0000ffffffff216dba412ea0ce118fd90020afd1f20c"
    "140000004353204368656d447261772044726177696e6700"
    "1c0000004368656d4472617720496e7465726368616e676520466f726d617400"
    "160000004368656d447261772e446f63756d656e742e362e3000"
    "f439b271000000000000000000000000"
)
_OLE_STREAM = bytes.fromhex("0100000200000000000000000000000000000000")

_ENDOFCHAIN = 0xFFFFFFFE
_FREESECT = 0xFFFFFFFF
_FATSECT = 0xFFFFFFFD
_NOSTREAM = 0xFFFFFFFF


# ---------------------------------------------------------------------------
# 1. Pure-Python MS-CFB (OLE2 v3, 512B sector) Builder & Reader
# ---------------------------------------------------------------------------

def _pad_sector(data: bytes, unit: int = 512) -> bytes:
    rem = len(data) % unit
    return data if rem == 0 else data + b"\x00" * (unit - rem)


def _dir_entry(
    name: str,
    obj_type: int,
    *,
    color: int = 1,
    left_id: int = _NOSTREAM,
    right_id: int = _NOSTREAM,
    child_id: int = _NOSTREAM,
    clsid: bytes = b"\x00" * 16,
    start_sec: int = _ENDOFCHAIN,
    size: int = 0,
) -> bytes:
    name_utf16 = (name + "\x00").encode("utf-16le")
    if len(name_utf16) > 64:
        raise ValueError(f"OLE2 directory entry name too long: {name!r}")
    name_padded = name_utf16 + b"\x00" * (64 - len(name_utf16))
    return struct.pack(
        "<64sHBBIII16sIQQIIQ",
        name_padded,
        len(name_utf16),
        obj_type,
        color,
        left_id,
        right_id,
        child_id,
        clsid,
        0,  # state bits
        0,  # creation time
        0,  # modified time
        start_sec,
        size & 0xFFFFFFFF,
        0,  # unused high bits in v3
    )[:128]


def build_chemdraw_ole2_bytes(cdx_bytes: bytes) -> bytes:
    """Wrap raw binary CDX (`VjCD0100...`) into a valid MS-CFB OLE2 ChemDraw embedding blob."""
    if not cdx_bytes or not cdx_bytes.startswith(b"VjCD0100"):
        raise ValueError("build_chemdraw_ole2_bytes expects valid binary CDX bytes starting with b'VjCD0100'.")

    # Pad each stream up to >= 4096 bytes so all streams live in regular FAT sectors (zero mini-FAT complexity)
    # Wait: preserve true stream logical size in directory entry while allocating regular sectors by setting
    # mini_stream_cutoff = 0x1000 only for streams < 4096? In MS-CFB v3, mini_stream_cutoff MUST be 4096.
    # Therefore store small streams (<4096B) cleanly in the Mini-Stream and >=4096B streams in regular FAT!
    streams = [
        ("\x01CompObj", _COMPOBJ_STREAM),
        ("\x01Ole", _OLE_STREAM),
        ("CONTENTS", cdx_bytes),
    ]

    mini_chunks: List[bytes] = []
    mini_fat: List[int] = []
    mini_meta: Dict[str, Tuple[int, int]] = {}

    reg_sectors: List[bytes] = []
    fat: List[int] = []
    reg_meta: Dict[str, Tuple[int, int]] = {}

    def _alloc_regular(raw: bytes) -> int:
        if not raw:
            return _ENDOFCHAIN
        padded = _pad_sector(raw, 512)
        n = len(padded) // 512
        start = len(reg_sectors)
        for i in range(n):
            reg_sectors.append(padded[i * 512 : (i + 1) * 512])
            fat.append(start + i + 1 if i + 1 < n else _ENDOFCHAIN)
        return start

    def _alloc_mini(raw: bytes) -> int:
        if not raw:
            return _ENDOFCHAIN
        padded = _pad_sector(raw, 64)
        n = len(padded) // 64
        start = len(mini_chunks)
        for i in range(n):
            mini_chunks.append(padded[i * 64 : (i + 1) * 64])
            mini_fat.append(start + i + 1 if i + 1 < n else _ENDOFCHAIN)
        return start

    for sname, sbytes in streams:
        if len(sbytes) < 4096:
            st = _alloc_mini(sbytes)
            mini_meta[sname] = (st, len(sbytes))
        else:
            st = _alloc_regular(sbytes)
            reg_meta[sname] = (st, len(sbytes))

    # Allocate Mini-Stream into regular FAT sectors (owned by Root Entry)
    mini_stream_bytes = b"".join(mini_chunks)
    root_start = _alloc_regular(mini_stream_bytes) if mini_stream_bytes else _ENDOFCHAIN
    root_size = len(mini_stream_bytes)

    # Allocate Mini-FAT sector(s) into regular FAT
    if mini_fat:
        mf_raw = b"".join(struct.pack("<I", v) for v in mini_fat)
        mf_padded = mf_raw + struct.pack("<I", _FREESECT) * ((128 - (len(mini_fat) % 128)) % 128)
        mini_fat_start = _alloc_regular(mf_padded)
        mini_fat_count = len(mf_padded) // 512
    else:
        mini_fat_start = _ENDOFCHAIN
        mini_fat_count = 0

    # Build Directory sector (1 sector = 4 entries: 0=Root, 1=\x01CompObj, 2=\x01Ole, 3=CONTENTS)
    # MS-CFB directory tree ordering compares UTF-16 length first, then case-insensitive lexicographical:
    # len('\x01Ole')=4 < len('\x01CompObj')=8 == len('CONTENTS')=8, '\x01CompObj' < 'CONTENTS'
    def _sinfo(name: str) -> Tuple[int, int]:
        return mini_meta[name] if name in mini_meta else reg_meta[name]

    c_start, c_size = _sinfo("\x01CompObj")
    o_start, o_size = _sinfo("\x01Ole")
    k_start, k_size = _sinfo("CONTENTS")

    e0_root = _dir_entry("Root Entry", 5, color=1, child_id=1, clsid=CHEMDRAW_CLSID_BYTES, start_sec=root_start, size=root_size)
    e1_comp = _dir_entry("\x01CompObj", 2, color=1, left_id=2, right_id=3, start_sec=c_start, size=c_size)
    e2_ole = _dir_entry("\x01Ole", 2, color=0, start_sec=o_start, size=o_size)
    e3_cont = _dir_entry("CONTENTS", 2, color=0, start_sec=k_start, size=k_size)
    dir_bytes = e0_root + e1_comp + e2_ole + e3_cont
    dir_start = _alloc_regular(dir_bytes)

    # Allocate FAT sector(s) themselves (support up to 109 FAT sectors via DIFAT in header -> >6.9 MB CDX)
    n_fat_secs = 1
    while True:
        total_entries = len(fat) + n_fat_secs
        needed = (total_entries + 127) // 128
        if needed == n_fat_secs:
            break
        n_fat_secs = needed

    fat_sec_ids: List[int] = []
    for _ in range(n_fat_secs):
        fat_sec_ids.append(len(fat))
        fat.append(_FATSECT)

    fat_padded = fat + [_FREESECT] * (n_fat_secs * 128 - len(fat))
    for i in range(n_fat_secs):
        chunk = b"".join(struct.pack("<I", v) for v in fat_padded[i * 128 : (i + 1) * 128])
        reg_sectors.append(chunk)

    difat = fat_sec_ids + [_FREESECT] * (109 - len(fat_sec_ids))
    header = struct.pack(
        "<8s16sHHHHHHIIIIIIIIII",
        b"\xD0\xCF\x11\xE0\xA1\xB1\x1A\xE1",  # Signature
        b"\x00" * 16,  # Header CLSID
        0x003E,  # Minor version
        0x0003,  # Major version 3
        0xFFFE,  # Little-endian BOM
        9,  # Sector shift (512B)
        6,  # Mini-sector shift (64B)
        0,  # Reserved1
        0,  # Reserved2
        0,  # Reserved3 / NumDirSectors (0 for v3)
        n_fat_secs,  # NumFATSectors
        dir_start,  # FirstDirSector
        0,  # TransactionSig
        4096,  # MiniStreamCutoff
        mini_fat_start,  # FirstMiniFATSector
        mini_fat_count,  # NumMiniFATSectors
        _ENDOFCHAIN,  # FirstDIFATSector
        0,  # NumDIFATSectors
    ) + b"".join(struct.pack("<I", v) for v in difat[:109])

    return header + b"".join(reg_sectors)


def extract_cdx_from_ole2_bytes(raw: bytes) -> Optional[bytes]:
    """Extract raw binary CDX (`VjCD0100...`) from an OLE2 blob (uses olefile when available + magic scan fallback)."""
    if not raw:
        return None
    if raw.startswith(b"VjCD0100"):
        return raw
    try:
        import olefile  # type: ignore

        if olefile.isOleFile(io.BytesIO(raw)):
            with olefile.OleFileIO(io.BytesIO(raw)) as ole:
                for stream_path in (["CONTENTS"], ["Package"], ["\x01Ole10Native"]):
                    if ole.exists(stream_path):
                        data = ole.openstream(stream_path).read()
                        idx = data.find(b"VjCD0100")
                        if idx >= 0:
                            return data[idx:]
                for entry in ole.listdir():
                    data = ole.openstream(entry).read()
                    idx = data.find(b"VjCD0100")
                    if idx >= 0:
                        return data[idx:]
    except Exception:
        pass
    # Zero-dependency fallback: locate binary CDX header directly
    idx = raw.find(b"VjCD0100")
    if idx >= 0:
        return raw[idx:]
    return None


# ---------------------------------------------------------------------------
# 2. Reverse Container Reader (.pptx / .docx / .cdx / .cdxml)
# ---------------------------------------------------------------------------

def _cdx_or_cdxml_to_canvas_doc(
    *,
    cdx_bytes: Optional[bytes] = None,
    cdxml_text: Optional[str] = None,
    doc_id: str = "imported",
) -> Optional[Dict[str, Any]]:
    from .io.normalizer import cdx_bytes_to_cdxml_text
    from .workbench.canvas import Canvas as WbCanvas

    xml_s = cdxml_text
    if xml_s is None and cdx_bytes is not None:
        xml_s = cdx_bytes_to_cdxml_text(cdx_bytes)
    if not xml_s or "<CDXML" not in xml_s:
        return None
    wb = WbCanvas.from_cdxml(xml_s, preset="paper", use_local_prefs=False)
    wb.doc_id = doc_id
    return wb.to_doc(doc_id=doc_id)


def extract_chemdraw_from_container(path: Union[str, Path]) -> List[Dict[str, Any]]:
    """Extract all editable ChemDraw objects from a `.pptx`, `.docx`, `.cdx`, `.cdxml`, or `.csmith.json`."""
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"File not found: {p}")

    ext = p.suffix.lower()
    results: List[Dict[str, Any]] = []

    if p.name.endswith(".csmith.json"):
        doc = json.loads(p.read_text(encoding="utf-8"))
        results.append({"label": p.stem, "source_entry": p.name, "doc": doc})
        return results

    if ext == ".cdx":
        cdx = p.read_bytes()
        doc = _cdx_or_cdxml_to_canvas_doc(cdx_bytes=cdx, doc_id=p.stem)
        if doc:
            results.append({"label": p.stem, "source_entry": p.name, "doc": doc, "cdx_bytes": cdx})
        return results

    if ext == ".cdxml":
        xml_s = p.read_text(encoding="utf-8")
        doc = _cdx_or_cdxml_to_canvas_doc(cdxml_text=xml_s, doc_id=p.stem)
        if doc:
            results.append({"label": p.stem, "source_entry": p.name, "doc": doc})
        return results

    if ext in (".pptx", ".docx"):
        with zipfile.ZipFile(p, "r") as zf:
            names = sorted(zf.namelist())
            emb_names = [
                n
                for n in names
                if ("embeddings/" in n.lower()) and n.lower().endswith((".bin", ".cdx", ".cdxml"))
            ]
            for idx, en in enumerate(emb_names, 1):
                raw = zf.read(en)
                if en.lower().endswith(".cdxml"):
                    xml_s = raw.decode("utf-8", errors="ignore")
                    doc = _cdx_or_cdxml_to_canvas_doc(cdxml_text=xml_s, doc_id=f"{p.stem}_obj{idx}")
                    if doc:
                        results.append({"label": f"{p.stem} #{idx}", "source_entry": en, "doc": doc})
                else:
                    cdx = extract_cdx_from_ole2_bytes(raw)
                    if not cdx:
                        continue
                    try:
                        doc = _cdx_or_cdxml_to_canvas_doc(cdx_bytes=cdx, doc_id=f"{p.stem}_obj{idx}")
                    except Exception:
                        doc = None
                    if doc:
                        results.append(
                            {
                                "label": f"{p.stem} #{idx}",
                                "source_entry": en,
                                "doc": doc,
                                "cdx_bytes": cdx,
                            }
                        )
        return results

    raise ValueError(f"Unsupported container format for ChemDraw extraction: {p.suffix}")


# ---------------------------------------------------------------------------
# 3. Personal Asset Vault (`~/.chemsmith/assets_vault/`) with Dedup + Aliases
# ---------------------------------------------------------------------------

def get_vault_dir(home: Optional[Union[str, Path]] = None) -> Path:
    d = get_chemsmith_home(home) / "assets_vault"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _load_vault_index(home: Optional[Union[str, Path]] = None) -> List[Dict[str, Any]]:
    idx_p = get_vault_dir(home) / "index.json"
    if not idx_p.is_file():
        return []
    try:
        raw = json.loads(idx_p.read_text(encoding="utf-8"))
        return raw if isinstance(raw, list) else []
    except Exception:
        return []


def _save_vault_index(entries: List[Dict[str, Any]], home: Optional[Union[str, Path]] = None) -> None:
    idx_p = get_vault_dir(home) / "index.json"
    idx_p.write_text(json.dumps(entries, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _render_doc_thumb_svg(doc: Dict[str, Any]) -> str:
    try:
        from .canvas.vector_doc import cdxml_text_to_vector_doc
        from .render.svg_renderer import render_svg_text
        from .workbench.canvas import Canvas as WbCanvas

        wb = WbCanvas.from_doc(doc, use_local_prefs=False)
        xml_s, _, _, _ = wb._build_cdxml(margin_pt=8.0, white_frame=False, center_in_frame=False)
        vdoc = cdxml_text_to_vector_doc(xml_s, pad=4.0)
        return render_svg_text(vdoc, transparent_bg=True)
    except Exception:
        return ""


def _mol_fingerprint_and_meta(wb_mol: Any) -> Tuple[str, str, str]:
    """Compute canonical deduplication key (InChIKey when RDKit resolves, else topology hash), formula & SMILES."""
    try:
        info = wb_mol.analyze()
        if info.get("ok"):
            ik = str(info.get("inchikey") or "").strip()
            fm = str(info.get("formula") or "").strip()
            smi = str(info.get("smiles") or "").strip()
            if ik:
                return f"ik:{ik}", fm, smi
            if smi:
                return f"smi:{smi}", fm, smi
    except Exception:
        pass
    nodes = wb_mol._nodes or {}
    bonds = wb_mol._bonds or []
    sig = f"n{len(nodes)}_b{len(bonds)}_" + ",".join(
        sorted(str(nd.get("label") or nd.get("element", 6)) for nd in nodes.values())
    )
    h = hashlib.sha1(sig.encode("utf-8")).hexdigest()[:16]
    return f"topo:{h}", "", ""


def _doc_from_single_item(wb: Any, it: Any, doc_id: str) -> Dict[str, Any]:
    """Build a standalone `.csmith.json` doc containing only one extracted item centered near origin."""
    from .workbench.canvas import Canvas as WbCanvas

    sub = WbCanvas(
        preset=wb.preset,
        bond_length=wb.bond_length,
        label_size=wb.label_size,
        caption_size=wb.caption_size,
        line_width=wb.line_width,
        bold_width=wb.bold_width,
        doc_id=doc_id,
        use_local_prefs=False,
    )
    cloned_it = copy.deepcopy(it)
    bx0, by0, _, _ = cloned_it.bbox()
    cloned_it.translate(-bx0, -by0)
    cloned_it.name = "asset"
    cloned_it.item_id = "asset"
    sub._items.append(cloned_it)
    return sub.to_doc(doc_id=doc_id)


def import_to_asset_vault(
    source_path: Union[str, Path],
    *,
    alias: Optional[str] = None,
    category: str = "化学结构",
    tags: Optional[Sequence[str]] = None,
    dedup: bool = True,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Extract & deduplicate molecules, 3D spheres, schemes, OR direct image/SVG/SMILES assets into Asset Vault."""
    from .workbench.canvas import Canvas as WbCanvas

    sp = Path(source_path).expanduser().resolve()
    if sp.is_file() and sp.suffix.lower() in (".png", ".jpg", ".jpeg", ".webp", ".bmp", ".svg"):
        return add_asset_to_vault(
            sp,
            alias=alias or sp.stem,
            category=category,
            tags=tags,
            home=home,
        )
    files: List[Path] = []
    if sp.is_dir():
        for ext in ("*.pptx", "*.docx", "*.cdx", "*.cdxml", "*.csmith.json"):
            files.extend(sorted(sp.glob(ext)))
    elif sp.is_file():
        files = [sp]
    else:
        return {"ok": False, "error": f"路径不存在：{sp}"}

    vault = get_vault_dir(home)
    entries = _load_vault_index(home)
    by_fp = {str(e.get("fingerprint") or ""): i for i, e in enumerate(entries) if e.get("fingerprint")}

    added = 0
    updated = 0
    skipped_dup = 0

    for fp in files:
        try:
            extracted = extract_chemdraw_from_container(fp)
        except Exception:
            continue
        for item_pack in extracted:
            doc = item_pack["doc"]
            wb = WbCanvas.from_doc(doc, use_local_prefs=False)
            mols = [it for it in wb._items if it.kind == "mol"]
            spheres = [it for it in wb._items if it.kind == "sphere"]

            # 1. Extract individual molecules with automatic chemical structure deduplication
            for m_idx, mit in enumerate(mols, 1):
                if len(mit.mol._nodes or {}) < 2:
                    continue
                fp_key, formula, smi = _mol_fingerprint_and_meta(mit.mol)
                single_doc = _doc_from_single_item(wb, mit, f"mol_{fp_key[-8:]}")
                if dedup and fp_key in by_fp:
                    # Keep the newer / cleaner copy while preserving user's Chinese alias!
                    ex = entries[by_fp[fp_key]]
                    doc_file = vault / ex["doc_file"]
                    doc_file.write_text(json.dumps(single_doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
                    svg_txt = _render_doc_thumb_svg(single_doc)
                    if svg_txt:
                        (vault / ex["svg_file"]).write_text(svg_txt, encoding="utf-8")
                    ex["updated_ts"] = round(time.time(), 2)
                    updated += 1
                    skipped_dup += 1
                    continue

                aid = f"a_{uuid.uuid4().hex[:8]}"
                doc_fn = f"{aid}.csmith.json"
                svg_fn = f"{aid}.svg"
                (vault / doc_fn).write_text(json.dumps(single_doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
                svg_txt = _render_doc_thumb_svg(single_doc)
                if svg_txt:
                    (vault / svg_fn).write_text(svg_txt, encoding="utf-8")
                default_alias = formula or f"{fp.stem}_分子{m_idx}"
                rec = {
                    "id": aid,
                    "kind": "molecule",
                    "alias": default_alias,
                    "formula": formula,
                    "smiles": smi,
                    "fingerprint": fp_key,
                    "source_file": fp.name,
                    "doc_file": doc_fn,
                    "svg_file": svg_fn if svg_txt else "",
                    "created_ts": round(time.time(), 2),
                    "updated_ts": round(time.time(), 2),
                }
                by_fp[fp_key] = len(entries)
                entries.append(rec)
                added += 1

            # 2. Extract reusable custom 3D spheres / beads (peptide, polymer, supramolecular, glycan, etc.)
            for s_idx, sit in enumerate(spheres, 1):
                lbl = str(getattr(sit, "label", "") or f"球{s_idx}").strip()
                fp_key = f"sphere:{lbl}:{getattr(sit, 'color', '')}"
                if dedup and fp_key in by_fp:
                    skipped_dup += 1
                    continue
                single_doc = _doc_from_single_item(wb, sit, f"sphere_{lbl}")
                aid = f"a_{uuid.uuid4().hex[:8]}"
                doc_fn = f"{aid}.csmith.json"
                svg_fn = f"{aid}.svg"
                (vault / doc_fn).write_text(json.dumps(single_doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
                svg_txt = _render_doc_thumb_svg(single_doc)
                if svg_txt:
                    (vault / svg_fn).write_text(svg_txt, encoding="utf-8")
                rec = {
                    "id": aid,
                    "kind": "sphere",
                    "alias": f"{lbl} 立体球",
                    "formula": "",
                    "smiles": "",
                    "fingerprint": fp_key,
                    "source_file": fp.name,
                    "doc_file": doc_fn,
                    "svg_file": svg_fn if svg_txt else "",
                    "created_ts": round(time.time(), 2),
                    "updated_ts": round(time.time(), 2),
                }
                by_fp[fp_key] = len(entries)
                entries.append(rec)
                added += 1

            # 3. Also preserve multi-item complete reaction schemes as reusable scheme blocks
            if len(wb._items) >= 2:
                scheme_sig = hashlib.sha1(
                    f"{fp.name}:{item_pack['source_entry']}:{len(wb._items)}".encode("utf-8")
                ).hexdigest()[:14]
                fp_key = f"scheme:{scheme_sig}"
                if not (dedup and fp_key in by_fp):
                    aid = f"a_{uuid.uuid4().hex[:8]}"
                    doc_fn = f"{aid}.csmith.json"
                    svg_fn = f"{aid}.svg"
                    (vault / doc_fn).write_text(json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
                    svg_txt = _render_doc_thumb_svg(doc)
                    if svg_txt:
                        (vault / svg_fn).write_text(svg_txt, encoding="utf-8")
                    rec = {
                        "id": aid,
                        "kind": "scheme",
                        "alias": item_pack["label"],
                        "formula": f"{len(mols)} 分子",
                        "smiles": "",
                        "fingerprint": fp_key,
                        "source_file": fp.name,
                        "doc_file": doc_fn,
                        "svg_file": svg_fn if svg_txt else "",
                        "created_ts": round(time.time(), 2),
                        "updated_ts": round(time.time(), 2),
                    }
                    by_fp[fp_key] = len(entries)
                    entries.append(rec)
                    added += 1

    _save_vault_index(entries, home)
    return {
        "ok": True,
        "added": added,
        "updated": updated,
        "deduplicated": skipped_dup,
        "total_assets": len(entries),
    }


def list_vault_assets(
    *,
    query: str = "",
    kind: Optional[str] = None,
    category: Optional[str] = None,
    home: Optional[Union[str, Path]] = None,
) -> List[Dict[str, Any]]:
    vault = get_vault_dir(home)
    q = str(query or "").strip().lower()
    k = str(kind or "").strip().lower()
    cat_q = str(category or "").strip().lower()
    out: List[Dict[str, Any]] = []
    for e in reversed(_load_vault_index(home)):
        if k and str(e.get("kind", "")).lower() != k:
            continue
        if cat_q and cat_q not in str(e.get("category", "")).lower():
            continue
        if q:
            tags_s = " ".join(str(t) for t in (e.get("tags") or []))
            hay = f"{e.get('alias','')} {e.get('category','')} {tags_s} {e.get('formula','')} {e.get('smiles','')} {e.get('source_file','')}".lower()
            if q not in hay:
                continue
        item = dict(e)
        item["doc_path"] = str((vault / e["doc_file"]).resolve()) if e.get("doc_file") else ""
        item["svg_path"] = str((vault / e["svg_file"]).resolve()) if e.get("svg_file") else ""
        item["image_path"] = str((vault / e["image_file"]).resolve()) if e.get("image_file") else ""
        out.append(item)
    return out


def _remove_near_white_bg_rgba(img: Any, threshold: int = 244) -> Any:
    """Optional lightweight pure-white background knockout for crisp web cutouts."""
    rgba = img.convert("RGBA")
    px = rgba.get_flattened_data() if hasattr(rgba, "get_flattened_data") else rgba.getdata()
    new_px = []
    for r, g, b, a in px:
        if a > 0 and r >= threshold and g >= threshold and b >= threshold:
            new_px.append((r, g, b, 0))
        else:
            new_px.append((r, g, b, a))
    rgba.putdata(new_px)
    bbox = rgba.getbbox()
    return rgba.crop(bbox) if bbox else rgba


def add_asset_to_vault(
    source: Union[str, Path],
    *,
    alias: str = "",
    category: str = "自定义素材",
    tags: Optional[Sequence[str]] = None,
    remove_white_bg: bool = False,
    default_width_bl: float = 3.4,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Open Asset Vault ingestion for users AND their own Agents.

    Accepts ANY custom asset format:
      - Web screenshots / Agent-cutout transparent images (.png, .jpg, .jpeg, .webp, .bmp)
      - Vector graphics (.svg)
      - ChemDraw / Office containers (.cdx, .cdxml, .csmith.json, .pptx, .docx)
      - Chemical names or SMILES strings (saved as editable single-molecule vector assets)
    """
    from .workbench.canvas import Canvas as WbCanvas
    from .workbench.mol import Mol as WbMol

    vault = get_vault_dir(home)
    entries = _load_vault_index(home)
    by_fp = {str(e.get("fingerprint") or ""): i for i, e in enumerate(entries) if e.get("fingerprint")}
    tag_list = [str(t).strip() for t in (tags or ()) if str(t).strip()]
    cat_s = str(category or "自定义素材").strip() or "自定义素材"

    src_str = str(source or "").strip()
    if not src_str:
        return {"ok": False, "error": "请提供素材文件路径、化学名或 SMILES"}
    sp = Path(src_str).expanduser()

    # 1. Existing local file: image / SVG / chemical container
    if sp.is_file():
        sp_res = sp.resolve()
        ext = sp_res.suffix.lower()
        if ext in (".pptx", ".docx", ".cdx", ".cdxml", ".csmith.json", ".json"):
            res_imp = import_to_asset_vault(sp_res, alias=alias, category=cat_s, tags=tag_list, home=home)
            if alias and res_imp.get("ok"):
                entries_now = _load_vault_index(home)
                if entries_now:
                    entries_now[-1]["alias"] = alias.strip()
                    entries_now[-1]["category"] = cat_s
                    if tag_list:
                        entries_now[-1]["tags"] = tag_list
                    _save_vault_index(entries_now, home)
                    res_imp["asset"] = dict(entries_now[-1])
            return res_imp

        raw_bytes = sp_res.read_bytes()
        sha = hashlib.sha1(raw_bytes).hexdigest()[:16]
        fp_key = f"file:{ext}:{sha}"
        eff_alias = str(alias or sp_res.stem).strip()

        if ext in (".png", ".jpg", ".jpeg", ".webp", ".bmp"):
            from PIL import Image

            aid = f"a_{uuid.uuid4().hex[:8]}"
            img_fn = f"{aid}.png"
            with Image.open(io.BytesIO(raw_bytes)) as im:
                out_im = _remove_near_white_bg_rgba(im) if remove_white_bg else im.convert("RGBA")
                w_px, h_px = out_im.size
                out_im.save(vault / img_fn, format="PNG")

            if fp_key in by_fp:
                ex = entries[by_fp[fp_key]]
                if ex.get("image_file"):
                    (vault / ex["image_file"]).unlink(missing_ok=True)
                ex["image_file"] = img_fn
                ex["alias"] = eff_alias or ex.get("alias", eff_alias)
                ex["category"] = cat_s
                ex["tags"] = list(dict.fromkeys(list(ex.get("tags") or []) + tag_list))
                ex["width_px"] = w_px
                ex["height_px"] = h_px
                ex["default_width_bl"] = float(default_width_bl)
                ex["updated_ts"] = round(time.time(), 2)
                _save_vault_index(entries, home)
                return {"ok": True, "updated": True, "asset": dict(ex), "image_path": str((vault / img_fn).resolve())}

            rec = {
                "id": aid,
                "kind": "image",
                "alias": eff_alias,
                "category": cat_s,
                "tags": tag_list,
                "formula": f"{w_px}×{h_px} px",
                "smiles": "",
                "fingerprint": fp_key,
                "source_file": sp_res.name,
                "doc_file": "",
                "svg_file": "",
                "image_file": img_fn,
                "width_px": w_px,
                "height_px": h_px,
                "default_width_bl": float(default_width_bl),
                "created_ts": round(time.time(), 2),
                "updated_ts": round(time.time(), 2),
            }
            entries.append(rec)
            _save_vault_index(entries, home)
            return {"ok": True, "added": 1, "asset": dict(rec), "image_path": str((vault / img_fn).resolve())}

        if ext == ".svg":
            aid = f"a_{uuid.uuid4().hex[:8]}"
            svg_fn = f"{aid}.svg"
            (vault / svg_fn).write_bytes(raw_bytes)
            rec = {
                "id": aid,
                "kind": "svg",
                "alias": eff_alias,
                "category": cat_s,
                "tags": tag_list,
                "formula": "SVG 矢量素材",
                "smiles": "",
                "fingerprint": fp_key,
                "source_file": sp_res.name,
                "doc_file": "",
                "svg_file": svg_fn,
                "image_file": "",
                "default_width_bl": float(default_width_bl),
                "created_ts": round(time.time(), 2),
                "updated_ts": round(time.time(), 2),
            }
            entries.append(rec)
            _save_vault_index(entries, home)
            return {"ok": True, "added": 1, "asset": dict(rec), "svg_path": str((vault / svg_fn).resolve())}

        return {"ok": False, "error": f"暂不支持该素材格式：{ext}"}

    # 2. Treat string as chemical name or SMILES -> build clean editable vector molecule asset
    try:
        mol = WbMol.stamp(src_str)
        wb_tmp = WbCanvas(preset="paper")
        h_m = wb_tmp.place(mol, at=(0.0, 0.0), name="asset_mol")
        it_m = wb_tmp.get(h_m.name)
        fp_key, formula, smi = _mol_fingerprint_and_meta(it_m.mol)
        single_doc = _doc_from_single_item(wb_tmp, it_m, f"mol_{fp_key[-8:]}")
        aid = f"a_{uuid.uuid4().hex[:8]}"
        doc_fn = f"{aid}.csmith.json"
        svg_fn = f"{aid}.svg"
        (vault / doc_fn).write_text(json.dumps(single_doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        svg_txt = _render_doc_thumb_svg(single_doc)
        if svg_txt:
            (vault / svg_fn).write_text(svg_txt, encoding="utf-8")
        rec = {
            "id": aid,
            "kind": "molecule",
            "alias": str(alias or src_str).strip(),
            "category": cat_s,
            "tags": tag_list,
            "formula": formula,
            "smiles": smi,
            "fingerprint": fp_key,
            "source_file": "agent_input",
            "doc_file": doc_fn,
            "svg_file": svg_fn if svg_txt else "",
            "image_file": "",
            "created_ts": round(time.time(), 2),
            "updated_ts": round(time.time(), 2),
        }
        entries.append(rec)
        _save_vault_index(entries, home)
        return {"ok": True, "added": 1, "asset": dict(rec), "doc_path": str((vault / doc_fn).resolve())}
    except Exception as exc:
        return {"ok": False, "error": f"无法将「{src_str}」识别为文件路径、化学名或 SMILES：{exc}"}


def save_canvas_selection_to_vault(
    wb: Any,
    item_names: Sequence[str],
    *,
    alias: str = "",
    category: str = "我的画布组件",
    tags: Optional[Sequence[str]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Save one or more live canvas items (molecules, pockets, motifs, schemes) as a reusable editable Vault asset."""
    from .workbench.canvas import Canvas as WbCanvas

    wanted = {str(n) for n in item_names}
    picked = [it for it in wb._items if it.name in wanted]
    if not picked:
        return {"ok": False, "error": "请先选中画布上的至少一个对象再收藏为素材"}

    sub_wb = WbCanvas(preset=wb.preset)
    sub_wb.bond_length = wb.bond_length
    sub_wb.label_size = wb.label_size
    sub_wb.caption_size = wb.caption_size
    sub_wb.line_width = wb.line_width
    for it in picked:
        sub_wb._items.append(copy.deepcopy(it))

    doc = sub_wb.to_doc(doc_id=f"vault_{uuid.uuid4().hex[:6]}")
    vault = get_vault_dir(home)
    entries = _load_vault_index(home)
    aid = f"a_{uuid.uuid4().hex[:8]}"
    doc_fn = f"{aid}.csmith.json"
    svg_fn = f"{aid}.svg"
    (vault / doc_fn).write_text(json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    svg_txt = _render_doc_thumb_svg(doc)
    if svg_txt:
        (vault / svg_fn).write_text(svg_txt, encoding="utf-8")

    kind_s = "molecule" if (len(picked) == 1 and picked[0].kind == "mol") else "scheme"
    formula_s = ""
    smi_s = ""
    if kind_s == "molecule":
        _, formula_s, smi_s = _mol_fingerprint_and_meta(picked[0].mol)
    else:
        formula_s = f"{len(picked)} 项组合"

    rec = {
        "id": aid,
        "kind": kind_s,
        "alias": str(alias or picked[0].name).strip(),
        "category": str(category or "我的画布组件").strip(),
        "tags": [str(t).strip() for t in (tags or ()) if str(t).strip()],
        "formula": formula_s,
        "smiles": smi_s,
        "fingerprint": f"canvas:{aid}",
        "source_file": "live_canvas",
        "doc_file": doc_fn,
        "svg_file": svg_fn if svg_txt else "",
        "image_file": "",
        "created_ts": round(time.time(), 2),
        "updated_ts": round(time.time(), 2),
    }
    entries.append(rec)
    _save_vault_index(entries, home)
    return {"ok": True, "added": 1, "asset": dict(rec), "doc_path": str((vault / doc_fn).resolve())}


def _find_vault_entry(id_or_alias: str, *, home: Optional[Union[str, Path]] = None) -> Optional[Dict[str, Any]]:
    key = str(id_or_alias or "").strip()
    if key.lower().startswith("vault:"):
        key = key[6:].strip()
    entries = _load_vault_index(home)
    hit = next((e for e in entries if e.get("id") == key or str(e.get("alias", "")).strip() == key), None)
    if hit is None and key:
        kl = key.lower()
        hit = next((e for e in entries if kl in str(e.get("alias", "")).lower()), None)
    return hit


def place_vault_asset(
    wb: Any,
    id_or_alias: str,
    *,
    target: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    width_bl: Optional[float] = None,
    name: Optional[str] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Insert ANY personal Vault asset (cutout PNG, SVG, molecule, or composite scheme) directly onto a Canvas."""
    from .workbench.canvas import Canvas as WbCanvas

    hit = _find_vault_entry(id_or_alias, home=home)
    if hit is None:
        return {"ok": False, "error": f"素材库中未找到「{id_or_alias}」"}

    vault = get_vault_dir(home)
    bl = max(1.0, float(wb.bond_length or 25.2))
    eff_w_bl = float(width_bl) if width_bl is not None else float(hit.get("default_width_bl") or 3.4)

    # Determine target anchor point in pt
    if at_bl is not None and len(at_bl) >= 2:
        dst_pt = (float(at_bl[0]) * bl, float(at_bl[1]) * bl)
    elif target:
        t_it = wb.get(target)
        bx0, by0, bx1, by1 = t_it.bbox() if callable(getattr(t_it, "bbox", None)) else t_it.bbox
        tcx, tcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
        s_low = str(side or "right").strip().lower()
        if s_low == "left":
            dst_pt = (bx0 - (0.5 * eff_w_bl + 0.8) * bl, tcy)
        elif s_low == "top":
            dst_pt = (tcx, by0 - (0.5 * eff_w_bl + 0.8) * bl)
        elif s_low == "bottom":
            dst_pt = (tcx, by1 + (0.5 * eff_w_bl + 0.8) * bl)
        else:
            dst_pt = (bx1 + (0.5 * eff_w_bl + 0.8) * bl, tcy)
    elif wb._items:
        max_x = max((it.bbox()[2] if callable(getattr(it, "bbox", None)) else it.bbox[2]) for it in wb._items)
        dst_pt = (max_x + 2.2 * bl, 0.0)
    else:
        dst_pt = (0.0, 0.0)

    # 1. Image asset (web cutout / transparent PNG) -> native Canvas.image()
    if hit.get("kind") == "image" and hit.get("image_file"):
        img_p = (vault / hit["image_file"]).resolve()
        if not img_p.is_file():
            return {"ok": False, "error": f"素材图片文件已丢失：{img_p}"}
        h_img = wb.image(img_p, width=eff_w_bl * bl, at=dst_pt, name=name or f"v_{hit['id']}")
        return {"ok": True, "asset": dict(hit), "placed_items": [h_img.name], "kind": "image"}

    # 2. Raw SVG asset -> rasterize cleanly via Qt/Pillow or wrap as image if no doc_file
    if hit.get("kind") == "svg" and hit.get("svg_file") and not hit.get("doc_file"):
        svg_p = (vault / hit["svg_file"]).resolve()
        if not svg_p.is_file():
            return {"ok": False, "error": f"素材 SVG 文件已丢失：{svg_p}"}
        # Convert SVG to high-DPI transparent PNG sibling cached inside vault so Canvas.image renders identically everywhere
        png_cache = svg_p.with_suffix(".png")
        if not png_cache.is_file():
            try:
                from PySide6.QtCore import QRectF
                from PySide6.QtGui import QImage, QPainter
                from PySide6.QtSvg import QSvgRenderer

                rend = QSvgRenderer(str(svg_p))
                dsz = rend.defaultSize()
                w_px = max(256, min(1200, int(dsz.width() * 3) if dsz.width() > 0 else 512))
                h_px = max(256, min(1200, int(dsz.height() * 3) if dsz.height() > 0 else 512))
                qim = QImage(w_px, h_px, QImage.Format.Format_ARGB32_Premultiplied)
                qim.fill(0)
                p = QPainter(qim)
                rend.render(p, QRectF(0, 0, w_px, h_px))
                p.end()
                qim.save(str(png_cache), "PNG")
            except Exception:
                return {"ok": False, "error": "SVG 素材缓存渲染需要 PySide6 QtSvg 运行时"}
        h_img = wb.image(png_cache, width=eff_w_bl * bl, at=dst_pt, name=name or f"v_{hit['id']}")
        return {"ok": True, "asset": dict(hit), "placed_items": [h_img.name], "kind": "svg"}

    # 3. Editable vector molecule / sphere / scheme (.csmith.json)
    if hit.get("doc_file"):
        doc_p = (vault / hit["doc_file"]).resolve()
        if not doc_p.is_file():
            return {"ok": False, "error": f"素材文档文件已丢失：{doc_p}"}
        src_doc = json.loads(doc_p.read_text(encoding="utf-8"))
        sub_wb = WbCanvas.from_doc(src_doc, use_local_prefs=False)
        if not sub_wb._items:
            return {"ok": False, "error": "素材文件内无可导入元素"}
        # Compute combined bbox of sub_wb items and translate cleanly to dst_pt
        bbs = [it.bbox() if callable(getattr(it, "bbox", None)) else it.bbox for it in sub_wb._items]
        scx = 0.5 * (min(b[0] for b in bbs) + max(b[2] for b in bbs))
        scy = 0.5 * (min(b[1] for b in bbs) + max(b[3] for b in bbs))
        dx_t, dy_t = dst_pt[0] - scx, dst_pt[1] - scy
        existing_names = {it.name for it in wb._items}
        placed: List[str] = []
        for idx_i, it in enumerate(sub_wb._items):
            cloned = copy.deepcopy(it)
            cloned.translate(dx_t, dy_t)
            base_nm = name if (name and len(sub_wb._items) == 1) else (f"{name}_{idx_i + 1}" if name else cloned.name)
            cand_nm = base_nm or f"v_{hit['id']}_{idx_i + 1}"
            suffix_n = 2
            while cand_nm in existing_names:
                cand_nm = f"{base_nm}_{suffix_n}"
                suffix_n += 1
            cloned.name = cand_nm
            existing_names.add(cand_nm)
            from .workbench.canvas import ItemHandle

            wb._items.append(cloned)
            wb._register_handle(ItemHandle(cloned, wb), cand_nm)
            placed.append(cand_nm)
        return {"ok": True, "asset": dict(hit), "placed_items": placed, "kind": str(hit.get("kind", "molecule"))}

    return {"ok": False, "error": f"素材「{id_or_alias}」缺少有效数据文件"}


def rename_vault_asset(
    asset_id: str,
    alias: str,
    *,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    new_alias = str(alias or "").strip()
    if not new_alias:
        return {"ok": False, "error": "别名不能为空"}
    entries = _load_vault_index(home)
    for e in entries:
        if e.get("id") == asset_id:
            e["alias"] = new_alias
            e["updated_ts"] = round(time.time(), 2)
            _save_vault_index(entries, home)
            return {"ok": True, "asset": dict(e)}
    return {"ok": False, "error": f"未找到素材 {asset_id}"}


def delete_vault_asset(asset_id: str, *, home: Optional[Union[str, Path]] = None) -> bool:
    vault = get_vault_dir(home)
    entries = _load_vault_index(home)
    kept: List[Dict[str, Any]] = []
    removed = False
    for e in entries:
        if e.get("id") == asset_id:
            removed = True
            for k in ("doc_file", "svg_file", "image_file"):
                if e.get(k):
                    (vault / e[k]).unlink(missing_ok=True)
        else:
            kept.append(e)
    if removed:
        _save_vault_index(kept, home)
    return removed


def load_vault_asset_doc(id_or_alias: str, *, home: Optional[Union[str, Path]] = None) -> Optional[Dict[str, Any]]:
    """Resolve a vault asset by exact ID or friendly Chinese alias."""
    key = str(id_or_alias or "").strip()
    if key.lower().startswith("vault:"):
        key = key[6:].strip()
    vault = get_vault_dir(home)
    entries = _load_vault_index(home)
    hit = next((e for e in entries if e.get("id") == key or str(e.get("alias", "")).strip() == key), None)
    if hit is None:
        key_l = key.lower()
        hit = next((e for e in entries if key_l and key_l in str(e.get("alias", "")).lower()), None)
    if hit is None:
        return None
    fp = vault / hit["doc_file"]
    if not fp.is_file():
        return None
    return json.loads(fp.read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# 4. Formal Experimental Image Processor & Standard Literature Citation
# ---------------------------------------------------------------------------

def prepare_formal_image(
    image_path: Union[str, Path],
    *,
    out_dir: Optional[Union[str, Path]] = None,
    crop_box: Optional[Sequence[float]] = None,
    flatten_white_bg: bool = True,
) -> Path:
    """Prepare a real experimental spectrum/photo for formal canvas export (crop + alpha-to-white fix)."""
    from PIL import Image

    src = Path(image_path).expanduser().resolve()
    if not src.is_file():
        raise FileNotFoundError(f"Image not found: {src}")
    dst_dir = Path(out_dir).expanduser().resolve() if out_dir else src.parent
    dst_dir.mkdir(parents=True, exist_ok=True)
    dst = dst_dir / f"{src.stem}_clean.png"

    with Image.open(src) as im:
        work = im.convert("RGBA")
        if crop_box is not None and len(crop_box) == 4:
            u0, v0, u1, v1 = [max(0.0, min(1.0, float(v))) for v in crop_box]
            w, h = work.size
            x0, x1 = int(round(min(u0, u1) * w)), int(round(max(u0, u1) * w))
            y0, y1 = int(round(min(v0, v1) * h)), int(round(max(v0, v1) * h))
            if x1 - x0 >= 8 and y1 - y0 >= 8:
                work = work.crop((x0, y0, x1, y1))
        if flatten_white_bg:
            bg = Image.new("RGBA", work.size, (255, 255, 255, 255))
            bg.alpha_composite(work)
            work = bg.convert("RGB")
        work.save(dst, format="PNG")
    return dst


def format_citation_rich(
    journal: str,
    year: Union[int, str],
    volume: Union[int, str] = "",
    pages: Union[int, str] = "",
    *,
    authors: str = "",
) -> str:
    """Format a publication-standard citation using ChemSmith rich-text markup (*italic*, **bold**)."""
    parts: List[str] = []
    if str(authors or "").strip():
        parts.append(f"{str(authors).strip()}, ")
    j = str(journal or "").strip()
    y = str(year or "").strip()
    v = str(volume or "").strip()
    pg = str(pages or "").strip()
    if j:
        parts.append(f"*{j}* ")
    if y:
        parts.append(f"**{y}**")
    if v:
        parts.append(f", *{v}*")
    if pg:
        parts.append(f", {pg}")
    return "".join(parts).strip()


# ---------------------------------------------------------------------------
# 5. Safe Vertical Crop (Locked Width) + Editable .pptx / .docx Publishers
# ---------------------------------------------------------------------------

def _wb_to_artifacts(
    wb: Any,
    *,
    target_width_pt: Optional[float] = None,
    crop_vertical_white: bool = True,
    margin_y_pt: float = 8.0,
    dpi: int = 300,
) -> Dict[str, Any]:
    """Render a Workbench Canvas to binary CDX + HD PNG while optionally trimming vertical blank space at fixed width."""
    from .canvas.vector_doc import cdxml_text_to_vector_doc
    from .io.normalizer import cdxml_text_to_cdx_bytes
    from .render.png_renderer import render_png

    all_bbs = [it.bbox() for it in (wb._items or [])]
    margin_x = 12.0
    if all_bbs:
        min_x = min(b[0] for b in all_bbs)
        max_x = max(b[2] for b in all_bbs)
        min_y = min(b[1] for b in all_bbs)
        max_y = max(b[3] for b in all_bbs)
        content_w = max(60.0, max_x - min_x)
        content_h = max(40.0, max_y - min_y)
    else:
        content_w, content_h = 260.0, 140.0

    # Lock horizontal frame width so molecule physical scale never drifts across figures!
    locked_fw = (
        float(target_width_pt)
        if target_width_pt is not None
        else (float(wb.frame_width_pt) if getattr(wb, "frame_width_pt", None) else content_w + 2.0 * margin_x)
    )
    locked_fw = max(locked_fw, content_w + 2.0 * margin_x)

    if crop_vertical_white:
        eff_fh = content_h + 2.0 * float(margin_y_pt)
    else:
        eff_fh = (
            float(wb.frame_height_pt)
            if getattr(wb, "frame_height_pt", None)
            else content_h + 2.0 * margin_x
        )
        eff_fh = max(eff_fh, content_h + 2.0 * float(margin_y_pt))

    xml_txt, _, _, _ = wb._build_cdxml(
        margin_pt=float(margin_y_pt) if crop_vertical_white else margin_x,
        frame_width_pt=locked_fw,
        frame_height_pt=eff_fh,
        white_frame=True,
        center_in_frame=True,
    )
    cdx_bytes = cdxml_text_to_cdx_bytes(xml_txt)
    vdoc = cdxml_text_to_vector_doc(xml_txt, pad=2.0)

    with tempfile.TemporaryDirectory() as td:
        tmp_png = Path(td) / "preview.png"
        render_png(vdoc, tmp_png, transparent=False, dpi=dpi)
        png_bytes = tmp_png.read_bytes()
        from PIL import Image

        with Image.open(io.BytesIO(png_bytes)) as im:
            px_w, px_h = im.size

    return {
        "cdxml_text": xml_txt,
        "cdx_bytes": cdx_bytes,
        "png_bytes": png_bytes,
        "width_pt": round(locked_fw, 2),
        "height_pt": round(eff_fh, 2),
        "px_w": px_w,
        "px_h": px_h,
    }


def export_safe_cropped_figure(
    wb: Any,
    out_base: Union[str, Path],
    *,
    target_width_pt: Optional[float] = None,
    margin_y_pt: float = 8.0,
    emit_cdx: bool = True,
    emit_png: bool = True,
    dpi: int = 300,
) -> Dict[str, Any]:
    """Export figure with vertical blank trimmed to prevent Word cross-page voids while strictly locking width."""
    art = _wb_to_artifacts(
        wb,
        target_width_pt=target_width_pt,
        crop_vertical_white=True,
        margin_y_pt=margin_y_pt,
        dpi=dpi,
    )
    base = Path(out_base).expanduser().resolve()
    base.parent.mkdir(parents=True, exist_ok=True)
    out: Dict[str, Any] = {
        "ok": True,
        "locked_width_pt": art["width_pt"],
        "cropped_height_pt": art["height_pt"],
    }
    if emit_cdx:
        cdx_p = base.with_suffix(".cdx")
        cdx_p.write_bytes(art["cdx_bytes"])
        out["cdx"] = str(cdx_p)
    if emit_png:
        png_p = base.with_suffix(".png")
        png_p.write_bytes(art["png_bytes"])
        out["png"] = str(png_p)
    return out


def _resolve_wb_item(item: Any) -> Any:
    from .workbench.canvas import Canvas as WbCanvas

    if hasattr(item, "_wb"):
        return item._wb
    if isinstance(item, WbCanvas):
        return item
    if isinstance(item, dict):
        return WbCanvas.from_doc(item, use_local_prefs=False)
    if isinstance(item, (str, Path)):
        p = Path(item).expanduser().resolve()
        if p.name.endswith(".csmith.json"):
            return WbCanvas.from_doc(p, use_local_prefs=False)
        if p.suffix.lower() == ".cdxml":
            return WbCanvas.from_cdxml(p, use_local_prefs=False)
        if p.suffix.lower() == ".cdx":
            from .io.normalizer import cdx_bytes_to_cdxml_text

            return WbCanvas.from_cdxml(cdx_bytes_to_cdxml_text(p.read_bytes()), use_local_prefs=False)
    raise TypeError(f"Unsupported figure source for Office export: {type(item).__name__}")


def _verify_ole_with_chemdraw_com(cdx_bytes: bytes) -> Dict[str, Any]:
    """Optional verification pass using local ChemDraw COM when user requests strict version sign-off."""
    if os.name != "nt":
        return {"verified": False, "reason": "ChemDraw COM verification is Windows-only"}
    try:
        import win32com.client  # type: ignore

        with tempfile.TemporaryDirectory() as td:
            fp = Path(td) / "verify.cdx"
            fp.write_bytes(cdx_bytes)
            app = win32com.client.Dispatch("ChemDraw.Application")
            doc = app.Documents.Open(str(fp))
            ok = doc is not None
            if doc is not None:
                doc.Close(False)
            return {"verified": ok, "engine": "ChemDraw.Application"}
    except Exception as exc:
        return {"verified": False, "reason": str(exc)}


def export_editable_pptx(
    figures: Sequence[Any],
    out_pptx: Union[str, Path],
    *,
    slide_titles: Optional[Sequence[str]] = None,
    crop_vertical_white: bool = False,
    dpi: int = 300,
    verify_with_chemdraw_com: bool = False,
) -> Dict[str, Any]:
    """Build a standard 16:9 `.pptx` where every slide holds a true double-click-editable ChemDraw OLE2 object."""
    if not figures:
        return {"ok": False, "error": "至少需要一张化学图才能导出 PPT"}

    out_p = Path(out_pptx).expanduser().resolve()
    out_p.parent.mkdir(parents=True, exist_ok=True)

    # 16:9 widescreen dimensions in EMU (1 pt = 12700 EMU): 13.333 in x 7.5 in
    slide_w_emu = 12192000
    slide_h_emu = 6858000
    margin_emu = 360000

    slides_data: List[Dict[str, Any]] = []
    com_checks: List[Dict[str, Any]] = []
    for idx, fig in enumerate(figures, 1):
        wb = _resolve_wb_item(fig)
        art = _wb_to_artifacts(wb, crop_vertical_white=crop_vertical_white, dpi=dpi)
        ole_bytes = build_chemdraw_ole2_bytes(art["cdx_bytes"])
        if verify_with_chemdraw_com:
            com_checks.append(_verify_ole_with_chemdraw_com(art["cdx_bytes"]))

        # Fit proportionally inside 16:9 slide
        max_w = slide_w_emu - 2 * margin_emu
        top_y = margin_emu + (420000 if (slide_titles and idx <= len(slide_titles) and slide_titles[idx - 1]) else 0)
        max_h = slide_h_emu - top_y - margin_emu
        nat_w = max(1, int(round(art["width_pt"] * 12700)))
        nat_h = max(1, int(round(art["height_pt"] * 12700)))
        sc = min(max_w / nat_w, max_h / nat_h)
        w_emu = int(round(nat_w * sc))
        h_emu = int(round(nat_h * sc))
        x_emu = (slide_w_emu - w_emu) // 2
        y_emu = top_y + (max_h - h_emu) // 2

        slides_data.append(
            {
                "idx": idx,
                "title": str(slide_titles[idx - 1]) if (slide_titles and idx <= len(slide_titles)) else "",
                "ole_bytes": ole_bytes,
                "png_bytes": art["png_bytes"],
                "x": x_emu,
                "y": y_emu,
                "cx": w_emu,
                "cy": h_emu,
            }
        )

    # Pure OpenXML `.pptx` writer (zero bloated template residue, 100% native PowerPoint/WPS OLE2 support)
    with zipfile.ZipFile(out_p, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        ct_overrides = [
            '<Override PartName="/ppt/presentation.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.presentation.main+xml"/>',
            '<Override PartName="/ppt/slideMasters/slideMaster1.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slideMaster+xml"/>',
            '<Override PartName="/ppt/slideLayouts/slideLayout1.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slideLayout+xml"/>',
        ]
        for sd in slides_data:
            ct_overrides.append(
                f'<Override PartName="/ppt/slides/slide{sd["idx"]}.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slide+xml"/>'
            )

        zf.writestr(
            "[Content_Types].xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            '<Default Extension="png" ContentType="image/png"/>'
            '<Default Extension="bin" ContentType="application/vnd.openxmlformats-officedocument.oleObject"/>'
            + "".join(ct_overrides)
            + "</Types>",
        )

        zf.writestr(
            "_rels/.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="ppt/presentation.xml"/>'
            "</Relationships>",
        )

        pres_rels = [
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideMaster" Target="slideMasters/slideMaster1.xml"/>'
        ]
        sld_id_lst = []
        for sd in slides_data:
            rid = f"rId{sd['idx'] + 1}"
            pres_rels.append(
                f'<Relationship Id="{rid}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slide" Target="slides/slide{sd["idx"]}.xml"/>'
            )
            sld_id_lst.append(f'<p:sldId id="{255 + sd["idx"]}" r:id="{rid}"/>')

        zf.writestr(
            "ppt/_rels/presentation.xml.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            + "".join(pres_rels)
            + "</Relationships>",
        )

        zf.writestr(
            "ppt/presentation.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<p:presentation xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
            'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">'
            '<p:sldMasterIdLst><p:sldMasterId id="2147483648" r:id="rId1"/></p:sldMasterIdLst>'
            f'<p:sldIdLst>{"".join(sld_id_lst)}</p:sldIdLst>'
            f'<p:sldSz cx="{slide_w_emu}" cy="{slide_h_emu}"/>'
            '<p:notesSz cx="6858000" cy="9144000"/>'
            "</p:presentation>",
        )

        zf.writestr(
            "ppt/slideMasters/slideMaster1.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<p:sldMaster xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
            'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">'
            '<p:cSld><p:bg><p:bgPr><a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill><a:effectLst/></p:bgPr></p:bg>'
            '<p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr><p:grpSpPr/></p:spTree></p:cSld>'
            '<p:clrMap bg1="lt1" tx1="dk1" bg2="lt2" tx2="dk2" accent1="accent1" accent2="accent2" accent3="accent3" accent4="accent4" accent5="accent5" accent6="accent6" hlink="hlink" folHlink="folHlink"/>'
            '<p:sldLayoutIdLst><p:sldLayoutId id="2147483649" r:id="rId1"/></p:sldLayoutIdLst>'
            "</p:sldMaster>",
        )
        zf.writestr(
            "ppt/slideMasters/_rels/slideMaster1.xml.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideLayout" Target="../slideLayouts/slideLayout1.xml"/>'
            "</Relationships>",
        )
        zf.writestr(
            "ppt/slideLayouts/slideLayout1.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<p:sldLayout xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
            'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" type="blank" preserve="1">'
            '<p:cSld name="Blank"><p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr><p:grpSpPr/></p:spTree></p:cSld>'
            "</p:sldLayout>",
        )
        zf.writestr(
            "ppt/slideLayouts/_rels/slideLayout1.xml.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideMaster" Target="../slideMasters/slideMaster1.xml"/>'
            "</Relationships>",
        )

        for sd in slides_data:
            i = sd["idx"]
            zf.writestr(f"ppt/embeddings/oleObject{i}.bin", sd["ole_bytes"])
            zf.writestr(f"ppt/media/image{i}.png", sd["png_bytes"])
            zf.writestr(
                f"ppt/slides/_rels/slide{i}.xml.rels",
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideLayout" Target="../slideLayouts/slideLayout1.xml"/>'
                f'<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/oleObject" Target="../embeddings/oleObject{i}.bin"/>'
                f'<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="../media/image{i}.png"/>'
                "</Relationships>",
            )

            title_xml = ""
            if sd["title"]:
                title_xml = (
                    '<p:sp><p:nvSpPr><p:cNvPr id="2" name="Title"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr>'
                    f'<p:spPr><a:xfrm><a:off x="{margin_emu}" y="180000"/><a:ext cx="{slide_w_emu - 2 * margin_emu}" cy="400000"/></a:xfrm>'
                    '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr>'
                    f'<p:txBody><a:bodyPr/><a:lstStyle/><a:p><a:r><a:rPr lang="zh-CN" sz="2000" b="1"/><a:t>{xml_escape(sd["title"])}</a:t></a:r></a:p></p:txBody></p:sp>'
                )

            ole_frame = (
                '<p:graphicFrame>'
                '<p:nvGraphicFramePr><p:cNvPr id="3" name="CS ChemDraw Drawing"/><p:cNvGraphicFramePr><a:graphicFrameLocks noChangeAspect="1"/></p:cNvGraphicFramePr><p:nvPr/></p:nvGraphicFramePr>'
                f'<p:xfrm><a:off x="{sd["x"]}" y="{sd["y"]}"/><a:ext cx="{sd["cx"]}" cy="{sd["cy"]}"/></p:xfrm>'
                '<a:graphic><a:graphicData uri="http://schemas.openxmlformats.org/presentationml/2006/ole">'
                f'<p:oleObj name="CS ChemDraw Drawing" r:id="rId2" imgW="{sd["cx"]}" imgH="{sd["cy"]}" progId="ChemDraw.Document.6.0">'
                '<p:embed/>'
                '<p:pic><p:nvPicPr><p:cNvPr id="4" name="ChemDraw Preview"/><p:cNvPicPr/><p:nvPr/></p:nvPicPr>'
                '<p:blipFill><a:blip r:embed="rId3"/><a:stretch><a:fillRect/></a:stretch></p:blipFill>'
                f'<p:spPr><a:xfrm><a:off x="{sd["x"]}" y="{sd["y"]}"/><a:ext cx="{sd["cx"]}" cy="{sd["cy"]}"/></a:xfrm>'
                '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr></p:pic>'
                '</p:oleObj></a:graphicData></a:graphic></p:graphicFrame>'
            )

            zf.writestr(
                f"ppt/slides/slide{i}.xml",
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<p:sld xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
                'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
                'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">'
                f'<p:cSld><p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr><p:grpSpPr/>{title_xml}{ole_frame}</p:spTree></p:cSld>'
                "</p:sld>",
            )

    res: Dict[str, Any] = {"ok": True, "path": str(out_p), "slide_count": len(slides_data)}
    if verify_with_chemdraw_com:
        res["chemdraw_com_checks"] = com_checks
    return res


def export_editable_docx(
    figures: Sequence[Any],
    out_docx: Union[str, Path],
    *,
    captions: Optional[Sequence[str]] = None,
    a4_width_cm: float = 15.0,
    crop_vertical_white: bool = True,
    dpi: int = 300,
    verify_with_chemdraw_com: bool = False,
) -> Dict[str, Any]:
    """Build a standard A4 `.docx` with safe-cropped, width-locked, double-click-editable ChemDraw OLE2 figures."""
    if not figures:
        return {"ok": False, "error": "至少需要一张化学图才能导出 Word 文档"}

    out_p = Path(out_docx).expanduser().resolve()
    out_p.parent.mkdir(parents=True, exist_ok=True)
    target_w_pt = float(a4_width_cm) * 28.3464567

    items_data: List[Dict[str, Any]] = []
    com_checks: List[Dict[str, Any]] = []
    for idx, fig in enumerate(figures, 1):
        wb = _resolve_wb_item(fig)
        art = _wb_to_artifacts(
            wb,
            target_width_pt=target_w_pt,
            crop_vertical_white=crop_vertical_white,
            dpi=dpi,
        )
        ole_bytes = build_chemdraw_ole2_bytes(art["cdx_bytes"])
        if verify_with_chemdraw_com:
            com_checks.append(_verify_ole_with_chemdraw_com(art["cdx_bytes"]))
        scale = min(1.0, target_w_pt / max(1.0, art["width_pt"]))
        disp_w_pt = round(art["width_pt"] * scale, 2)
        disp_h_pt = round(art["height_pt"] * scale, 2)
        items_data.append(
            {
                "idx": idx,
                "caption": str(captions[idx - 1]) if (captions and idx <= len(captions)) else "",
                "ole_bytes": ole_bytes,
                "png_bytes": art["png_bytes"],
                "w_pt": disp_w_pt,
                "h_pt": disp_h_pt,
            }
        )

    with zipfile.ZipFile(out_p, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(
            "[Content_Types].xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            '<Default Extension="png" ContentType="image/png"/>'
            '<Default Extension="bin" ContentType="application/vnd.openxmlformats-officedocument.oleObject"/>'
            '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
            "</Types>",
        )
        zf.writestr(
            "_rels/.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>'
            "</Relationships>",
        )

        doc_rels: List[str] = []
        body_paras: List[str] = []
        for it in items_data:
            i = it["idx"]
            rid_ole = f"rIdOle{i}"
            rid_img = f"rIdImg{i}"
            zf.writestr(f"word/embeddings/oleObject{i}.bin", it["ole_bytes"])
            zf.writestr(f"word/media/image{i}.png", it["png_bytes"])
            doc_rels.append(
                f'<Relationship Id="{rid_ole}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/oleObject" Target="embeddings/oleObject{i}.bin"/>'
            )
            doc_rels.append(
                f'<Relationship Id="{rid_img}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="media/image{i}.png"/>'
            )
            body_paras.append(
                '<w:p><w:pPr><w:jc w:val="center"/></w:pPr><w:r><w:object>'
                f'<v:shape id="_x0000_i10{i}" style="width:{it["w_pt"]}pt;height:{it["h_pt"]}pt" o:ole="">'
                f'<v:imagedata r:id="{rid_img}" o:title=""/>'
                '</v:shape>'
                f'<o:OLEObject Type="Embed" ProgID="ChemDraw.Document.6.0" ShapeID="_x0000_i10{i}" DrawAspect="Content" ObjectID="_{1000 + i}" r:id="{rid_ole}"/>'
                '</w:object></w:r></w:p>'
            )
            if it["caption"]:
                body_paras.append(
                    f'<w:p><w:pPr><w:jc w:val="center"/></w:pPr><w:r><w:t>{xml_escape(it["caption"])}</w:t></w:r></w:p>'
                )

        zf.writestr(
            "word/_rels/document.xml.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            + "".join(doc_rels)
            + "</Relationships>",
        )
        # Standard A4 page size (11906 x 16838 twips)
        zf.writestr(
            "word/document.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
            'xmlns:v="urn:schemas-microsoft-com:vml" '
            'xmlns:o="urn:schemas-microsoft-com:office:office">'
            f'<w:body>{"".join(body_paras)}'
            '<w:sectPr><w:pgSz w:w="11906" w:h="16838"/><w:pgMar w:top="1440" w:right="1700" w:bottom="1440" w:left="1700"/></w:sectPr>'
            "</w:body></w:document>",
        )

    res: Dict[str, Any] = {"ok": True, "path": str(out_p), "figure_count": len(items_data)}
    if verify_with_chemdraw_com:
        res["chemdraw_com_checks"] = com_checks
    return res
