"""Windows native ChemDraw binary CDX + PNG/DIB bidirectional clipboard bridge.

Pure standard-library Win32 (`ctypes`) implementation with zero external OS dependencies:
- Copy (`copy_to_clipboard`): writes native `"ChemDraw Interchange Format"` (`.cdx` binary),
  `"PNG"`, and standard `CF_DIB` bitmap simultaneously so `Ctrl+V` pastes editable chemical
  structures directly into desktop ChemDraw AND crisp high-DPI figures into PowerPoint/Word.
- Paste (`read_cdx_from_clipboard`): reads `"ChemDraw Interchange Format"` (or CDXML fallback)
  copied via `Ctrl+C` in desktop ChemDraw and returns clean CDXML ready for `Canvas.import_from`.
"""

from __future__ import annotations

import ctypes
import io
import sys
import time
from pathlib import Path
from typing import Any, Dict, Optional, Tuple, Union

from .io.normalizer import cdx_bytes_to_cdxml_text, cdxml_text_to_cdx_bytes

__all__ = [
    "CDX_CLIPBOARD_FORMAT_NAME",
    "PNG_CLIPBOARD_FORMAT_NAME",
    "build_clipboard_payloads",
    "copy_to_clipboard",
    "read_cdx_from_clipboard",
]

CDX_CLIPBOARD_FORMAT_NAME = "ChemDraw Interchange Format"
CDXML_CLIPBOARD_FORMAT_NAME = "ChemDraw XML"
PNG_CLIPBOARD_FORMAT_NAME = "PNG"

_CF_DIB = 8
_CF_UNICODETEXT = 13
_GMEM_MOVEABLE = 0x0002
_GMEM_ZEROINIT = 0x0040


def _png_bytes_to_dib_bytes(png_bytes: bytes) -> Optional[bytes]:
    """Convert PNG bytes to a Windows CF_DIB payload (BMP minus 14-byte BITMAPFILEHEADER)."""
    try:
        from PIL import Image

        im = Image.open(io.BytesIO(png_bytes))
        if im.mode in ("RGBA", "LA", "P"):
            bg = Image.new("RGB", im.size, (255, 255, 255))
            im_rgba = im.convert("RGBA")
            bg.paste(im_rgba, mask=im_rgba.split()[-1])
            im = bg
        else:
            im = im.convert("RGB")
        buf = io.BytesIO()
        im.save(buf, format="BMP")
        raw_bmp = buf.getvalue()
        if len(raw_bmp) > 14:
            return raw_bmp[14:]
    except Exception:
        return None
    return None


def build_clipboard_payloads(
    source: Union[str, Path, Any],
    *,
    include_png: bool = True,
    width_px: int = 2000,
) -> Dict[str, Any]:
    """Build native binary `.cdx`, optional `.png`, and optional `CF_DIB` byte payloads from a Canvas or file.

    Cross-platform pure helper (works on Linux/macOS/Windows for deterministic testing).
    """
    from .live import Canvas as LiveCanvas
    from .render.preview import render_preview
    from .workbench.canvas import Canvas as WBCanvas

    cdxml_text: Optional[str] = None
    cdx_bytes: Optional[bytes] = None
    png_bytes: Optional[bytes] = None

    def _wb_xml(wb_cv: Any) -> str:
        raw = wb_cv.to_cdxml_text()
        return raw[0] if isinstance(raw, tuple) else str(raw)

    if isinstance(source, LiveCanvas):
        cdxml_text = _wb_xml(source._wb)
        cdx_bytes = cdxml_text_to_cdx_bytes(cdxml_text)
    elif isinstance(source, WBCanvas):
        cdxml_text = _wb_xml(source)
        cdx_bytes = cdxml_text_to_cdx_bytes(cdxml_text)
    else:
        p = Path(source)
        suf = p.suffix.lower()
        if p.name.endswith(".csmith.json") or suf == ".json":
            cv = LiveCanvas.open(p, use_local_prefs=False)
            cdxml_text = _wb_xml(cv._wb)
            cdx_bytes = cdxml_text_to_cdx_bytes(cdxml_text)
        elif suf == ".cdxml":
            cdxml_text = p.read_text(encoding="utf-8")
            cdx_bytes = cdxml_text_to_cdx_bytes(cdxml_text)
        elif suf == ".cdx":
            cdx_bytes = p.read_bytes()
            cdxml_text = cdx_bytes_to_cdxml_text(cdx_bytes)
        else:
            raise ValueError(f"Unsupported clipboard source {source!r}; expected Canvas, .csmith.json, .cdxml, or .cdx.")

    if include_png and cdxml_text:
        import tempfile

        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            tmp_xml = td_p / "clip.cdxml"
            tmp_png = td_p / "clip.png"
            tmp_xml.write_text(cdxml_text, encoding="utf-8")
            render_preview(tmp_xml, out_svg=None, out_png=tmp_png, width_px=int(width_px))
            if tmp_png.is_file():
                png_bytes = tmp_png.read_bytes()

    dib_bytes = _png_bytes_to_dib_bytes(png_bytes) if png_bytes else None
    return {
        "cdx_bytes": cdx_bytes,
        "cdxml_text": cdxml_text,
        "png_bytes": png_bytes,
        "dib_bytes": dib_bytes,
    }


def _win32_setup() -> Tuple[Any, Any]:
    user32 = ctypes.windll.user32
    kernel32 = ctypes.windll.kernel32

    user32.OpenClipboard.argtypes = [ctypes.c_void_p]
    user32.OpenClipboard.restype = ctypes.c_int
    user32.CloseClipboard.argtypes = []
    user32.CloseClipboard.restype = ctypes.c_int
    user32.EmptyClipboard.argtypes = []
    user32.EmptyClipboard.restype = ctypes.c_int
    user32.RegisterClipboardFormatW.argtypes = [ctypes.c_wchar_p]
    user32.RegisterClipboardFormatW.restype = ctypes.c_uint
    user32.SetClipboardData.argtypes = [ctypes.c_uint, ctypes.c_void_p]
    user32.SetClipboardData.restype = ctypes.c_void_p
    user32.GetClipboardData.argtypes = [ctypes.c_uint]
    user32.GetClipboardData.restype = ctypes.c_void_p
    user32.IsClipboardFormatAvailable.argtypes = [ctypes.c_uint]
    user32.IsClipboardFormatAvailable.restype = ctypes.c_int

    kernel32.GlobalAlloc.argtypes = [ctypes.c_uint, ctypes.c_size_t]
    kernel32.GlobalAlloc.restype = ctypes.c_void_p
    kernel32.GlobalLock.argtypes = [ctypes.c_void_p]
    kernel32.GlobalLock.restype = ctypes.c_void_p
    kernel32.GlobalUnlock.argtypes = [ctypes.c_void_p]
    kernel32.GlobalUnlock.restype = ctypes.c_int
    kernel32.GlobalSize.argtypes = [ctypes.c_void_p]
    kernel32.GlobalSize.restype = ctypes.c_size_t
    kernel32.GlobalFree.argtypes = [ctypes.c_void_p]
    kernel32.GlobalFree.restype = ctypes.c_void_p
    return user32, kernel32


def _open_clipboard_retry(user32: Any, retries: int = 8) -> bool:
    for _ in range(retries):
        if user32.OpenClipboard(None):
            return True
        time.sleep(0.03)
    return False


def _set_win32_bytes(user32: Any, kernel32: Any, fmt_id: int, data: bytes) -> bool:
    if not data:
        return False
    hmem = kernel32.GlobalAlloc(_GMEM_MOVEABLE | _GMEM_ZEROINIT, len(data))
    if not hmem:
        return False
    ptr = kernel32.GlobalLock(hmem)
    if not ptr:
        kernel32.GlobalFree(hmem)
        return False
    try:
        ctypes.memmove(ptr, data, len(data))
    finally:
        kernel32.GlobalUnlock(hmem)
    res = user32.SetClipboardData(int(fmt_id), hmem)
    if not res:
        kernel32.GlobalFree(hmem)
        return False
    return True


def _get_win32_bytes(user32: Any, kernel32: Any, fmt_id: int) -> Optional[bytes]:
    if not user32.IsClipboardFormatAvailable(int(fmt_id)):
        return None
    hmem = user32.GetClipboardData(int(fmt_id))
    if not hmem:
        return None
    sz = int(kernel32.GlobalSize(hmem))
    if sz <= 0:
        return None
    ptr = kernel32.GlobalLock(hmem)
    if not ptr:
        return None
    try:
        return ctypes.string_at(ptr, sz)
    finally:
        kernel32.GlobalUnlock(hmem)


def copy_to_clipboard(
    source: Union[str, Path, Any],
    *,
    include_png: bool = True,
    width_px: int = 2000,
) -> Dict[str, Any]:
    """Copy a live ChemSmith canvas or file to the Windows clipboard as native CDX + PNG + CF_DIB."""
    if sys.platform != "win32":
        return {"ok": False, "error": "Native CDX clipboard bridge is only available on Windows (win32)."}

    payloads = build_clipboard_payloads(source, include_png=include_png, width_px=width_px)
    cdx_b = payloads["cdx_bytes"]
    png_b = payloads["png_bytes"]
    dib_b = payloads["dib_bytes"]

    user32, kernel32 = _win32_setup()
    fmt_cdx = user32.RegisterClipboardFormatW(CDX_CLIPBOARD_FORMAT_NAME)
    fmt_png = user32.RegisterClipboardFormatW(PNG_CLIPBOARD_FORMAT_NAME)

    if not _open_clipboard_retry(user32):
        return {"ok": False, "error": "Could not open Windows clipboard (locked by another application)."}

    written: list[str] = []
    try:
        user32.EmptyClipboard()
        if cdx_b and fmt_cdx and _set_win32_bytes(user32, kernel32, fmt_cdx, cdx_b):
            written.append(CDX_CLIPBOARD_FORMAT_NAME)
        if png_b and fmt_png and _set_win32_bytes(user32, kernel32, fmt_png, png_b):
            written.append(PNG_CLIPBOARD_FORMAT_NAME)
        if dib_b and _set_win32_bytes(user32, kernel32, _CF_DIB, dib_b):
            written.append("CF_DIB")
    finally:
        user32.CloseClipboard()

    return {
        "ok": bool(written),
        "formats": written,
        "cdx_bytes": len(cdx_b or b""),
        "png_bytes": len(png_b or b""),
    }


def read_cdx_from_clipboard() -> Dict[str, Any]:
    """Read native ChemDraw binary CDX (or CDXML text fallback) from the Windows clipboard."""
    if sys.platform != "win32":
        return {"ok": False, "error": "Native CDX clipboard bridge is only available on Windows (win32)."}

    user32, kernel32 = _win32_setup()
    fmt_cdx = user32.RegisterClipboardFormatW(CDX_CLIPBOARD_FORMAT_NAME)
    fmt_cdxml = user32.RegisterClipboardFormatW(CDXML_CLIPBOARD_FORMAT_NAME)

    if not _open_clipboard_retry(user32):
        return {"ok": False, "error": "Could not open Windows clipboard."}

    raw_cdx: Optional[bytes] = None
    raw_cdxml: Optional[str] = None
    source_fmt = ""
    try:
        if fmt_cdx:
            b = _get_win32_bytes(user32, kernel32, fmt_cdx)
            if b and b.startswith(b"VjCD0100"):
                raw_cdx = b
                source_fmt = CDX_CLIPBOARD_FORMAT_NAME
        if raw_cdx is None and fmt_cdxml:
            b_xml = _get_win32_bytes(user32, kernel32, fmt_cdxml)
            if b_xml:
                txt = b_xml.decode("utf-8", errors="replace").rstrip("\x00")
                if "<CDXML" in txt:
                    raw_cdxml = txt
                    source_fmt = CDXML_CLIPBOARD_FORMAT_NAME
        if raw_cdx is None and raw_cdxml is None:
            b_txt = _get_win32_bytes(user32, kernel32, _CF_UNICODETEXT)
            if b_txt:
                txt = b_txt.decode("utf-16-le", errors="replace").rstrip("\x00")
                if "<CDXML" in txt:
                    raw_cdxml = txt
                    source_fmt = "CF_UNICODETEXT"
    finally:
        user32.CloseClipboard()

    if raw_cdx is not None:
        xml_text = cdx_bytes_to_cdxml_text(raw_cdx)
        return {"ok": True, "format": source_fmt, "cdx_bytes": len(raw_cdx), "cdxml": xml_text}
    if raw_cdxml is not None:
        return {"ok": True, "format": source_fmt, "cdx_bytes": 0, "cdxml": raw_cdxml}
    return {"ok": False, "error": "Clipboard does not contain ChemDraw CDX or CDXML data."}
