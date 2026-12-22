"""External ChemDraw CDX/CDXML normalizer with pure-Python binary CDX codec.

Provides one-click cleanup for externally authored desktop ChemDraw ``.cdx`` and
``.cdxml`` files:
1. Pure-Python clean-room binary CDX (``VjCD0100``) <-> CDXML conversion.
2. Decorative outer slide-border frame and header/footer bar stripping while
   preserving small interior legend/catalyst boxes.
3. Text (or full-document) monochrome normalization to pure black.
4. Font family unification (with CJK and Symbol-font preservation) and optional
   label/caption font-size overrides.
5. Proportional bond-length rescaling across all 2D/3D coordinates and metrics.
6. Tight-crop page normalization with configurable margins and optional CDX,
   SVG, and PNG output generation.
"""

from __future__ import annotations

import math
import re
import struct
import xml.etree.ElementTree as ET
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

from ..render.preview import render_preview

_CDX_HEADER = b"VjCD0100\x04\x03\x02\x01\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00"
_CDXML_DECLARATION = (
    '<?xml version="1.0" encoding="UTF-8" ?>\n'
    '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >\n'
)

# ---------------------------------------------------------------------------
# Pure-Python binary CDX <-> CDXML specification tables
# ---------------------------------------------------------------------------

_CDX_OBJ_TO_TAG: Dict[int, str] = {
    0x8000: "CDXML",
    0x8001: "page",
    0x8002: "group",
    0x8003: "fragment",
    0x8004: "n",
    0x8005: "b",
    0x8006: "t",
    0x8007: "graphic",
    0x8008: "curve",
    0x8009: "embeddedobject",
    0x800A: "altgroup",
    0x800B: "templategrid",
    0x800C: "regnum",
    0x800D: "scheme",
    0x800E: "step",
    0x8011: "objecttag",
    0x8017: "bracketedgroup",
    0x8018: "bracketattachment",
    0x8019: "crossingbond",
    0x8021: "arrow",
    0x8024: "orbital",
}
_TAG_TO_CDX_OBJ: Dict[str, int] = {v: k for k, v in _CDX_OBJ_TO_TAG.items()}

_CHARSET_ID_TO_NAME: Dict[int, str] = {
    0: "iso-8859-1",
    932: "Shift_JIS",
    936: "GB2312",
    949: "EUC-KR",
    950: "Big5",
    1200: "UTF-16",
    1250: "iso-8859-2",
    1251: "Windows-1251",
    1252: "iso-8859-1",
    10000: "x-mac-roman",
    10001: "Shift_JIS",
    10002: "Big5",
    10008: "GB2312",
    65001: "UTF-8",
}
_CHARSET_NAME_TO_ID: Dict[str, int] = {
    "iso-8859-1": 1252,
    "windows-1252": 1252,
    "iso-8859-2": 1250,
    "windows-1251": 1251,
    "x-mac-roman": 10000,
    "shift_jis": 932,
    "gb2312": 936,
    "gbk": 936,
    "big5": 950,
    "euc-kr": 949,
    "utf-8": 65001,
    "utf-16": 1200,
}

_NODE_TYPE_MAP: Dict[int, str] = {
    0: "Unspecified",
    1: "Element",
    2: "ElementList",
    3: "ElementListNickname",
    4: "Nickname",
    5: "Fragment",
    6: "Formula",
    7: "GenericNickname",
    8: "AnonymousAlternativeGroup",
    9: "NamedAlternativeGroup",
    10: "MultiAttachment",
    11: "VariableAttachment",
    12: "ExternalConnectionPoint",
    13: "LinkNode",
}
_NODE_TYPE_REV = {v: k for k, v in _NODE_TYPE_MAP.items()}

_LABEL_DISPLAY_MAP: Dict[int, str] = {
    0: "Auto",
    1: "Left",
    2: "Center",
    3: "Right",
    4: "Above",
    5: "Below",
    6: "BestInitial",
}
_LABEL_DISPLAY_REV = {v: k for k, v in _LABEL_DISPLAY_MAP.items()}

_RADICAL_MAP: Dict[int, str] = {
    0: "None",
    1: "Singlet",
    2: "Doublet",
    3: "Triplet",
}
_RADICAL_REV = {v: k for k, v in _RADICAL_MAP.items()}

_GEOMETRY_MAP: Dict[int, str] = {
    0: "Unknown",
    1: "1D",
    2: "Linear",
    3: "Bent",
    4: "TrigonalPlanar",
    5: "TrigonalPyramidal",
    6: "SquarePlanar",
    7: "Tetrahedral",
    8: "TrigonalBipyramidal",
    9: "SquarePyramidal",
    10: "5",
    11: "Octahedral",
    12: "6",
    13: "7",
    14: "8",
    15: "9",
    16: "10",
}
_GEOMETRY_REV = {v: k for k, v in _GEOMETRY_MAP.items()}

_AS_MAP: Dict[int, str] = {
    0: "U",
    1: "N",
    2: "R",
    3: "S",
    4: "r",
    5: "s",
    6: "u",
}
_AS_REV = {v: k for k, v in _AS_MAP.items()}

_BOND_ORDER_MAP: Dict[int, str] = {
    0x0001: "1",
    0x0002: "2",
    0x0004: "3",
    0x0008: "4",
    0x0010: "5",
    0x0020: "6",
    0x0040: "0.5",
    0x0080: "1.5",
    0x0100: "2.5",
    0x0200: "3.5",
    0x0400: "4.5",
    0x0800: "5.5",
    0x1000: "dative",
    0x2000: "ionic",
    0x4000: "hydrogen",
    0x8000: "threecenter",
}
_BOND_ORDER_REV = {v: k for k, v in _BOND_ORDER_MAP.items()}

_BOND_DISPLAY_MAP: Dict[int, str] = {
    0: "Solid",
    1: "Dash",
    2: "Hash",
    3: "WedgedHashBegin",
    4: "WedgedHashEnd",
    5: "Bold",
    6: "WedgeBegin",
    7: "WedgeEnd",
    8: "Wavy",
    9: "HollowWedgeBegin",
    10: "HollowWedgeEnd",
    11: "WavyWedgeBegin",
    12: "WavyWedgeEnd",
    13: "Dot",
    14: "DashDot",
}
_BOND_DISPLAY_REV = {v: k for k, v in _BOND_DISPLAY_MAP.items()}

_DOUBLE_POS_MAP: Dict[int, str] = {
    0: "Center",
    1: "Right",
    2: "Left",
    256: "Center",
    257: "Right",
    258: "Left",
}
_DOUBLE_POS_REV = {"Center": 256, "Right": 257, "Left": 258}

_JUSTIFICATION_MAP: Dict[int, str] = {
    -1: "Right",
    0: "Left",
    1: "Center",
    2: "Full",
    3: "Above",
    4: "Below",
    5: "Auto",
    -2: "BestInitial",
}
_JUSTIFICATION_REV = {v: k for k, v in _JUSTIFICATION_MAP.items()}

_GRAPHIC_TYPE_MAP: Dict[int, str] = {
    0: "Undefined",
    1: "Line",
    2: "Arc",
    3: "Rectangle",
    4: "Oval",
    5: "Orbital",
    6: "Bracket",
    7: "Symbol",
}
_GRAPHIC_TYPE_REV = {v: k for k, v in _GRAPHIC_TYPE_MAP.items()}

_LINE_TYPE_BITS: Tuple[Tuple[int, str], ...] = (
    (0x0002, "Dashed"),
    (0x0004, "Bold"),
    (0x0008, "Wavy"),
)

_RECT_TYPE_BITS: Tuple[Tuple[int, str], ...] = (
    (0x0001, "RoundEdge"),
    (0x0002, "Shadow"),
    (0x0004, "Shaded"),
    (0x0008, "Filled"),
    (0x0010, "Dashed"),
    (0x0020, "Bold"),
)

_OVAL_TYPE_BITS: Tuple[Tuple[int, str], ...] = (
    (0x0001, "Circle"),
    (0x0002, "Shaded"),
    (0x0004, "Filled"),
    (0x0008, "Dashed"),
    (0x0010, "Bold"),
    (0x0020, "Shadowed"),
)

_CURVE_TYPE_BITS: Tuple[Tuple[int, str], ...] = (
    (0x0001, "Closed"),
    (0x0002, "Dashed"),
    (0x0004, "Bold"),
    (0x0008, "ArrowAtEnd"),
    (0x0010, "ArrowAtStart"),
    (0x0020, "HalfArrowAtEnd"),
    (0x0040, "HalfArrowAtStart"),
    (0x0080, "Filled"),
    (0x0100, "Shaded"),
    (0x0200, "Doubled"),
)

_ORBITAL_TYPE_MAP: Dict[int, str] = {
    0: "s",
    1: "oval",
    2: "lobe",
    3: "p",
    4: "hybridPlus",
    5: "hybridMinus",
    6: "dz2Plus",
    7: "dz2Minus",
    8: "dxy",
    256: "sShaded",
    257: "ovalShaded",
    258: "lobeShaded",
    259: "pShaded",
    260: "hybridPlusShaded",
    261: "hybridMinusShaded",
    262: "dz2PlusShaded",
    263: "dz2MinusShaded",
    264: "dxyShaded",
    512: "sFilled",
    513: "ovalFilled",
    514: "lobeFilled",
    515: "pFilled",
    516: "hybridPlusFilled",
    517: "hybridMinusFilled",
    518: "dz2PlusFilled",
    519: "dz2MinusFilled",
    520: "dxyFilled",
}
_ORBITAL_TYPE_REV = {v: k for k, v in _ORBITAL_TYPE_MAP.items()}

_BRACKET_TYPE_MAP: Dict[int, str] = {
    0: "RoundPair",
    1: "SquarePair",
    2: "CurlyPair",
    3: "Square",
    4: "Curly",
    5: "Round",
}
_BRACKET_TYPE_REV = {v: k for k, v in _BRACKET_TYPE_MAP.items()}

_SYMBOL_TYPE_MAP: Dict[int, str] = {
    0: "LonePair",
    1: "Electron",
    2: "RadicalCation",
    3: "RadicalAnion",
    4: "CirclePlus",
    5: "CircleMinus",
    6: "Dagger",
    7: "DoubleDagger",
    8: "Plus",
    9: "Minus",
    10: "Racemic",
    11: "Absolute",
    12: "Relative",
}
_SYMBOL_TYPE_REV = {v: k for k, v in _SYMBOL_TYPE_MAP.items()}

_ARROWHEAD_TYPE_MAP: Dict[int, str] = {
    0: "Unspecified",
    1: "Solid",
    2: "Hollow",
    3: "Angle",
}
_ARROWHEAD_TYPE_REV = {v: k for k, v in _ARROWHEAD_TYPE_MAP.items()}

_ARROWHEAD_STYLE_MAP: Dict[int, str] = {
    0: "Unspecified",
    1: "None",
    2: "Full",
    3: "HalfLeft",
    4: "HalfRight",
}
_ARROWHEAD_STYLE_REV = {v: k for k, v in _ARROWHEAD_STYLE_MAP.items()}

_NOGO_MAP: Dict[int, str] = {
    0: "Unspecified",
    1: "None",
    2: "Cross",
    3: "Hash",
}
_NOGO_REV = {v: k for k, v in _NOGO_MAP.items()}

_BRACKET_USAGE_MAP: Dict[int, str] = {
    0: "Unspecified",
    1: "Anypolymer",
    2: "Component",
    3: "Copolymer",
    4: "CopolymerAlternating",
    5: "CopolymerBlock",
    6: "CopolymerRandom",
    7: "Crosslink",
    8: "Generic",
    9: "Graft",
    10: "Mer",
    11: "MixtureOrdered",
    12: "MixtureUnordered",
    13: "Monomer",
    14: "MultipleGroup",
    15: "SRU",
}
_BRACKET_USAGE_REV = {v: k for k, v in _BRACKET_USAGE_MAP.items()}

_POLYMER_REPEAT_MAP: Dict[int, str] = {
    0: "HeadToTail",
    1: "HeadToHead",
    2: "EitherUnknown",
}
_POLYMER_REPEAT_REV = {v: k for k, v in _POLYMER_REPEAT_MAP.items()}

_POLYMER_FLIP_MAP: Dict[int, str] = {
    0: "Unspecified",
    1: "NoFlip",
    2: "Flip",
}
_POLYMER_FLIP_REV = {v: k for k, v in _POLYMER_FLIP_MAP.items()}

_FILL_TYPE_MAP: Dict[int, str] = {
    0: "Unspecified",
    1: "None",
    2: "Solid",
    3: "Shaded",
    4: "Faded",
}
_FILL_TYPE_REV = {v: k for k, v in _FILL_TYPE_MAP.items()}

_CJK_RE = re.compile(r"[\u3000-\u303F\u3400-\u4DBF\u4E00-\u9FFF\uF900-\uFAFF\uFF00-\uFFEF]")
_SYMBOL_FONT_NAMES = frozenset({"symbol", "wingdings", "webdings", "mt extra", "zapf dingbats"})
_CJK_FONT_HINTS = (
    "simsun",
    "simhei",
    "microsoft yahei",
    "yahei",
    "msyh",
    "kaiti",
    "fangsong",
    "pingfang",
    "heiti",
    "songti",
    "noto sans cjk",
    "noto serif cjk",
    "source han",
    "dengxian",
    "mingliu",
    "pmingliu",
    "ms gothic",
    "ms mincho",
    "meiryo",
    "malgun",
)


def _fmt2(val: float) -> str:
    if abs(val) < 0.005:
        val = 0.0
    return f"{val:.2f}"


def _fmt1(val: float) -> str:
    if abs(val) < 0.05:
        val = 0.0
    return f"{val:.1f}"


def _uint_from_bytes(val: bytes) -> int:
    if not val:
        return 0
    return int.from_bytes(val, "little", signed=False)


def _sint_from_bytes(val: bytes) -> int:
    if not val:
        return 0
    return int.from_bytes(val, "little", signed=True)


def _coord_from_i32(raw: int) -> float:
    return raw / 65536.0


def _i32_from_coord(val: float) -> int:
    raw = int(round(val * 65536.0))
    if raw > 2147483000:
        return 2147483000
    if raw < -2147483000:
        return -2147483000
    return raw


def _decode_bitmask(val: int, bits: Tuple[Tuple[int, str], ...], zero_name: str = "") -> str:
    names = [name for mask, name in bits if val & mask]
    if not names:
        return zero_name
    return " ".join(names)


def _encode_bitmask(text: str, bits: Tuple[Tuple[int, str], ...]) -> int:
    low = str(text or "").strip().lower()
    if not low or low == "plain" or low == "solid":
        return 0
    if low.isdigit():
        return int(low) & 0xFFFF
    out = 0
    tokens = set(low.split())
    for mask, name in bits:
        if name.lower() in tokens or name.lower() in low:
            out |= mask
    return out


def _decode_plain_cdx_string(val: bytes) -> str:
    if len(val) < 2:
        return val.decode("latin-1", errors="replace")
    n_runs = struct.unpack_from("<H", val, 0)[0]
    offset = 2 + n_runs * 10
    if offset > len(val):
        raw = val
    else:
        raw = val[offset:]
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("cp1252", errors="replace")


def _decode_styled_cdx_runs(
    val: bytes,
    *,
    is_utf8: bool = False,
    default_font: int = 3,
    default_size: float = 14.0,
    default_color: int = 3,
) -> List[Tuple[int, int, float, int, str]]:
    """Decode a CDX styled string payload into ``(font_id, face, size_pt, color, text)`` runs."""
    if len(val) < 2:
        return []
    n_runs = struct.unpack_from("<H", val, 0)[0]
    hdr_end = 2 + n_runs * 10
    if hdr_end > len(val):
        txt = val.decode("utf-8" if is_utf8 else "cp1252", errors="replace").replace("\r\n", "\n").replace("\r", "\n")
        return [(default_font, 0, default_size, default_color, txt)] if txt else []
    runs_meta: List[Tuple[int, int, int, float, int]] = []
    pos = 2
    for _ in range(n_runs):
        cstart, fid, face, sz20, col = struct.unpack_from("<HHHHH", val, pos)
        pos += 10
        runs_meta.append((cstart, fid, face, sz20 / 20.0 if sz20 else default_size, col))
    raw_bytes = val[hdr_end:]
    if not raw_bytes:
        return []
    if not runs_meta:
        txt = raw_bytes.decode("utf-8" if is_utf8 else "cp1252", errors="replace").replace("\r\n", "\n").replace("\r", "\n")
        return [(default_font, 0, default_size, default_color, txt)]

    out: List[Tuple[int, int, float, int, str]] = []
    if is_utf8:
        # ChemDraw UTF8Text run offsets are UTF-8 byte offsets into raw_bytes
        for idx, (b_start, fid, face, sz, col) in enumerate(runs_meta):
            b_end = runs_meta[idx + 1][0] if idx + 1 < len(runs_meta) else len(raw_bytes)
            seg = raw_bytes[min(b_start, len(raw_bytes)) : min(b_end, len(raw_bytes))]
            txt = seg.decode("utf-8", errors="replace").replace("\r\n", "\n").replace("\r", "\n")
            if txt:
                out.append((fid, face, sz, col, txt))
    else:
        for idx, (b_start, fid, face, sz, col) in enumerate(runs_meta):
            b_end = runs_meta[idx + 1][0] if idx + 1 < len(runs_meta) else len(raw_bytes)
            seg = raw_bytes[min(b_start, len(raw_bytes)) : min(b_end, len(raw_bytes))]
            txt = seg.decode("cp1252", errors="replace").replace("\r\n", "\n").replace("\r", "\n")
            if txt:
                out.append((fid, face, sz, col, txt))
    return out


def _encode_styled_cdx_runs(
    runs: Sequence[Tuple[int, int, float, int, str]],
    *,
    as_utf8: bool = False,
) -> bytes:
    """Encode ``(font_id, face, size_pt, color, text)`` spans into a CDX styled string."""
    meta_parts: List[bytes] = []
    text_parts: List[bytes] = []
    offset = 0
    for fid, face, sz, col, txt in runs:
        norm_txt = txt.replace("\r\n", "\n").replace("\n", "\r")
        if as_utf8:
            enc = norm_txt.encode("utf-8")
        else:
            enc = norm_txt.encode("cp1252", errors="replace")
        meta_parts.append(
            struct.pack(
                "<HHHHH",
                min(offset, 0xFFFF),
                max(0, int(fid)) & 0xFFFF,
                max(0, int(face)) & 0xFFFF,
                max(1, int(round(float(sz) * 20.0))) & 0xFFFF,
                max(0, int(col)) & 0xFFFF,
            )
        )
        text_parts.append(enc)
        offset += len(enc)
    return struct.pack("<H", len(meta_parts)) + b"".join(meta_parts) + b"".join(text_parts)


def cdx_bytes_to_cdxml_text(data: bytes) -> str:
    """Decode binary ChemDraw ``.cdx`` bytes into strict UTF-8 CDXML text."""
    if len(data) < 22 or data[:8] != b"VjCD0100":
        raise ValueError("Invalid CDX binary header (expected 'VjCD0100').")

    pos = 22
    root_elem: Optional[ET.Element] = None
    stack: List[Tuple[int, ET.Element, Dict[str, Any]]] = []

    def _finalize_text(el: ET.Element, meta: Dict[str, Any]) -> None:
        raw_utf8: Optional[bytes] = meta.get("utf8_bytes")
        raw_ansi: Optional[bytes] = meta.get("text_bytes")
        runs: List[Tuple[int, int, float, int, str]] = []
        if raw_utf8 is not None:
            runs = _decode_styled_cdx_runs(raw_utf8, is_utf8=True)
        if not runs and raw_ansi is not None:
            runs = _decode_styled_cdx_runs(raw_ansi, is_utf8=False)
        for fid, face, sz, col, txt in runs:
            s_el = ET.SubElement(
                el,
                "s",
                {
                    "font": str(fid),
                    "size": _fmt1(sz),
                    "color": str(col),
                },
            )
            if face:
                s_el.attrib["face"] = str(face)
            s_el.text = txt

    while pos + 2 <= len(data):
        tag = struct.unpack_from("<H", data, pos)[0]
        pos += 2
        if tag == 0:
            if stack:
                obj_tag, el, meta = stack.pop()
                if obj_tag == 0x8006:
                    _finalize_text(el, meta)
                elif obj_tag == 0x8021:
                    if "ArrowheadHead" not in el.attrib and "ArrowheadTail" not in el.attrib:
                        el.attrib["ArrowheadHead"] = "None"
            continue

        if tag >= 0x8000:
            if pos + 4 > len(data):
                break
            oid = struct.unpack_from("<I", data, pos)[0]
            pos += 4
            xml_tag = _CDX_OBJ_TO_TAG.get(tag)
            if xml_tag is None:
                # Track unknown container objects cleanly on stack without emitting invalid DTD tags
                dummy = ET.Element(f"_cdx_{tag:04x}")
                stack.append((tag, dummy, {"skip": True}))
                continue

            if tag == 0x8000:
                el = ET.Element("CDXML")
                root_elem = el
                stack.append((tag, el, {}))
            else:
                if root_elem is None and not stack:
                    root_elem = ET.Element("CDXML")
                    stack.append((0x8000, root_elem, {}))
                parent_skip = bool(stack and stack[-1][2].get("skip"))
                if parent_skip or not stack:
                    dummy = ET.Element(xml_tag)
                    stack.append((tag, dummy, {"skip": True}))
                else:
                    el = ET.SubElement(stack[-1][1], xml_tag)
                    if oid:
                        el.attrib["id"] = str(oid)
                    stack.append((tag, el, {}))
            continue

        # Property TLV
        if pos + 2 > len(data):
            break
        length = struct.unpack_from("<H", data, pos)[0]
        pos += 2
        if length == 0xFFFF:
            if pos + 4 > len(data):
                break
            length = struct.unpack_from("<I", data, pos)[0]
            pos += 4
        if pos + length > len(data):
            break
        val = data[pos : pos + length]
        pos += length

        if root_elem is None and not stack:
            # Style sheets (.cds) and legacy CDX files omit the explicit 0x8000 Document marker
            root_elem = ET.Element("CDXML")
            stack.append((0x8000, root_elem, {}))

        if not stack or stack[-1][2].get("skip"):
            continue
        obj_tag, el, meta = stack[-1]

        # Common metadata / geometry properties
        if tag == 0x0003 and obj_tag == 0x8000:
            el.attrib["CreationProgram"] = _decode_plain_cdx_string(val)
        elif tag == 0x0008 and obj_tag == 0x8000:
            el.attrib["Name"] = _decode_plain_cdx_string(val)
        elif tag == 0x000A:
            z_val = _uint_from_bytes(val)
            if z_val > 0:
                el.attrib["Z"] = str(z_val)
        elif tag == 0x0100 and obj_tag == 0x8000:
            # Font table
            if len(val) >= 4:
                _plat, fcount = struct.unpack_from("<HH", val, 0)
                fpos = 4
                ft_el = ET.SubElement(el, "fonttable")
                for _ in range(fcount):
                    if fpos + 6 > len(val):
                        break
                    fid, charset_id, name_len = struct.unpack_from("<HHH", val, fpos)
                    fpos += 6
                    fname = val[fpos : fpos + name_len].decode("utf-8", errors="replace")
                    fpos += name_len
                    ET.SubElement(
                        ft_el,
                        "font",
                        {
                            "id": str(fid),
                            "charset": _CHARSET_ID_TO_NAME.get(charset_id, "iso-8859-1"),
                            "name": fname,
                        },
                    )
        elif tag == 0x0300 and obj_tag == 0x8000:
            # Color table
            if len(val) >= 2:
                ccount = struct.unpack_from("<H", val, 0)[0]
                cpos = 2
                ct_el = ET.SubElement(el, "colortable")
                for _ in range(ccount):
                    if cpos + 6 > len(val):
                        break
                    r16, g16, b16 = struct.unpack_from("<HHH", val, cpos)
                    cpos += 6
                    ET.SubElement(
                        ct_el,
                        "color",
                        {
                            "r": f"{r16 / 65535.0:.4f}",
                            "g": f"{g16 / 65535.0:.4f}",
                            "b": f"{b16 / 65535.0:.4f}",
                        },
                    )
        elif tag == 0x0301:
            el.attrib["color"] = str(_uint_from_bytes(val))
        elif tag == 0x0302:
            el.attrib["bgcolor"] = str(_uint_from_bytes(val))
        elif tag == 0x0303:
            el.attrib["FadePercent"] = str(_uint_from_bytes(val))
        elif tag == 0x0200 and len(val) >= 8:
            y_raw, x_raw = struct.unpack_from("<ii", val, 0)
            el.attrib["p"] = f"{_fmt2(_coord_from_i32(x_raw))} {_fmt2(_coord_from_i32(y_raw))}"
        elif tag == 0x0204 and len(val) >= 16:
            top, left, bottom, right = struct.unpack_from("<iiii", val, 0)
            el.attrib["BoundingBox"] = (
                f"{_fmt2(_coord_from_i32(left))} {_fmt2(_coord_from_i32(top))} "
                f"{_fmt2(_coord_from_i32(right))} {_fmt2(_coord_from_i32(bottom))}"
            )
        elif tag == 0x0205 and len(val) >= 4:
            rot_deg = _sint_from_bytes(val) / 65536.0
            el.attrib["RotationAngle"] = f"{rot_deg:g}"
        elif tag in (0x0A23, 0x0206) and len(val) >= 2:
            n_pts = struct.unpack_from("<H", val, 0)[0]
            cpos = 2
            coords: List[str] = []
            for _ in range(n_pts):
                if cpos + 8 > len(val):
                    break
                yr, xr = struct.unpack_from("<ii", val, cpos)
                cpos += 8
                coords.extend([_fmt2(_coord_from_i32(xr)), _fmt2(_coord_from_i32(yr))])
            if coords:
                el.attrib["CurvePoints"] = " ".join(coords)
        elif tag in (0x0207, 0x0208, 0x020D, 0x020E, 0x020F) and len(val) >= 12:
            xr, yr, zr = struct.unpack_from("<iii", val, 0)
            attr_name = {
                0x0207: "Head3D",
                0x0208: "Tail3D",
                0x020D: "Center3D",
                0x020E: "MajorAxisEnd3D",
                0x020F: "MinorAxisEnd3D",
            }[tag]
            el.attrib[attr_name] = (
                f"{_fmt2(_coord_from_i32(xr))} {_fmt2(_coord_from_i32(yr))} {_fmt2(_coord_from_i32(zr))}"
            )
        # Document / style metrics
        elif tag == 0x0803 and len(val) >= 4:
            ang = _sint_from_bytes(val) / 65536.0
            el.attrib["ChainAngle"] = f"{ang:g}"
        elif tag == 0x0804 and len(val) >= 2:
            el.attrib["BondSpacing"] = f"{_sint_from_bytes(val) / 10.0:g}"
        elif tag == 0x0805 and len(val) >= 4:
            el.attrib["BondLength"] = _fmt2(_coord_from_i32(_sint_from_bytes(val)))
        elif tag == 0x0806 and len(val) >= 4:
            el.attrib["BoldWidth"] = _fmt2(_coord_from_i32(_sint_from_bytes(val)))
        elif tag == 0x0807 and len(val) >= 4:
            el.attrib["LineWidth"] = _fmt2(_coord_from_i32(_sint_from_bytes(val)))
        elif tag == 0x0808 and len(val) >= 4:
            el.attrib["MarginWidth"] = _fmt2(_coord_from_i32(_sint_from_bytes(val)))
        elif tag == 0x0809 and len(val) >= 4:
            el.attrib["HashSpacing"] = _fmt2(_coord_from_i32(_sint_from_bytes(val)))
        elif tag == 0x080A and len(val) >= 8:
            fid, face, sz20, _col = struct.unpack_from("<HHHH", val, 0)
            el.attrib["LabelFont"] = str(fid)
            el.attrib["LabelFace"] = str(face)
            el.attrib["LabelSize"] = _fmt1(sz20 / 20.0)
        elif tag == 0x080B and len(val) >= 8:
            fid, face, sz20, _col = struct.unpack_from("<HHHH", val, 0)
            el.attrib["CaptionFont"] = str(fid)
            el.attrib["CaptionFace"] = str(face)
            el.attrib["CaptionSize"] = _fmt1(sz20 / 20.0)
        elif tag == 0x080C:
            el.attrib["CaptionJustification"] = _JUSTIFICATION_MAP.get(_sint_from_bytes(val), "Left")
        elif tag == 0x080D:
            el.attrib["LabelJustification"] = _JUSTIFICATION_MAP.get(_sint_from_bytes(val), "Auto")
        elif tag == 0x080F and obj_tag == 0x8001:
            el.attrib["WidthPages"] = str(_uint_from_bytes(val))
        elif tag == 0x0810 and obj_tag == 0x8001:
            el.attrib["HeightPages"] = str(_uint_from_bytes(val))
        elif tag == 0x0816 and obj_tag == 0x8001 and len(val) >= 4:
            el.attrib["HeaderPosition"] = _fmt2(_coord_from_i32(_sint_from_bytes(val)))
        elif tag == 0x0818 and obj_tag == 0x8001 and len(val) >= 4:
            el.attrib["FooterPosition"] = _fmt2(_coord_from_i32(_sint_from_bytes(val)))
        elif tag == 0x0823:
            el.attrib["LabelJustification"] = _JUSTIFICATION_MAP.get(_sint_from_bytes(val), "Auto")
        # Node properties
        elif obj_tag == 0x8004:
            if tag == 0x0400:
                nt = _NODE_TYPE_MAP.get(_uint_from_bytes(val))
                if nt and nt not in ("Unspecified", "Element"):
                    el.attrib["NodeType"] = nt
            elif tag == 0x0401:
                ld = _LABEL_DISPLAY_MAP.get(_uint_from_bytes(val))
                if ld and ld != "Auto":
                    el.attrib["LabelDisplay"] = ld
            elif tag == 0x0402:
                el.attrib["Element"] = str(_uint_from_bytes(val))
            elif tag == 0x0420:
                el.attrib["Isotope"] = str(_uint_from_bytes(val))
            elif tag == 0x0421:
                chg = _sint_from_bytes(val)
                if chg:
                    el.attrib["Charge"] = str(chg)
            elif tag == 0x0422:
                rad = _RADICAL_MAP.get(_uint_from_bytes(val))
                if rad and rad != "None":
                    el.attrib["Radical"] = rad
            elif tag == 0x042B:
                el.attrib["NumHydrogens"] = str(_uint_from_bytes(val))
            elif tag == 0x0430:
                gm = _GEOMETRY_MAP.get(_uint_from_bytes(val))
                if gm:
                    el.attrib["Geometry"] = gm
            elif tag == 0x0431 and len(val) >= 4:
                ids = [str(struct.unpack_from("<I", val, i)[0]) for i in range(0, len(val) - 3, 4)]
                el.attrib["BondOrdering"] = " ".join(ids)
            elif tag == 0x0437:
                as_v = _AS_MAP.get(_uint_from_bytes(val))
                if as_v:
                    el.attrib["AS"] = as_v
            elif tag == 0x0448:
                el.attrib["NeedsClean"] = "yes"
            elif tag == 0x044B:
                el.attrib["ExternalConnectionNum"] = str(_uint_from_bytes(val))
        # Bond properties
        elif obj_tag == 0x8005:
            if tag == 0x0600:
                ov = _BOND_ORDER_MAP.get(_uint_from_bytes(val))
                if ov and ov != "1":
                    el.attrib["Order"] = ov
            elif tag == 0x0601:
                dv = _BOND_DISPLAY_MAP.get(_uint_from_bytes(val))
                if dv and dv != "Solid":
                    el.attrib["Display"] = dv
            elif tag == 0x0603:
                dp = _DOUBLE_POS_MAP.get(_uint_from_bytes(val))
                if dp:
                    el.attrib["DoublePosition"] = dp
            elif tag == 0x0604:
                el.attrib["B"] = str(_uint_from_bytes(val))
            elif tag == 0x0605:
                el.attrib["E"] = str(_uint_from_bytes(val))
            elif tag == 0x060B and len(val) >= 4:
                ids = [str(struct.unpack_from("<I", val, i)[0]) for i in range(0, len(val) - 3, 4)]
                el.attrib["BondCircularOrdering"] = " ".join(ids)
            elif tag == 0x060E and len(val) >= 4:
                ids = [str(struct.unpack_from("<I", val, i)[0]) for i in range(0, len(val) - 3, 4)]
                el.attrib["CrossingBonds"] = " ".join(ids)
        # Text properties
        elif obj_tag == 0x8006:
            if tag == 0x0700:
                meta["text_bytes"] = val
            elif tag == 0x0709:
                meta["utf8_bytes"] = val
            elif tag == 0x0701:
                el.attrib["Justification"] = _JUSTIFICATION_MAP.get(_sint_from_bytes(val), "Left")
            elif tag == 0x0702:
                lh = _uint_from_bytes(val)
                el.attrib["LineHeight"] = "variable" if lh == 0 else ("auto" if lh == 1 else _fmt1(lh / 20.0))
            elif tag == 0x0703:
                el.attrib["WordWrapWidth"] = _fmt1(_uint_from_bytes(val) / 20.0)
            elif tag == 0x0705:
                el.attrib["LabelAlignment"] = _LABEL_DISPLAY_MAP.get(_uint_from_bytes(val), "Auto")
            elif tag == 0x0707:
                lh = _uint_from_bytes(val)
                el.attrib["CaptionLineHeight"] = "variable" if lh == 0 else ("auto" if lh == 1 else _fmt1(lh / 20.0))
        # Graphic / Arrow / Orbital / Curve properties
        elif obj_tag in (0x8007, 0x8008, 0x8021, 0x8024):
            if tag == 0x0A00:
                gt = _GRAPHIC_TYPE_MAP.get(_uint_from_bytes(val))
                if gt:
                    el.attrib["GraphicType"] = gt
            elif tag == 0x0A01:
                lt = _decode_bitmask(_uint_from_bytes(val), _LINE_TYPE_BITS)
                if lt:
                    el.attrib["LineType"] = lt
            elif tag == 0x0A03:
                rt = _decode_bitmask(_uint_from_bytes(val), _RECT_TYPE_BITS, zero_name="Plain")
                el.attrib["RectangleType"] = rt
            elif tag == 0x0A04:
                ot = _decode_bitmask(_uint_from_bytes(val), _OVAL_TYPE_BITS)
                if ot:
                    el.attrib["OvalType"] = ot
            elif tag == 0x0A05:
                orb = _ORBITAL_TYPE_MAP.get(_uint_from_bytes(val))
                if orb:
                    el.attrib["OrbitalType"] = orb
            elif tag == 0x0A06:
                bt = _BRACKET_TYPE_MAP.get(_uint_from_bytes(val))
                if bt:
                    el.attrib["BracketType"] = bt
            elif tag == 0x0A07:
                st = _SYMBOL_TYPE_MAP.get(_uint_from_bytes(val))
                if st:
                    el.attrib["SymbolType"] = st
            elif tag == 0x0A08:
                ct_raw = _uint_from_bytes(val)
                if ct_raw:
                    el.attrib["CurveType"] = str(ct_raw)
            elif tag == 0x0A09:
                el.attrib["ShadowSize"] = str(_uint_from_bytes(val))
            elif tag in (0x0A37, 0x0A0D):
                ft = _FILL_TYPE_MAP.get(_uint_from_bytes(val))
                if ft and ft not in ("Unspecified", "None"):
                    el.attrib["FillType"] = ft
            elif tag == 0x0A20:
                el.attrib["HeadSize"] = str(_uint_from_bytes(val))
            elif tag == 0x0A21:
                el.attrib["AngularSize"] = f"{_sint_from_bytes(val) / 10.0:g}"
            elif tag == 0x0A22:
                el.attrib["LipSize"] = str(_uint_from_bytes(val))
            elif tag == 0x0A2F:
                at = _ARROWHEAD_TYPE_MAP.get(_uint_from_bytes(val))
                if at and at != "Unspecified":
                    el.attrib["ArrowheadType"] = at
            elif tag == 0x0A30:
                el.attrib["HeadCenterSize"] = str(_uint_from_bytes(val))
            elif tag == 0x0A31:
                el.attrib["HeadWidth"] = str(_uint_from_bytes(val))
            elif tag == 0x0A35:
                ah = _ARROWHEAD_STYLE_MAP.get(_uint_from_bytes(val))
                if ah and ah not in ("Unspecified", "None"):
                    el.attrib["ArrowheadHead"] = ah
            elif tag == 0x0A36:
                at_tail = _ARROWHEAD_STYLE_MAP.get(_uint_from_bytes(val))
                if at_tail and at_tail not in ("Unspecified", "None"):
                    el.attrib["ArrowheadTail"] = at_tail
            elif tag == 0x0A38:
                ng = _NOGO_MAP.get(_uint_from_bytes(val))
                if ng and ng not in ("Unspecified", "None"):
                    el.attrib["NoGo"] = ng
            elif tag == 0x0A39:
                el.attrib["Closed"] = "yes"
            elif tag == 0x0A33:
                el.attrib["ArrowEquilibriumRatio"] = str(_uint_from_bytes(val))
            elif tag == 0x0A3A:
                el.attrib["ArrowShaftSpacing"] = str(_uint_from_bytes(val))
            elif tag == 0x0A3C:
                el.attrib["CornerRadius"] = str(_uint_from_bytes(val))
        # Bracketed group / attachment / crossing bond (0x8017, 0x8018, 0x8019)
        elif obj_tag == 0x8017:
            if tag == 0x0A24:
                bu = _BRACKET_USAGE_MAP.get(_uint_from_bytes(val))
                if bu:
                    el.attrib["BracketUsage"] = bu
            elif tag == 0x0A25:
                pr = _POLYMER_REPEAT_MAP.get(_uint_from_bytes(val))
                if pr:
                    el.attrib["PolymerRepeatPattern"] = pr
            elif tag == 0x0A26:
                pf = _POLYMER_FLIP_MAP.get(_uint_from_bytes(val))
                if pf:
                    el.attrib["PolymerFlipType"] = pf
            elif tag == 0x0A27 and len(val) == 8:
                rc = struct.unpack("<d", val)[0]
                el.attrib["RepeatCount"] = f"{rc:g}"
            elif tag == 0x0A28:
                el.attrib["ComponentOrder"] = str(_sint_from_bytes(val))
            elif tag == 0x0A29:
                el.attrib["SRULabel"] = _decode_plain_cdx_string(val)
            elif tag == 0x0A2D and len(val) >= 4:
                ids = [str(struct.unpack_from("<I", val, i)[0]) for i in range(0, len(val) - 3, 4)]
                el.attrib["BracketedObjectIDs"] = " ".join(ids)
        elif obj_tag == 0x8018:
            if tag == 0x0A2A and len(val) >= 4:
                el.attrib["GraphicID"] = str(struct.unpack_from("<I", val, 0)[0])
        elif obj_tag == 0x8019:
            if tag == 0x0A2B and len(val) >= 4:
                el.attrib["BondID"] = str(struct.unpack_from("<I", val, 0)[0])
            elif tag == 0x0A2C and len(val) >= 4:
                el.attrib["InnerAtomID"] = str(struct.unpack_from("<I", val, 0)[0])
        # Reaction step
        elif obj_tag == 0x800E:
            if tag in (0x0C01, 0x0C02, 0x0C03, 0x0C04, 0x0C05) and len(val) >= 4:
                attr_r = {
                    0x0C01: "ReactionStepReactants",
                    0x0C02: "ReactionStepProducts",
                    0x0C03: "ReactionStepPlusses",
                    0x0C04: "ReactionStepArrows",
                    0x0C05: "ReactionStepObjectsAboveArrow",
                }[tag]
                ids = [str(struct.unpack_from("<I", val, i)[0]) for i in range(0, len(val) - 3, 4)]
                el.attrib[attr_r] = " ".join(ids)

    while stack:
        obj_tag, el, meta = stack.pop()
        if obj_tag == 0x8006:
            _finalize_text(el, meta)
        elif obj_tag == 0x8021:
            if "ArrowheadHead" not in el.attrib and "ArrowheadTail" not in el.attrib:
                el.attrib["ArrowheadHead"] = "None"

    if root_elem is None:
        raise ValueError("CDX stream contained no Document (0x8000) object.")

    # Ensure page Width/Height attributes are populated from BoundingBox when absent
    for pg in root_elem.findall("page"):
        if "BoundingBox" in pg.attrib and ("Width" not in pg.attrib or "Height" not in pg.attrib):
            bx0, by0, bx1, by1 = _parse_bbox(pg.attrib["BoundingBox"])
            pg.attrib.setdefault("Width", _fmt2(abs(bx1 - bx0)))
            pg.attrib.setdefault("Height", _fmt2(abs(by1 - by0)))

    return _serialize_cdxml(root_elem)


def cdx_to_cdxml(cdx_path: Union[str, Path], out_cdxml: Optional[Union[str, Path]] = None) -> str:
    """Convert a binary ``.cdx`` file to CDXML text (and optionally write to ``out_cdxml``)."""
    src = Path(cdx_path)
    xml_text = cdx_bytes_to_cdxml_text(src.read_bytes())
    if out_cdxml is not None:
        dst = Path(out_cdxml)
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(xml_text, encoding="utf-8")
    return xml_text


def _pack_prop(tag: int, payload: bytes) -> bytes:
    ln = len(payload)
    if ln < 0xFFFF:
        return struct.pack("<HH", tag, ln) + payload
    return struct.pack("<HHI", tag, 0xFFFF, ln) + payload


def _pack_plain_str(text: str) -> bytes:
    return struct.pack("<H", 0) + text.encode("utf-8")


def _pack_u32_list(attr_val: str) -> bytes:
    vals = [int(tok) for tok in attr_val.strip().split() if tok.lstrip("-").isdigit()]
    return b"".join(struct.pack("<I", max(0, v) & 0xFFFFFFFF) for v in vals)


def cdxml_text_to_cdx_bytes(cdxml_text: str) -> bytes:
    """Encode a CDXML XML string into binary ChemDraw ``.cdx`` (``VjCD0100``) bytes."""
    root = ET.fromstring(cdxml_text)
    if root.tag != "CDXML":
        raise ValueError(f"Expected <CDXML> root element, got <{root.tag}>.")

    out: List[bytes] = [_CDX_HEADER]
    next_auto_id = 100000

    def _alloc_id(el: ET.Element) -> int:
        nonlocal next_auto_id
        raw = el.attrib.get("id")
        if raw and raw.isdigit():
            return int(raw) & 0xFFFFFFFF
        val = next_auto_id
        next_auto_id += 1
        return val

    def _emit_elem(el: ET.Element) -> None:
        obj_tag = _TAG_TO_CDX_OBJ.get(el.tag)
        if obj_tag is None:
            return
        oid = 0 if obj_tag == 0x8000 else _alloc_id(el)
        out.append(struct.pack("<HI", obj_tag, oid))

        a = el.attrib
        # Special child tables on Document
        if obj_tag == 0x8000:
            if a.get("CreationProgram"):
                out.append(_pack_prop(0x0003, _pack_plain_str(a["CreationProgram"])))
            if a.get("Name"):
                out.append(_pack_prop(0x0008, _pack_plain_str(a["Name"])))
            ft = el.find("fonttable")
            if ft is not None:
                fonts = ft.findall("font")
                fparts = [struct.pack("<HH", 0, len(fonts))]
                for f_el in fonts:
                    fid = int(f_el.attrib.get("id", "3")) & 0xFFFF
                    cs_name = f_el.attrib.get("charset", "iso-8859-1").strip().lower()
                    cs_id = _CHARSET_NAME_TO_ID.get(cs_name, 1252)
                    nb = f_el.attrib.get("name", "Arial").encode("utf-8")
                    fparts.append(struct.pack("<HHH", fid, cs_id, len(nb)) + nb)
                out.append(_pack_prop(0x0100, b"".join(fparts)))
            ct = el.find("colortable")
            if ct is not None:
                cols = ct.findall("color")
                cparts = [struct.pack("<H", len(cols))]
                for c_el in cols:
                    r16 = max(0, min(65535, int(round(float(c_el.attrib.get("r", "0")) * 65535.0))))
                    g16 = max(0, min(65535, int(round(float(c_el.attrib.get("g", "0")) * 65535.0))))
                    b16 = max(0, min(65535, int(round(float(c_el.attrib.get("b", "0")) * 65535.0))))
                    cparts.append(struct.pack("<HHH", r16, g16, b16))
                out.append(_pack_prop(0x0300, b"".join(cparts)))
            # Style metrics
            if "ChainAngle" in a:
                ca = float(a["ChainAngle"])
                raw_ca = int(round(ca)) if abs(ca) > 360.0 else _i32_from_coord(ca)
                out.append(_pack_prop(0x0803, struct.pack("<i", raw_ca)))
            if "BondSpacing" in a:
                out.append(_pack_prop(0x0804, struct.pack("<h", int(round(float(a["BondSpacing"]) * 10.0)))))
            for attr_k, ptag in (
                ("BondLength", 0x0805),
                ("BoldWidth", 0x0806),
                ("LineWidth", 0x0807),
                ("MarginWidth", 0x0808),
                ("HashSpacing", 0x0809),
            ):
                if attr_k in a:
                    out.append(_pack_prop(ptag, struct.pack("<i", _i32_from_coord(float(a[attr_k])))))
            if any(k in a for k in ("LabelFont", "LabelFace", "LabelSize")):
                out.append(
                    _pack_prop(
                        0x080A,
                        struct.pack(
                            "<HHHH",
                            int(a.get("LabelFont", "3")) & 0xFFFF,
                            int(a.get("LabelFace", "96")) & 0xFFFF,
                            max(1, int(round(float(a.get("LabelSize", "14.0")) * 20.0))) & 0xFFFF,
                            int(a.get("color", "3")) & 0xFFFF,
                        ),
                    )
                )
            if any(k in a for k in ("CaptionFont", "CaptionFace", "CaptionSize")):
                out.append(
                    _pack_prop(
                        0x080B,
                        struct.pack(
                            "<HHHH",
                            int(a.get("CaptionFont", a.get("LabelFont", "3"))) & 0xFFFF,
                            int(a.get("CaptionFace", "0")) & 0xFFFF,
                            max(1, int(round(float(a.get("CaptionSize", a.get("LabelSize", "14.0"))) * 20.0))) & 0xFFFF,
                            int(a.get("color", "3")) & 0xFFFF,
                        ),
                    )
                )

        # Common attributes
        if "Z" in a and a["Z"].lstrip("-").isdigit():
            out.append(_pack_prop(0x000A, struct.pack("<H", max(1, int(a["Z"])) & 0xFFFF)))
        if "color" in a and a["color"].lstrip("-").isdigit():
            col_v = int(a["color"])
            out.append(_pack_prop(0x0301, struct.pack("<H" if obj_tag == 0x8000 else "<I", max(0, col_v))))
        if "bgcolor" in a and a["bgcolor"].lstrip("-").isdigit():
            out.append(_pack_prop(0x0302, struct.pack("<H", max(0, int(a["bgcolor"])) & 0xFFFF)))
        if "FadePercent" in a and a["FadePercent"].isdigit():
            out.append(_pack_prop(0x0303, struct.pack("<H", int(a["FadePercent"]) & 0xFFFF)))
        if "p" in a:
            px, py = _parse_xy(a["p"])
            out.append(_pack_prop(0x0200, struct.pack("<ii", _i32_from_coord(py), _i32_from_coord(px))))
        if "BoundingBox" in a:
            x0, y0, x1, y1 = _parse_bbox(a["BoundingBox"])
            out.append(
                _pack_prop(
                    0x0204,
                    struct.pack(
                        "<iiii",
                        _i32_from_coord(y0),
                        _i32_from_coord(x0),
                        _i32_from_coord(y1),
                        _i32_from_coord(x1),
                    ),
                )
            )
        if "RotationAngle" in a:
            try:
                ra = float(a["RotationAngle"])
                raw_ra = int(round(ra)) if abs(ra) > 360.0 else _i32_from_coord(ra)
                out.append(_pack_prop(0x0205, struct.pack("<i", raw_ra)))
            except ValueError:
                pass
        for attr_3d, ptag_3d in (
            ("Head3D", 0x0207),
            ("Tail3D", 0x0208),
            ("Center3D", 0x020D),
            ("MajorAxisEnd3D", 0x020E),
            ("MinorAxisEnd3D", 0x020F),
        ):
            if attr_3d in a:
                vx, vy, vz = _parse_xyz(a[attr_3d])
                out.append(
                    _pack_prop(
                        ptag_3d,
                        struct.pack("<iii", _i32_from_coord(vx), _i32_from_coord(vy), _i32_from_coord(vz)),
                    )
                )
        if "CurvePoints" in a:
            nums = [float(t) for t in a["CurvePoints"].strip().split()]
            n_pairs = len(nums) // 2
            cparts = [struct.pack("<H", n_pairs)]
            for idx_p in range(n_pairs):
                cparts.append(struct.pack("<ii", _i32_from_coord(nums[2 * idx_p + 1]), _i32_from_coord(nums[2 * idx_p])))
            out.append(_pack_prop(0x0A23, b"".join(cparts)))

        # Page attributes
        if obj_tag == 0x8001:
            if "WidthPages" in a and a["WidthPages"].isdigit():
                out.append(_pack_prop(0x080F, struct.pack("<H", int(a["WidthPages"]) & 0xFFFF)))
            if "HeightPages" in a and a["HeightPages"].isdigit():
                out.append(_pack_prop(0x0810, struct.pack("<H", int(a["HeightPages"]) & 0xFFFF)))
            if "HeaderPosition" in a:
                out.append(_pack_prop(0x0816, struct.pack("<i", _i32_from_coord(float(a["HeaderPosition"])))))
            if "FooterPosition" in a:
                out.append(_pack_prop(0x0818, struct.pack("<i", _i32_from_coord(float(a["FooterPosition"])))))

        # Node attributes
        if obj_tag == 0x8004:
            if "NodeType" in a and a["NodeType"] in _NODE_TYPE_REV:
                out.append(_pack_prop(0x0400, struct.pack("<H", _NODE_TYPE_REV[a["NodeType"]])))
            if "LabelDisplay" in a and a["LabelDisplay"] in _LABEL_DISPLAY_REV:
                out.append(_pack_prop(0x0401, struct.pack("<B", _LABEL_DISPLAY_REV[a["LabelDisplay"]])))
            if "Element" in a and a["Element"].isdigit():
                out.append(_pack_prop(0x0402, struct.pack("<H", int(a["Element"]) & 0xFFFF)))
            if "Isotope" in a and a["Isotope"].isdigit():
                out.append(_pack_prop(0x0420, struct.pack("<H", int(a["Isotope"]) & 0xFFFF)))
            if "Charge" in a and a["Charge"].lstrip("-").isdigit():
                out.append(_pack_prop(0x0421, struct.pack("<b", max(-128, min(127, int(a["Charge"]))))))
            if "Radical" in a and a["Radical"] in _RADICAL_REV:
                out.append(_pack_prop(0x0422, struct.pack("<B", _RADICAL_REV[a["Radical"]])))
            if "NumHydrogens" in a and a["NumHydrogens"].isdigit():
                out.append(_pack_prop(0x042B, struct.pack("<H", int(a["NumHydrogens"]) & 0xFFFF)))
            if "Geometry" in a and a["Geometry"] in _GEOMETRY_REV:
                out.append(_pack_prop(0x0430, struct.pack("<B", _GEOMETRY_REV[a["Geometry"]])))
            if "BondOrdering" in a:
                out.append(_pack_prop(0x0431, _pack_u32_list(a["BondOrdering"])))
            if "AS" in a and a["AS"] in _AS_REV:
                out.append(_pack_prop(0x0437, struct.pack("<B", _AS_REV[a["AS"]])))
            if a.get("NeedsClean", "").lower() == "yes":
                out.append(_pack_prop(0x0448, b""))
            if "ExternalConnectionNum" in a and a["ExternalConnectionNum"].isdigit():
                out.append(_pack_prop(0x044B, struct.pack("<B", int(a["ExternalConnectionNum"]) & 0xFF)))
            if "LabelJustification" in a and a["LabelJustification"] in _JUSTIFICATION_REV:
                out.append(_pack_prop(0x0823, struct.pack("<b", _JUSTIFICATION_REV[a["LabelJustification"]])))

        # Bond attributes
        if obj_tag == 0x8005:
            if "Order" in a and a["Order"] in _BOND_ORDER_REV:
                out.append(_pack_prop(0x0600, struct.pack("<H", _BOND_ORDER_REV[a["Order"]])))
            if "Display" in a and a["Display"] in _BOND_DISPLAY_REV:
                out.append(_pack_prop(0x0601, struct.pack("<H", _BOND_DISPLAY_REV[a["Display"]])))
            if "DoublePosition" in a and a["DoublePosition"] in _DOUBLE_POS_REV:
                out.append(_pack_prop(0x0603, struct.pack("<H", _DOUBLE_POS_REV[a["DoublePosition"]])))
            if "B" in a and a["B"].isdigit():
                out.append(_pack_prop(0x0604, struct.pack("<I", int(a["B"]) & 0xFFFFFFFF)))
            if "E" in a and a["E"].isdigit():
                out.append(_pack_prop(0x0605, struct.pack("<I", int(a["E"]) & 0xFFFFFFFF)))
            if "BondCircularOrdering" in a:
                out.append(_pack_prop(0x060B, _pack_u32_list(a["BondCircularOrdering"])))
            if "CrossingBonds" in a:
                out.append(_pack_prop(0x060E, _pack_u32_list(a["CrossingBonds"])))

        # Text attributes & styled runs
        if obj_tag == 0x8006:
            if "Justification" in a and a["Justification"] in _JUSTIFICATION_REV:
                out.append(_pack_prop(0x0701, struct.pack("<b", _JUSTIFICATION_REV[a["Justification"]])))
            if "CaptionJustification" in a and a["CaptionJustification"] in _JUSTIFICATION_REV:
                out.append(_pack_prop(0x080C, struct.pack("<b", _JUSTIFICATION_REV[a["CaptionJustification"]])))
            if "LabelJustification" in a and a["LabelJustification"] in _JUSTIFICATION_REV:
                out.append(_pack_prop(0x0823, struct.pack("<b", _JUSTIFICATION_REV[a["LabelJustification"]])))
            if "LabelAlignment" in a and a["LabelAlignment"] in _LABEL_DISPLAY_REV:
                out.append(_pack_prop(0x0705, struct.pack("<B", _LABEL_DISPLAY_REV[a["LabelAlignment"]])))
            runs: List[Tuple[int, int, float, int, str]] = []
            for s_el in el.findall("s"):
                txt = s_el.text or ""
                if not txt:
                    continue
                runs.append(
                    (
                        int(s_el.attrib.get("font", "3")),
                        int(s_el.attrib.get("face", "0")),
                        float(s_el.attrib.get("size", "14.0")),
                        int(s_el.attrib.get("color", a.get("color", "3"))),
                        txt,
                    )
                )
            if runs:
                out.append(_pack_prop(0x0700, _encode_styled_cdx_runs(runs, as_utf8=False)))
                if any(ord(ch) > 127 for _, _, _, _, t in runs for ch in t):
                    out.append(_pack_prop(0x0709, _encode_styled_cdx_runs(runs, as_utf8=True)))

        # Graphic / Arrow / Orbital / Curve attributes
        if obj_tag in (0x8007, 0x8008, 0x8021, 0x8024):
            if "LineWidth" in a:
                out.append(_pack_prop(0x0807, struct.pack("<i", _i32_from_coord(float(a["LineWidth"])))))
            if "GraphicType" in a and a["GraphicType"] in _GRAPHIC_TYPE_REV:
                out.append(_pack_prop(0x0A00, struct.pack("<H", _GRAPHIC_TYPE_REV[a["GraphicType"]])))
            if "LineType" in a:
                lt_mask = _encode_bitmask(a["LineType"], _LINE_TYPE_BITS)
                if lt_mask:
                    out.append(_pack_prop(0x0A01, struct.pack("<H", lt_mask)))
            if "RectangleType" in a:
                out.append(_pack_prop(0x0A03, struct.pack("<H", _encode_bitmask(a["RectangleType"], _RECT_TYPE_BITS))))
            if "OvalType" in a:
                out.append(_pack_prop(0x0A04, struct.pack("<H", _encode_bitmask(a["OvalType"], _OVAL_TYPE_BITS))))
            if "OrbitalType" in a and a["OrbitalType"] in _ORBITAL_TYPE_REV:
                out.append(_pack_prop(0x0A05, struct.pack("<H", _ORBITAL_TYPE_REV[a["OrbitalType"]])))
            if "BracketType" in a and a["BracketType"] in _BRACKET_TYPE_REV:
                out.append(_pack_prop(0x0A06, struct.pack("<H", _BRACKET_TYPE_REV[a["BracketType"]])))
            if "SymbolType" in a and a["SymbolType"] in _SYMBOL_TYPE_REV:
                out.append(_pack_prop(0x0A07, struct.pack("<H", _SYMBOL_TYPE_REV[a["SymbolType"]])))
            if "CurveType" in a:
                ct_mask = _encode_bitmask(a["CurveType"], _CURVE_TYPE_BITS)
                if ct_mask:
                    out.append(_pack_prop(0x0A08, struct.pack("<H", ct_mask)))
            if "ShadowSize" in a and a["ShadowSize"].isdigit():
                out.append(_pack_prop(0x0A09, struct.pack("<H", int(a["ShadowSize"]) & 0xFFFF)))
            if "FillType" in a and a["FillType"] in _FILL_TYPE_REV:
                out.append(_pack_prop(0x0A37, struct.pack("<H", _FILL_TYPE_REV[a["FillType"]])))
            if "HeadSize" in a and a["HeadSize"].isdigit():
                out.append(_pack_prop(0x0A20, struct.pack("<H", int(a["HeadSize"]) & 0xFFFF)))
            if "AngularSize" in a:
                out.append(_pack_prop(0x0A21, struct.pack("<h", int(round(float(a["AngularSize"]) * 10.0)))))
            if "LipSize" in a and a["LipSize"].isdigit():
                out.append(_pack_prop(0x0A22, struct.pack("<H", int(a["LipSize"]) & 0xFFFF)))
            if "ArrowheadType" in a and a["ArrowheadType"] in _ARROWHEAD_TYPE_REV:
                out.append(_pack_prop(0x0A2F, struct.pack("<H", _ARROWHEAD_TYPE_REV[a["ArrowheadType"]])))
            if "HeadCenterSize" in a and a["HeadCenterSize"].isdigit():
                out.append(_pack_prop(0x0A30, struct.pack("<H", int(a["HeadCenterSize"]) & 0xFFFF)))
            if "HeadWidth" in a and a["HeadWidth"].isdigit():
                out.append(_pack_prop(0x0A31, struct.pack("<H", int(a["HeadWidth"]) & 0xFFFF)))
            if "ArrowheadHead" in a and a["ArrowheadHead"] in _ARROWHEAD_STYLE_REV:
                out.append(_pack_prop(0x0A35, struct.pack("<H", _ARROWHEAD_STYLE_REV[a["ArrowheadHead"]])))
            if "ArrowheadTail" in a and a["ArrowheadTail"] in _ARROWHEAD_STYLE_REV:
                out.append(_pack_prop(0x0A36, struct.pack("<H", _ARROWHEAD_STYLE_REV[a["ArrowheadTail"]])))
            if "NoGo" in a and a["NoGo"] in _NOGO_REV:
                out.append(_pack_prop(0x0A38, struct.pack("<H", _NOGO_REV[a["NoGo"]])))
            if a.get("Closed", "").strip().lower() in ("yes", "true", "1"):
                out.append(_pack_prop(0x0A39, b""))
            if "ArrowEquilibriumRatio" in a and a["ArrowEquilibriumRatio"].isdigit():
                out.append(_pack_prop(0x0A33, struct.pack("<H", int(a["ArrowEquilibriumRatio"]) & 0xFFFF)))
            if "ArrowShaftSpacing" in a:
                try:
                    out.append(_pack_prop(0x0A3A, struct.pack("<H", int(round(float(a["ArrowShaftSpacing"]))) & 0xFFFF)))
                except ValueError:
                    pass
            if "CornerRadius" in a and a["CornerRadius"].isdigit():
                out.append(_pack_prop(0x0A3C, struct.pack("<H", int(a["CornerRadius"]) & 0xFFFF)))

        # Bracketed group / attachment / crossing bond (0x8017, 0x8018, 0x8019)
        if obj_tag == 0x8017:
            if "BracketUsage" in a and a["BracketUsage"] in _BRACKET_USAGE_REV:
                out.append(_pack_prop(0x0A24, struct.pack("<B", _BRACKET_USAGE_REV[a["BracketUsage"]])))
            if "PolymerRepeatPattern" in a and a["PolymerRepeatPattern"] in _POLYMER_REPEAT_REV:
                out.append(_pack_prop(0x0A25, struct.pack("<B", _POLYMER_REPEAT_REV[a["PolymerRepeatPattern"]])))
            if "PolymerFlipType" in a and a["PolymerFlipType"] in _POLYMER_FLIP_REV:
                out.append(_pack_prop(0x0A26, struct.pack("<B", _POLYMER_FLIP_REV[a["PolymerFlipType"]])))
            if "RepeatCount" in a:
                try:
                    out.append(_pack_prop(0x0A27, struct.pack("<d", float(a["RepeatCount"]))))
                except ValueError:
                    pass
            if "ComponentOrder" in a:
                try:
                    out.append(_pack_prop(0x0A28, struct.pack("<h", int(a["ComponentOrder"]))))
                except ValueError:
                    pass
            if "SRULabel" in a:
                sru_b = a["SRULabel"].encode("utf-8")
                out.append(_pack_prop(0x0A29, struct.pack("<H", 0) + sru_b))
            if "BracketedObjectIDs" in a:
                out.append(_pack_prop(0x0A2D, _pack_u32_list(a["BracketedObjectIDs"])))
        elif obj_tag == 0x8018:
            if "GraphicID" in a and a["GraphicID"].isdigit():
                out.append(_pack_prop(0x0A2A, struct.pack("<I", int(a["GraphicID"]))))
        elif obj_tag == 0x8019:
            if "BondID" in a and a["BondID"].isdigit():
                out.append(_pack_prop(0x0A2B, struct.pack("<I", int(a["BondID"]))))
            if "InnerAtomID" in a and a["InnerAtomID"].isdigit():
                out.append(_pack_prop(0x0A2C, struct.pack("<I", int(a["InnerAtomID"]))))

        # Reaction step
        if obj_tag == 0x800E:
            for attr_r, ptag_r in (
                ("ReactionStepReactants", 0x0C01),
                ("ReactionStepProducts", 0x0C02),
                ("ReactionStepPlusses", 0x0C03),
                ("ReactionStepArrows", 0x0C04),
                ("ReactionStepObjectsAboveArrow", 0x0C05),
            ):
                if attr_r in a:
                    out.append(_pack_prop(ptag_r, _pack_u32_list(a[attr_r])))

        # Recurse into child CDX objects (skip colortable, fonttable, s)
        for ch in el:
            if ch.tag in _TAG_TO_CDX_OBJ:
                _emit_elem(ch)

        out.append(struct.pack("<H", 0))

    _emit_elem(root)
    return b"".join(out)


def cdxml_to_cdx(cdxml_path: Union[str, Path], out_cdx: Optional[Union[str, Path]] = None) -> Path:
    """Convert a ``.cdxml`` file to binary ``.cdx`` using the pure-Python codec."""
    src = Path(cdxml_path)
    dst = Path(out_cdx) if out_cdx is not None else src.with_suffix(".cdx")
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_bytes(cdxml_text_to_cdx_bytes(src.read_text(encoding="utf-8")))
    return dst


# ---------------------------------------------------------------------------
# Coordinate & XML helpers
# ---------------------------------------------------------------------------

def _parse_xy(s: Optional[str]) -> Tuple[float, float]:
    if not s:
        return (0.0, 0.0)
    parts = s.strip().split()
    return (float(parts[0]), float(parts[1])) if len(parts) >= 2 else (0.0, 0.0)


def _parse_xyz(s: Optional[str]) -> Tuple[float, float, float]:
    if not s:
        return (0.0, 0.0, 0.0)
    parts = s.strip().split()
    if len(parts) >= 3:
        return (float(parts[0]), float(parts[1]), float(parts[2]))
    if len(parts) == 2:
        return (float(parts[0]), float(parts[1]), 0.0)
    return (0.0, 0.0, 0.0)


def _parse_bbox(s: Optional[str]) -> Tuple[float, float, float, float]:
    if not s:
        return (0.0, 0.0, 0.0, 0.0)
    parts = [float(x) for x in s.strip().split()[:4]]
    while len(parts) < 4:
        parts.append(0.0)
    return (parts[0], parts[1], parts[2], parts[3])


def _norm_rect(x0: float, y0: float, x1: float, y1: float) -> Tuple[float, float, float, float]:
    return (min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))


def _rect_area(r: Tuple[float, float, float, float]) -> float:
    return max(0.0, r[2] - r[0]) * max(0.0, r[3] - r[1])


def _rect_intersect_area(a: Tuple[float, float, float, float], b: Tuple[float, float, float, float]) -> float:
    ix = max(0.0, min(a[2], b[2]) - max(a[0], b[0]))
    iy = max(0.0, min(a[3], b[3]) - max(a[1], b[1]))
    return ix * iy


def _union_rects(rects: Sequence[Tuple[float, float, float, float]]) -> Optional[Tuple[float, float, float, float]]:
    if not rects:
        return None
    return (
        min(r[0] for r in rects),
        min(r[1] for r in rects),
        max(r[2] for r in rects),
        max(r[3] for r in rects),
    )


def _indent_cdxml(elem: ET.Element, level: int = 0) -> None:
    """Pretty-indent container elements while keeping <t><s>...</s></t> inline."""
    if elem.tag in ("t", "s"):
        return
    children = list(elem)
    if not children:
        return
    indent_child = "\n" + ("  " * (level + 1))
    indent_self = "\n" + ("  " * level)
    elem.text = indent_child
    for idx, ch in enumerate(children):
        _indent_cdxml(ch, level + 1)
        ch.tail = indent_child if idx + 1 < len(children) else indent_self


def _serialize_cdxml(root: ET.Element) -> str:
    _indent_cdxml(root, 0)
    body = ET.tostring(root, encoding="unicode")
    return _CDXML_DECLARATION + body + "\n"


def _estimate_t_bbox(t_el: ET.Element, default_size: float) -> Optional[Tuple[float, float, float, float]]:
    """Estimate visible text bounding box for a <t> element."""
    xs: List[float] = []
    ys: List[float] = []
    if "p" in t_el.attrib:
        px, py = _parse_xy(t_el.attrib["p"])
        xs.append(px)
        ys.append(py)
        t_just = t_el.attrib.get("Justification", t_el.attrib.get("LabelJustification", "Left")).lower()
        line_ws: List[float] = [0.0]
        max_sz = 0.0
        for s_el in t_el.findall(".//s"):
            stxt = s_el.text or ""
            ssz = float(s_el.attrib.get("size", default_size))
            sfc = int(s_el.attrib.get("face", "0")) if s_el.attrib.get("face", "0").lstrip("-").isdigit() else 0
            max_sz = max(max_sz, ssz)
            eff_sz = ssz * (0.72 if ((sfc & 96) in (32, 64)) else 1.0)
            parts = stxt.split("\n")
            for idx_p, part in enumerate(parts):
                if idx_p > 0:
                    line_ws.append(0.0)
                w_part = 0.0
                for ch in part:
                    w_part += (1.0 if _CJK_RE.match(ch) else 0.58) * eff_sz
                line_ws[-1] += w_part
        tw = max(line_ws) if line_ws else 0.0
        if tw > 0.2:
            if t_just == "right":
                xs.append(px - tw)
            elif t_just == "center":
                xs.extend([px - 0.5 * tw, px + 0.5 * tw])
            else:
                xs.append(px + tw)
        if max_sz > 0.0:
            ys.append(py - 0.80 * max_sz)
            ys.append(py + (max(0, len(line_ws) - 1)) * 1.24 * max_sz + 0.25 * max_sz)
    if "BoundingBox" in t_el.attrib:
        bx0, by0, bx1, by1 = _norm_rect(*_parse_bbox(t_el.attrib["BoundingBox"]))
        if bx1 > bx0 or by1 > by0:
            xs.extend([bx0, bx1])
            ys.extend([by0, by1])
    if not xs or not ys:
        return None
    return (min(xs), min(ys), max(xs), max(ys))


def _element_visual_bbox(
    elem: ET.Element,
    default_size: float,
    *,
    skip_group_own_bbox: bool = True,
) -> Optional[Tuple[float, float, float, float]]:
    """Compute tight visual bounding box for a CDXML element (skipping folded inner superatom fragments)."""
    tag = elem.tag
    if tag == "t":
        return _estimate_t_bbox(elem, default_size)
    if tag == "n":
        rects: List[Tuple[float, float, float, float]] = []
        if "p" in elem.attrib:
            px, py = _parse_xy(elem.attrib["p"])
            rects.append((px, py, px, py))
        for ch in elem:
            if ch.tag == "t":
                rb = _estimate_t_bbox(ch, default_size)
                if rb is not None:
                    rects.append(rb)
        return _union_rects(rects)
    if tag == "fragment":
        rects = []
        for ch in elem:
            if ch.tag == "n":
                rb = _element_visual_bbox(ch, default_size, skip_group_own_bbox=skip_group_own_bbox)
                if rb is not None:
                    rects.append(rb)
        return _union_rects(rects)
    if tag == "graphic" or tag == "orbital":
        xs: List[float] = []
        ys: List[float] = []
        if "BoundingBox" in elem.attrib:
            bx0, by0, bx1, by1 = _parse_bbox(elem.attrib["BoundingBox"])
            xs.extend([bx0, bx1])
            ys.extend([by0, by1])
        for k in ("Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D"):
            if k in elem.attrib:
                px, py = _parse_xy(elem.attrib[k])
                xs.append(px)
                ys.append(py)
        if "Center3D" in elem.attrib and "MajorAxisEnd3D" in elem.attrib:
            gt = elem.attrib.get("GraphicType", "")
            ot = elem.attrib.get("OrbitalType", "").lower()
            is_sphere = (tag == "graphic" and (gt == "Oval" or (gt == "Orbital" and ot in ("s", "sshaded", "sfilled")))) or (
                tag == "orbital" and ot in ("s", "sshaded", "sfilled")
            )
            if is_sphere:
                cx, cy = _parse_xy(elem.attrib["Center3D"])
                mx, my = _parse_xy(elem.attrib["MajorAxisEnd3D"])
                rx = math.hypot(mx - cx, my - cy)
                if "MinorAxisEnd3D" in elem.attrib:
                    nx, ny = _parse_xy(elem.attrib["MinorAxisEnd3D"])
                    ry = math.hypot(nx - cx, ny - cy) or rx
                else:
                    ry = rx
                xs.extend([cx - rx, cx + rx])
                ys.extend([cy - ry, cy + ry])
        return (min(xs), min(ys), max(xs), max(ys)) if xs and ys else None
    if tag == "arrow":
        xs = []
        ys = []
        if "BoundingBox" in elem.attrib:
            bx0, by0, bx1, by1 = _parse_bbox(elem.attrib["BoundingBox"])
            xs.extend([bx0, bx1])
            ys.extend([by0, by1])
        for k in ("Tail3D", "Head3D"):
            if k in elem.attrib:
                px, py = _parse_xy(elem.attrib[k])
                xs.append(px)
                ys.append(py)
        if "AngularSize" in elem.attrib:
            for k in ("Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D"):
                if k in elem.attrib:
                    px, py = _parse_xy(elem.attrib[k])
                    xs.append(px)
                    ys.append(py)
        return (min(xs), min(ys), max(xs), max(ys)) if xs and ys else None
    if tag == "curve":
        xs = []
        ys = []
        if "BoundingBox" in elem.attrib:
            bx0, by0, bx1, by1 = _parse_bbox(elem.attrib["BoundingBox"])
            xs.extend([bx0, bx1])
            ys.extend([by0, by1])
        if "CurvePoints" in elem.attrib:
            nums = [float(v) for v in elem.attrib["CurvePoints"].strip().split()]
            xs.extend(nums[0::2])
            ys.extend(nums[1::2])
        if "CurvePoints3D" in elem.attrib:
            nums = [float(v) for v in elem.attrib["CurvePoints3D"].strip().split()]
            xs.extend(nums[0::3])
            ys.extend(nums[1::3])
        return (min(xs), min(ys), max(xs), max(ys)) if xs and ys else None
    if tag in ("group", "page"):
        rects = []
        for ch in elem:
            rb = _element_visual_bbox(ch, default_size, skip_group_own_bbox=skip_group_own_bbox)
            if rb is not None:
                rects.append(rb)
        if not rects and not skip_group_own_bbox and "BoundingBox" in elem.attrib:
            return _norm_rect(*_parse_bbox(elem.attrib["BoundingBox"]))
        return _union_rects(rects)
    return None


def _iter_top_level_fragments(container: ET.Element) -> Iterable[ET.Element]:
    for ch in container:
        if ch.tag == "fragment":
            yield ch
        elif ch.tag == "group":
            yield from _iter_top_level_fragments(ch)


def _iter_page_elements_recursive(container: ET.Element) -> Iterable[ET.Element]:
    for ch in container:
        if ch.tag == "group":
            yield from _iter_page_elements_recursive(ch)
        else:
            yield ch


# ---------------------------------------------------------------------------
# Color table & font table management
# ---------------------------------------------------------------------------

def _ensure_colortable_and_black(root: ET.Element) -> Tuple[int, Dict[int, Tuple[float, float, float]], Tuple[float, float, float]]:
    """Ensure <colortable> has pure black; return ``(black_idx, ctable_rgb, bg_rgb)``."""
    ct_el = root.find("colortable")
    if ct_el is None:
        ct_el = ET.Element("colortable")
        ET.SubElement(ct_el, "color", {"r": "1.0000", "g": "1.0000", "b": "1.0000"})
        ET.SubElement(ct_el, "color", {"r": "0.0000", "g": "0.0000", "b": "0.0000"})
        root.insert(0, ct_el)

    ctable: Dict[int, Tuple[float, float, float]] = {
        0: (0.0, 0.0, 0.0),
        1: (1.0, 1.0, 1.0),
    }
    black_idx: Optional[int] = None
    color_elems = ct_el.findall("color")
    for idx, c_el in enumerate(color_elems):
        cdxml_idx = idx + 2
        r = float(c_el.attrib.get("r", "0"))
        g = float(c_el.attrib.get("g", "0"))
        b = float(c_el.attrib.get("b", "0"))
        ctable[cdxml_idx] = (r, g, b)
        if black_idx is None and r <= 0.01 and g <= 0.01 and b <= 0.01:
            black_idx = cdxml_idx

    if black_idx is None:
        ET.SubElement(ct_el, "color", {"r": "0.0000", "g": "0.0000", "b": "0.0000"})
        black_idx = len(color_elems) + 2
        ctable[black_idx] = (0.0, 0.0, 0.0)

    bg_attr = root.attrib.get("bgcolor", "2")
    bg_idx = int(bg_attr) if bg_attr.lstrip("-").isdigit() else 2
    bg_rgb = ctable.get(bg_idx, (1.0, 1.0, 1.0))
    return black_idx, ctable, bg_rgb


def _is_rgb_black(rgb: Tuple[float, float, float]) -> bool:
    return rgb[0] <= 0.02 and rgb[1] <= 0.02 and rgb[2] <= 0.02


def _is_rgb_close(a: Tuple[float, float, float], b: Tuple[float, float, float], tol: float = 0.04) -> bool:
    return abs(a[0] - b[0]) <= tol and abs(a[1] - b[1]) <= tol and abs(a[2] - b[2]) <= tol


def _resolve_rgb(col_attr: Optional[str], ctable: Dict[int, Tuple[float, float, float]], default: Tuple[float, float, float]) -> Tuple[float, float, float]:
    if col_attr is None or not str(col_attr).strip().lstrip("-").isdigit():
        return default
    return ctable.get(int(col_attr), default)


def _ensure_font_entry(root: ET.Element, font_name: str, charset: str = "iso-8859-1") -> Tuple[str, Dict[str, str]]:
    """Ensure ``font_name`` exists in ``<fonttable>``; return ``(font_id, id_to_name)``."""
    ft_el = root.find("fonttable")
    if ft_el is None:
        ft_el = ET.Element("fonttable")
        insert_idx = 1 if root.find("colortable") is not None else 0
        root.insert(insert_idx, ft_el)

    id_to_name: Dict[str, str] = {}
    used_int_ids: Set[int] = set()
    target_id: Optional[str] = None
    want_low = font_name.strip().lower()

    for f_el in ft_el.findall("font"):
        fid = f_el.attrib.get("id", "").strip()
        fname = f_el.attrib.get("name", "").strip()
        if fid:
            id_to_name[fid] = fname
            if fid.isdigit():
                used_int_ids.add(int(fid))
            if target_id is None and fname.lower() == want_low:
                target_id = fid

    if target_id is None:
        if 3 not in used_int_ids:
            new_id = "3"
        else:
            new_id = str(max(used_int_ids, default=2) + 1)
        ET.SubElement(ft_el, "font", {"id": new_id, "charset": charset, "name": font_name})
        id_to_name[new_id] = font_name
        target_id = new_id

    return target_id, id_to_name


def _is_cjk_font_name(name: str) -> bool:
    low = name.strip().lower()
    return any(hint in low for hint in _CJK_FONT_HINTS)


# ---------------------------------------------------------------------------
# Coordinate scaling & shifting helpers
# ---------------------------------------------------------------------------

def _transform_xy_str(s: str, scale: float = 1.0, dx: float = 0.0, dy: float = 0.0) -> str:
    x, y = _parse_xy(s)
    return f"{_fmt2(x * scale + dx)} {_fmt2(y * scale + dy)}"


def _transform_xyz_str(s: str, scale: float = 1.0, dx: float = 0.0, dy: float = 0.0) -> str:
    x, y, z = _parse_xyz(s)
    return f"{_fmt2(x * scale + dx)} {_fmt2(y * scale + dy)} {_fmt2(z * scale)}"


def _transform_bbox_str(s: str, scale: float = 1.0, dx: float = 0.0, dy: float = 0.0) -> str:
    # Preserve endpoint ordering (critical for GraphicType="Line" diagonal slopes)
    x0, y0, x1, y1 = _parse_bbox(s)
    return (
        f"{_fmt2(x0 * scale + dx)} {_fmt2(y0 * scale + dy)} "
        f"{_fmt2(x1 * scale + dx)} {_fmt2(y1 * scale + dy)}"
    )


def _transform_curve_points_2d(s: str, scale: float = 1.0, dx: float = 0.0, dy: float = 0.0) -> str:
    nums = [float(v) for v in s.strip().split()]
    out: List[str] = []
    for idx in range(0, len(nums) - 1, 2):
        out.append(_fmt2(nums[idx] * scale + dx))
        out.append(_fmt2(nums[idx + 1] * scale + dy))
    return " ".join(out)


def _transform_curve_points_3d(s: str, scale: float = 1.0, dx: float = 0.0, dy: float = 0.0) -> str:
    nums = [float(v) for v in s.strip().split()]
    out: List[str] = []
    for idx in range(0, len(nums) - 2, 3):
        out.append(_fmt2(nums[idx] * scale + dx))
        out.append(_fmt2(nums[idx + 1] * scale + dy))
        out.append(_fmt2(nums[idx + 2] * scale))
    return " ".join(out)


def _transform_coords_subtree(elem: ET.Element, *, scale: float = 1.0, dx: float = 0.0, dy: float = 0.0) -> None:
    """Scale and translate all 2D/3D coordinate attributes across a subtree."""
    for node in elem.iter():
        a = node.attrib
        for k2 in ("p", "Position2D"):
            if k2 in a:
                a[k2] = _transform_xy_str(a[k2], scale=scale, dx=dx, dy=dy)
        if "BoundingBox" in a:
            a["BoundingBox"] = _transform_bbox_str(a["BoundingBox"], scale=scale, dx=dx, dy=dy)
        for k3 in ("Head3D", "Tail3D", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D", "ControlPoint3D"):
            if k3 in a:
                a[k3] = _transform_xyz_str(a[k3], scale=scale, dx=dx, dy=dy)
        if "CurvePoints" in a:
            a["CurvePoints"] = _transform_curve_points_2d(a["CurvePoints"], scale=scale, dx=dx, dy=dy)
        if "CurvePoints3D" in a:
            a["CurvePoints3D"] = _transform_curve_points_3d(a["CurvePoints3D"], scale=scale, dx=dx, dy=dy)


def _refresh_group_bboxes(container: ET.Element, default_size: float) -> Optional[Tuple[float, float, float, float]]:
    """Recompute <group> BoundingBox attributes bottom-up from surviving children."""
    rects: List[Tuple[float, float, float, float]] = []
    for ch in container:
        if ch.tag == "group":
            gb = _refresh_group_bboxes(ch, default_size)
            if gb is not None:
                ch.attrib["BoundingBox"] = f"{_fmt2(gb[0])} {_fmt2(gb[1])} {_fmt2(gb[2])} {_fmt2(gb[3])}"
                rects.append(gb)
            else:
                ch.attrib.pop("BoundingBox", None)
        else:
            rb = _element_visual_bbox(ch, default_size, skip_group_own_bbox=True)
            if rb is not None:
                rects.append(rb)
    return _union_rects(rects)


def _prune_empty_groups(container: ET.Element) -> None:
    """Remove empty <group> elements bottom-up after frame stripping."""
    for ch in list(container):
        if ch.tag == "group":
            _prune_empty_groups(ch)
            if len(ch) == 0:
                container.remove(ch)


def _estimate_current_bond_length(root: ET.Element) -> float:
    raw_bl = root.attrib.get("BondLength")
    if raw_bl:
        try:
            v = float(raw_bl)
            if v > 1e-3:
                return v
        except ValueError:
            pass
    lengths: List[float] = []
    for frag in root.iter("fragment"):
        pts: Dict[str, Tuple[float, float]] = {}
        for ch in frag:
            if ch.tag == "n" and "id" in ch.attrib and "p" in ch.attrib:
                pts[ch.attrib["id"]] = _parse_xy(ch.attrib["p"])
        for ch in frag:
            if ch.tag == "b":
                b_id = ch.attrib.get("B")
                e_id = ch.attrib.get("E")
                if b_id in pts and e_id in pts:
                    d = math.hypot(pts[e_id][0] - pts[b_id][0], pts[e_id][1] - pts[b_id][1])
                    if d > 1.0:
                        lengths.append(d)
    if lengths:
        lengths.sort()
        return lengths[len(lengths) // 2]
    return 14.4


# ---------------------------------------------------------------------------
# Report & main normalization pipeline
# ---------------------------------------------------------------------------

@dataclass
class NormalizationReport:
    """Structured summary returned by ``normalize_external_cdxml``."""

    ok: bool
    input_path: str
    output_path: Optional[str]
    removed_frames: int = 0
    recolored_texts: int = 0
    font_unified: bool = False
    scale_factor: float = 1.0
    bbox_before: Optional[List[float]] = None
    bbox_after: Optional[List[float]] = None
    cdxml_text: str = ""
    outputs: Dict[str, str] = field(default_factory=dict)
    error: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        out = asdict(self)
        if out.get("error") is None:
            out.pop("error", None)
        return out


def _strip_outer_frames_on_page(
    page: ET.Element,
    ctable: Dict[int, Tuple[float, float, float]],
    bg_rgb: Tuple[float, float, float],
    default_size: float,
) -> int:
    parent_map: Dict[ET.Element, ET.Element] = {ch: par for par in page.iter() for ch in par}

    frag_bboxes: List[Tuple[float, float, float, float]] = []
    for frag in _iter_top_level_fragments(page):
        fb = _element_visual_bbox(frag, default_size)
        if fb is not None:
            # Ensure positive area even for 1D linear fragments
            fx0, fy0, fx1, fy1 = fb
            if fx1 - fx0 < 1.0:
                fx0 -= 0.5
                fx1 += 0.5
            if fy1 - fy0 < 1.0:
                fy0 -= 0.5
                fy1 += 0.5
            frag_bboxes.append((fx0, fy0, fx1, fy1))

    total_frag_area = sum(_rect_area(fb) for fb in frag_bboxes)
    frag_union = _union_rects(frag_bboxes)

    # Collect standalone text centers & non-rectangle content bounds
    node_ts: Set[ET.Element] = {t for n in page.iter("n") for t in n.findall("t")}
    top_t_bboxes: List[Tuple[float, float, float, float]] = []
    non_rect_bboxes: List[Tuple[float, float, float, float]] = list(frag_bboxes)
    rect_graphics: List[Tuple[ET.Element, Tuple[float, float, float, float]]] = []

    for el in _iter_page_elements_recursive(page):
        if el.tag == "fragment":
            continue
        if el.tag == "t" and el not in node_ts:
            tb = _estimate_t_bbox(el, default_size)
            if tb is not None:
                top_t_bboxes.append(tb)
                non_rect_bboxes.append(tb)
        elif el.tag == "graphic" and el.attrib.get("GraphicType") == "Rectangle":
            if "BoundingBox" in el.attrib:
                rect_graphics.append((el, _norm_rect(*_parse_bbox(el.attrib["BoundingBox"]))))
        else:
            eb = _element_visual_bbox(el, default_size)
            if eb is not None:
                non_rect_bboxes.append(eb)

    content_bbox = _union_rects(non_rect_bboxes)
    if content_bbox is None or not rect_graphics:
        return 0

    cb_x0, cb_y0, cb_x1, cb_y1 = content_bbox
    cb_w = max(cb_x1 - cb_x0, 1.0)
    cb_h = max(cb_y1 - cb_y0, 1.0)

    page_h = cb_h
    if "BoundingBox" in page.attrib:
        pb = _norm_rect(*_parse_bbox(page.attrib["BoundingBox"]))
        page_h = max(pb[3] - pb[1], cb_h)

    frames_to_remove: List[Tuple[ET.Element, Tuple[float, float, float, float]]] = []
    frame_elem_set: Set[ET.Element] = set()

    for g_el, r in rect_graphics:
        rx0, ry0, rx1, ry1 = r
        rw = max(rx1 - rx0, 0.0)
        rh = max(ry1 - ry0, 0.0)
        if rw <= 0.1 or rh <= 0.1:
            continue

        # Compute fragment enclosure ratios
        enc_area_ratio = 0.0
        enc_frag_cnt = 0
        if frag_bboxes and total_frag_area > 0.0:
            enc_area = sum(_rect_intersect_area(r, fb) for fb in frag_bboxes)
            enc_area_ratio = enc_area / total_frag_area
            for fb in frag_bboxes:
                fcx = 0.5 * (fb[0] + fb[2])
                fcy = 0.5 * (fb[1] + fb[3])
                if rx0 <= fcx <= rx1 and ry0 <= fcy <= ry1:
                    enc_frag_cnt += 1

        # Case 1: Outer slide border frame enclosing the overall scheme
        is_outer_frame = False
        spans_content = rw >= 0.80 * cb_w and rh >= 0.80 * cb_h
        if frag_bboxes:
            encloses_frags = enc_area_ratio >= 0.75 or (
                len(frag_bboxes) > 0 and enc_frag_cnt >= math.ceil(0.75 * len(frag_bboxes))
            )
            if spans_content and encloses_frags:
                is_outer_frame = True
            elif encloses_frags and frag_union is not None:
                fu_w = max(frag_union[2] - frag_union[0], 1.0)
                fu_h = max(frag_union[3] - frag_union[1], 1.0)
                if len(frag_bboxes) >= 2 and rw >= 0.80 * fu_w and rh >= 0.80 * fu_h and rw >= 0.80 * cb_w:
                    is_outer_frame = True
        else:
            # Text-only page: large outer border wrapping >= 75% of captions
            enc_t = sum(
                1
                for tb in top_t_bboxes
                if rx0 <= 0.5 * (tb[0] + tb[2]) <= rx1 and ry0 <= 0.5 * (tb[1] + tb[3]) <= ry1
            )
            if spans_content and top_t_bboxes and enc_t >= math.ceil(0.75 * len(top_t_bboxes)):
                is_outer_frame = True

        # Case 2: Decorative top/bottom full-width colored slide header or footer bar
        is_header_bar = False
        if not is_outer_frame:
            rt_low = g_el.attrib.get("RectangleType", "").lower()
            ft_low = g_el.attrib.get("FillType", "").lower()
            is_filled = ("solid" in ft_low) or ("filled" in rt_low) or ("shaded" in ft_low) or ("shaded" in rt_low)
            g_rgb = _resolve_rgb(g_el.attrib.get("color"), ctable, (0.0, 0.0, 0.0))
            is_colored = not _is_rgb_close(g_rgb, bg_rgb)
            near_top_or_bottom = (ry1 <= cb_y0 + 0.22 * cb_h) or (ry0 >= cb_y1 - 0.22 * cb_h)
            if (
                is_filled
                and is_colored
                and rw >= 0.80 * cb_w
                and rh < 0.15 * max(page_h, cb_h)
                and enc_area_ratio < 0.05
                and near_top_or_bottom
            ):
                is_header_bar = True

        if is_outer_frame or is_header_bar:
            frames_to_remove.append((g_el, r))
            frame_elem_set.add(g_el)

    # Also remove invisible background-colored corner registration squares attached to stripped outer frames
    spacers_to_remove: List[ET.Element] = []
    if frames_to_remove:
        for g_el, r in rect_graphics:
            if g_el in frame_elem_set:
                continue
            rt_low = g_el.attrib.get("RectangleType", "").lower()
            ft_low = g_el.attrib.get("FillType", "").lower()
            if ("solid" in ft_low) or ("filled" in rt_low) or ("roundedge" in rt_low):
                continue
            g_rgb = _resolve_rgb(g_el.attrib.get("color"), ctable, (0.0, 0.0, 0.0))
            if not _is_rgb_close(g_rgb, bg_rgb):
                continue
            rw = r[2] - r[0]
            rh = r[3] - r[1]
            rcx = 0.5 * (r[0] + r[2])
            rcy = 0.5 * (r[1] + r[3])
            has_content_inside = any(
                r[0] <= 0.5 * (b[0] + b[2]) <= r[2] and r[1] <= 0.5 * (b[1] + b[3]) <= r[3]
                for b in non_rect_bboxes
            )
            if has_content_inside:
                continue
            for _, fr in frames_to_remove:
                fw = max(fr[2] - fr[0], 1.0)
                fh = max(fr[3] - fr[1], 1.0)
                if rw <= 0.12 * fw and rh <= 0.12 * fh:
                    corners = (
                        (fr[0], fr[1]),
                        (fr[2], fr[1]),
                        (fr[0], fr[3]),
                        (fr[2], fr[3]),
                    )
                    if any(math.hypot(rcx - cx, rcy - cy) <= 0.08 * max(fw, fh) for cx, cy in corners):
                        spacers_to_remove.append(g_el)
                        break

    removed_ids: Set[str] = set()
    for g_el, _ in frames_to_remove:
        par = parent_map.get(g_el)
        if par is not None:
            if "id" in g_el.attrib:
                removed_ids.add(g_el.attrib["id"])
            par.remove(g_el)

    for sp_el in spacers_to_remove:
        par = parent_map.get(sp_el)
        if par is not None:
            if "id" in sp_el.attrib:
                removed_ids.add(sp_el.attrib["id"])
            par.remove(sp_el)

    # Remove any standalone <objecttag> solely referencing a removed frame id
    if removed_ids:
        for ot_el in list(page.iter("objecttag")):
            if ot_el.attrib.get("RefObject") in removed_ids or ot_el.attrib.get("ObjectID") in removed_ids:
                par = parent_map.get(ot_el)
                if par is not None:
                    par.remove(ot_el)

    _prune_empty_groups(page)
    _refresh_group_bboxes(page, default_size)
    return len(frames_to_remove)


def normalize_external_cdxml(
    input_path: Union[str, Path],
    output_path: Optional[Union[str, Path]] = None,
    *,
    strip_outer_frames: bool = True,
    monochrome_text: bool = True,
    monochrome_all: bool = False,
    font_name: Optional[str] = "Arial",
    label_size: Optional[float] = None,
    caption_size: Optional[float] = None,
    target_bond_length: Optional[float] = None,
    tight_crop: bool = True,
    margin_pt: float = 12.0,
    write_cdx: bool = False,
    write_svg: bool = False,
    write_png: bool = False,
) -> Dict[str, Any]:
    """Normalize an externally authored ``.cdxml`` or binary ``.cdx`` file.

    Returns a JSON-serializable summary dict containing ``ok``, ``input_path``,
    ``output_path``, ``removed_frames``, ``recolored_texts``, ``font_unified``,
    ``scale_factor``, ``bbox_before``, ``bbox_after``, ``cdxml_text``, and
    ``outputs``. When ``output_path`` is ``None``, no files are written to disk.
    """
    src = Path(input_path)
    if not src.is_file():
        return NormalizationReport(
            ok=False,
            input_path=str(src),
            output_path=str(output_path) if output_path is not None else None,
            error=f"Input file not found: {src}",
        ).to_dict()

    if output_path is None and (write_cdx or write_svg or write_png):
        return NormalizationReport(
            ok=False,
            input_path=str(src),
            output_path=None,
            error="output_path is required when write_cdx, write_svg, or write_png is True.",
        ).to_dict()

    raw_bytes = src.read_bytes()
    is_binary_cdx = src.suffix.lower() == ".cdx" or raw_bytes[:8] == b"VjCD0100"
    try:
        if is_binary_cdx:
            cdxml_in = cdx_bytes_to_cdxml_text(raw_bytes)
        else:
            try:
                cdxml_in = raw_bytes.decode("utf-8-sig")
            except UnicodeDecodeError:
                cdxml_in = raw_bytes.decode("latin-1")
        root = ET.fromstring(cdxml_in)
    except Exception as exc:
        return NormalizationReport(
            ok=False,
            input_path=str(src),
            output_path=str(output_path) if output_path is not None else None,
            error=f"Failed to parse input file {src}: {exc}",
        ).to_dict()

    if root.tag != "CDXML":
        return NormalizationReport(
            ok=False,
            input_path=str(src),
            output_path=str(output_path) if output_path is not None else None,
            error=f"Input XML root must be <CDXML>, got <{root.tag}>.",
        ).to_dict()

    default_label_size = float(root.attrib.get("LabelSize", "14.0"))
    pages = root.findall("page") or [root]

    # Measure initial bounding box before mutations
    before_rects = [
        rb
        for pg in pages
        if (rb := _element_visual_bbox(pg, default_label_size, skip_group_own_bbox=False)) is not None
    ]
    before_union = _union_rects(before_rects)
    if before_union is None and "BoundingBox" in root.attrib:
        before_union = _norm_rect(*_parse_bbox(root.attrib["BoundingBox"]))
    bbox_before = [round(v, 2) for v in before_union] if before_union is not None else None

    # Ensure <colortable> has pure black and resolve palette
    black_idx, ctable, bg_rgb = _ensure_colortable_and_black(root)
    black_str = str(black_idx)

    # Pass 1: Strip decorative outer slide frames and header/footer bars
    removed_frames = 0
    if strip_outer_frames:
        for pg in pages:
            removed_frames += _strip_outer_frames_on_page(pg, ctable, bg_rgb, default_label_size)

    # Identify atom-label <t> vs standalone caption/title <t>
    node_t_set: Set[ET.Element] = {t for n in root.iter("n") for t in n.findall("t")}
    node_s_set: Set[ET.Element] = {s for t in node_t_set for s in t.iter("s")}

    # Pass 2: Monochrome normalization
    root_fg_rgb = _resolve_rgb(root.attrib.get("color"), ctable, (0.0, 0.0, 0.0))
    recolored_texts = 0
    if monochrome_all:
        if not _is_rgb_black(root_fg_rgb):
            root.attrib["color"] = black_str
            root_fg_rgb = (0.0, 0.0, 0.0)
        for t_el in root.iter("t"):
            t_rgb = _resolve_rgb(t_el.attrib.get("color"), ctable, root_fg_rgb)
            changed = False
            if "color" in t_el.attrib and not _is_rgb_black(t_rgb):
                changed = True
            t_el.attrib["color"] = black_str
            for s_el in t_el.iter("s"):
                s_rgb = _resolve_rgb(s_el.attrib.get("color"), ctable, t_rgb)
                if not _is_rgb_black(s_rgb):
                    changed = True
                s_el.attrib["color"] = black_str
            if changed:
                recolored_texts += 1
        for el in root.iter():
            if el.tag in ("n", "b", "arrow", "curve", "bracketedgroup"):
                if "color" in el.attrib:
                    el.attrib["color"] = black_str
            elif el.tag == "graphic":
                if el.attrib.get("GraphicType", "") != "Orbital":
                    el.attrib["color"] = black_str
    elif monochrome_text:
        for t_el in root.iter("t"):
            if t_el in node_t_set:
                continue
            t_rgb = _resolve_rgb(t_el.attrib.get("color"), ctable, root_fg_rgb)
            changed = False
            if "color" in t_el.attrib and not _is_rgb_black(t_rgb):
                changed = True
            if "color" in t_el.attrib or changed:
                t_el.attrib["color"] = black_str
            for s_el in t_el.iter("s"):
                s_rgb = _resolve_rgb(s_el.attrib.get("color"), ctable, t_rgb)
                if not _is_rgb_black(s_rgb):
                    changed = True
                s_el.attrib["color"] = black_str
            if changed:
                t_el.attrib["color"] = black_str
                recolored_texts += 1

    # Pass 3: Font unification (preserving Symbol & CJK fonts)
    font_unified = False
    if font_name:
        target_fid, font_id_to_name = _ensure_font_entry(root, font_name)
        symbol_fids = {fid for fid, fn in font_id_to_name.items() if fn.strip().lower() in _SYMBOL_FONT_NAMES}
        cjk_fids = {fid for fid, fn in font_id_to_name.items() if _is_cjk_font_name(fn)}
        fallback_cjk_fid: Optional[str] = next(iter(cjk_fids), None)

        for s_el in root.iter("s"):
            txt = s_el.text or ""
            cur_fid = s_el.attrib.get("font", "")
            if cur_fid in symbol_fids:
                continue
            if _CJK_RE.search(txt):
                if cur_fid in cjk_fids:
                    continue
                if fallback_cjk_fid is None:
                    fallback_cjk_fid, font_id_to_name = _ensure_font_entry(root, "Microsoft YaHei", charset="GB2312")
                    cjk_fids.add(fallback_cjk_fid)
                s_el.attrib["font"] = fallback_cjk_fid
                continue
            # Normalize CJK-only precomposed degree glyphs that render as missing boxes in Latin fonts (e.g. Arial)
            if "\u2103" in txt or "\u2109" in txt:
                s_el.text = txt.replace("\u2103", "\u00b0C").replace("\u2109", "\u00b0F")
            if cur_fid != target_fid:
                s_el.attrib["font"] = target_fid
                font_unified = True
        if root.attrib.get("LabelFont") != target_fid:
            root.attrib["LabelFont"] = target_fid
            font_unified = True
        if root.attrib.get("CaptionFont") != target_fid:
            root.attrib["CaptionFont"] = target_fid
            font_unified = True
        # Even if all spans were already on target_fid, report font_unified=True when font_name is unified
        font_unified = True

    # Pass 4: Proportional rescaling (target_bond_length)
    scale_factor = 1.0
    if target_bond_length is not None and float(target_bond_length) > 1e-3:
        cur_bl = _estimate_current_bond_length(root)
        cand_scale = float(target_bond_length) / cur_bl
        if abs(cand_scale - 1.0) > 0.01:
            scale_factor = cand_scale
            for pg in pages:
                _transform_coords_subtree(pg, scale=scale_factor)
                for dim_k in ("Width", "Height"):
                    if dim_k in pg.attrib:
                        try:
                            pg.attrib[dim_k] = _fmt2(float(pg.attrib[dim_k]) * scale_factor)
                        except ValueError:
                            pass
            if "BoundingBox" in root.attrib:
                root.attrib["BoundingBox"] = _transform_bbox_str(root.attrib["BoundingBox"], scale=scale_factor)
            root.attrib["BondLength"] = _fmt2(float(target_bond_length))
            for mk in ("LineWidth", "BoldWidth", "HashSpacing", "MarginWidth"):
                if mk in root.attrib:
                    try:
                        root.attrib[mk] = _fmt2(float(root.attrib[mk]) * scale_factor)
                    except ValueError:
                        pass
            if label_size is None and "LabelSize" in root.attrib:
                try:
                    root.attrib["LabelSize"] = _fmt1(float(root.attrib["LabelSize"]) * scale_factor)
                except ValueError:
                    pass
            if caption_size is None and "CaptionSize" in root.attrib:
                try:
                    root.attrib["CaptionSize"] = _fmt1(float(root.attrib["CaptionSize"]) * scale_factor)
                except ValueError:
                    pass
            for el in root.iter():
                if el is root:
                    continue
                for lk in ("LineWidth", "BoldWidth", "HashSpacing", "MarginWidth", "LineHeight", "CaptionLineHeight", "WordWrapWidth"):
                    if lk in el.attrib:
                        try:
                            el.attrib[lk] = _fmt2(float(el.attrib[lk]) * scale_factor)
                        except ValueError:
                            pass
                if el.tag == "s" and "size" in el.attrib:
                    is_atom_s = el in node_s_set
                    if (is_atom_s and label_size is None) or ((not is_atom_s) and caption_size is None):
                        try:
                            el.attrib["size"] = _fmt1(float(el.attrib["size"]) * scale_factor)
                        except ValueError:
                            pass

    # Apply explicit label_size / caption_size overrides AFTER proportional scaling
    if label_size is not None:
        ls_str = _fmt1(float(label_size))
        root.attrib["LabelSize"] = ls_str
        for s_el in node_s_set:
            s_el.attrib["size"] = ls_str
    if caption_size is not None:
        cs_str = _fmt1(float(caption_size))
        root.attrib["CaptionSize"] = cs_str
        for s_el in root.iter("s"):
            if s_el not in node_s_set:
                s_el.attrib["size"] = cs_str

    eff_label_size = float(root.attrib.get("LabelSize", str(default_label_size)))

    # Pass 5: Tight crop
    bbox_after: Optional[List[float]] = None
    if tight_crop:
        # Remove unused arc-center handles on straight arrows so viewport stays tight
        for arr_el in root.iter("arrow"):
            if "AngularSize" not in arr_el.attrib:
                for bogus_k in ("Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D"):
                    arr_el.attrib.pop(bogus_k, None)

        max_page_w = 0.0
        max_page_h = 0.0
        for pg in pages:
            tight_bb = _element_visual_bbox(pg, eff_label_size, skip_group_own_bbox=True)
            if tight_bb is None:
                continue
            tx0, ty0, tx1, ty1 = tight_bb
            dx = float(margin_pt) - tx0
            dy = float(margin_pt) - ty0
            for ch in pg:
                _transform_coords_subtree(ch, scale=1.0, dx=dx, dy=dy)
            _refresh_group_bboxes(pg, eff_label_size)
            new_w = max(40.0, (tx1 - tx0) + 2.0 * float(margin_pt))
            new_h = max(40.0, (ty1 - ty0) + 2.0 * float(margin_pt))
            if pg is not root:
                pg.attrib["BoundingBox"] = f"0.00 0.00 {_fmt2(new_w)} {_fmt2(new_h)}"
                pg.attrib["Width"] = _fmt2(new_w)
                pg.attrib["Height"] = _fmt2(new_h)
                pg.attrib["DrawingSpace"] = "pages"
                if "WidthPages" in pg.attrib:
                    pg.attrib["WidthPages"] = "1"
                if "HeightPages" in pg.attrib:
                    pg.attrib["HeightPages"] = "1"
            max_page_w = max(max_page_w, new_w)
            max_page_h = max(max_page_h, new_h)
        if max_page_w > 0.0 and max_page_h > 0.0:
            root.attrib["BoundingBox"] = f"0.00 0.00 {_fmt2(max_page_w)} {_fmt2(max_page_h)}"
            bbox_after = [0.0, 0.0, round(max_page_w, 2), round(max_page_h, 2)]
    else:
        after_rects = [
            rb
            for pg in pages
            if (rb := _element_visual_bbox(pg, eff_label_size, skip_group_own_bbox=True)) is not None
        ]
        after_union = _union_rects(after_rects)
        if after_union is not None:
            bbox_after = [round(v, 2) for v in after_union]

    cdxml_out = _serialize_cdxml(root)
    outputs: Dict[str, str] = {}
    out_path_str: Optional[str] = None

    if output_path is not None:
        dst = Path(output_path)
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(cdxml_out, encoding="utf-8")
        out_path_str = str(dst)
        outputs["cdxml"] = str(dst)

        if write_cdx:
            cdx_dst = cdxml_to_cdx(dst)
            outputs["cdx"] = str(cdx_dst)

        if write_svg or write_png:
            prev = render_preview(dst, emit_svg=write_svg, emit_png=write_png)
            if prev.get("svg"):
                outputs["svg"] = str(prev["svg"])
            if prev.get("png"):
                outputs["png"] = str(prev["png"])

    return NormalizationReport(
        ok=True,
        input_path=str(src),
        output_path=out_path_str,
        removed_frames=removed_frames,
        recolored_texts=recolored_texts,
        font_unified=font_unified,
        scale_factor=round(scale_factor, 6),
        bbox_before=bbox_before,
        bbox_after=bbox_after,
        cdxml_text=cdxml_out,
        outputs=outputs,
    ).to_dict()


__all__ = [
    "NormalizationReport",
    "cdx_bytes_to_cdxml_text",
    "cdx_to_cdxml",
    "cdxml_text_to_cdx_bytes",
    "cdxml_to_cdx",
    "normalize_external_cdxml",
]
