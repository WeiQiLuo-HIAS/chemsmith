"""Universal chemistry rich-text parser, measurement, and academic color palette for ChemSmith Workbench."""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from ..core.label_truth import (
    estimate_char_width,
    right_aligned_left_ink_buffer,
    split_formula_segments,
)
from ..core.rich_text import _UNICODE_GREEK_TO_SYMBOL, symbol_ascii_to_unicode

# Built-in low-saturation academic semantic color palette (Zhang-group / JACS Morandi tones)
PALETTE: Dict[str, str] = {
    "white": "#FFFFFF",
    "bg": "#FFFFFF",
    "black": "#000000",
    "fg": "#000000",
    "ochre": "#B96A00",
    "amber": "#B96A00",
    "blue": "#17497B",
    "slate": "#17497B",
    "red": "#B83227",
    "crimson": "#B83227",
    "green": "#1E6B45",
    "forest": "#1E6B45",
    "purple": "#5B3E8C",
    "violet": "#5B3E8C",
    "gray": "#808080",
    "grey": "#808080",
    "dim": "#808080",
    # Soft highlight tints
    "hl_amber": "#FDE68A",
    "hl_yellow": "#FDE68A",
    "hl_blue": "#BAE6FD",
    "hl_sky": "#BAE6FD",
    "hl_rose": "#FECDD3",
    "hl_red": "#FECDD3",
    "hl_mint": "#BBF7D0",
    "hl_green": "#BBF7D0",
    "hl_lavender": "#DDD6FE",
    "hl_purple": "#DDD6FE",
    "hl_peach": "#FED7AA",
    "hl_orange": "#FED7AA",
}

SOFT_HIGHLIGHT_MAP: Dict[str, str] = {
    "amber": "#FDE68A",
    "ochre": "#FDE68A",
    "yellow": "#FDE68A",
    "blue": "#BAE6FD",
    "slate": "#BAE6FD",
    "sky": "#BAE6FD",
    "red": "#FECDD3",
    "crimson": "#FECDD3",
    "rose": "#FECDD3",
    "green": "#BBF7D0",
    "forest": "#BBF7D0",
    "mint": "#BBF7D0",
    "purple": "#DDD6FE",
    "violet": "#DDD6FE",
    "lavender": "#DDD6FE",
    "peach": "#FED7AA",
    "orange": "#FED7AA",
}

_HEX_RE = re.compile(r"^#([0-9a-fA-F]{3}|[0-9a-fA-F]{6})$")
_ITALIC_SUB_VARS = frozenset({"f", "n", "m", "x", "k"})


def normalize_hex_color(color_spec: Any, default: str = "#000000") -> str:
    """Resolve a palette name or '#RGB'/'#RRGGBB' hex string into uppercase '#RRGGBB'."""
    if color_spec is None:
        return default
    s = str(color_spec).strip()
    if not s:
        return default
    low = s.lower()
    if low in PALETTE:
        return PALETTE[low]
    m = _HEX_RE.match(s)
    if m:
        body = m.group(1)
        if len(body) == 3:
            body = "".join(ch * 2 for ch in body)
        return f"#{body.upper()}"
    return default


def resolve_highlight_hex(color_spec: Any, default: str = "#FDE68A") -> str:
    """Resolve a soft highlight color name or hex into uppercase '#RRGGBB'."""
    if color_spec is None:
        return default
    s = str(color_spec).strip()
    if not s:
        return default
    low = s.lower()
    if low in SOFT_HIGHLIGHT_MAP:
        return SOFT_HIGHLIGHT_MAP[low]
    if low in PALETTE:
        return PALETTE[low]
    return normalize_hex_color(s, default=default)


def hex_to_rgb01(hex_color: str) -> Tuple[float, float, float]:
    hx = normalize_hex_color(hex_color).lstrip("#")
    return (
        int(hx[0:2], 16) / 255.0,
        int(hx[2:4], 16) / 255.0,
        int(hx[4:6], 16) / 255.0,
    )


class ColorTable:
    """Dynamic CDXML <colortable> registry (index 2 = #FFFFFF bg, index 3 = #000000 fg, 4+ custom)."""

    def __init__(self) -> None:
        self._hex_list: List[str] = ["#FFFFFF", "#000000"]
        self._hex_to_idx: Dict[str, int] = {"#FFFFFF": 2, "#000000": 3}

    def register(self, color_spec: Union[str, int, None]) -> int:
        if isinstance(color_spec, int):
            return color_spec
        hx = normalize_hex_color(color_spec, default="#000000")
        idx = self._hex_to_idx.get(hx)
        if idx is not None:
            return idx
        idx = 2 + len(self._hex_list)
        self._hex_list.append(hx)
        self._hex_to_idx[hx] = idx
        return idx

    def hex_for_index(self, idx: int) -> str:
        pos = int(idx) - 2
        if 0 <= pos < len(self._hex_list):
            return self._hex_list[pos]
        return "#000000"

    def to_xml_element(self) -> ET.Element:
        ct = ET.Element("colortable")
        for hx in self._hex_list:
            r, g, b = hex_to_rgb01(hx)
            ET.SubElement(ct, "color", {"r": f"{r:.4f}", "g": f"{g:.4f}", "b": f"{b:.4f}"})
        return ct


_FONT_ALIASES: Dict[str, str] = {
    "微软雅黑": "Microsoft YaHei",
    "yahei": "Microsoft YaHei",
    "msyh": "Microsoft YaHei",
    "microsoft yahei": "Microsoft YaHei",
    "黑体": "SimHei",
    "simhei": "SimHei",
    "宋体": "SimSun",
    "simsun": "SimSun",
    "楷体": "KaiTi",
    "kaiti": "KaiTi",
    "仿宋": "FangSong",
    "fangsong": "FangSong",
    "思源黑体": "Noto Sans SC",
    "noto sans sc": "Noto Sans SC",
    "noto sans cjk": "Noto Sans CJK SC",
    "pingfang": "PingFang SC",
    "pingfang sc": "PingFang SC",
    "苹方": "PingFang SC",
    "arial": "Arial",
    "helvetica": "Helvetica",
    "times": "Times New Roman",
    "times new roman": "Times New Roman",
    "cambria": "Cambria",
    "calibri": "Calibri",
    "segoe ui": "Segoe UI",
    "consolas": "Consolas",
    "courier": "Courier New",
    "courier new": "Courier New",
    "symbol": "Symbol",
}

_CJK_FONT_KEYWORDS: Tuple[str, ...] = (
    "yahei",
    "msyh",
    "simhei",
    "simsun",
    "kaiti",
    "fangsong",
    "pingfang",
    "noto sans sc",
    "noto sans cjk",
    "noto serif cjk",
    "source han",
    "wqy",
    "heiti",
    "songti",
    "stsong",
    "stheiti",
    "stkaiti",
    "dengxian",
    "等线",
    "雅黑",
    "黑体",
    "宋体",
    "楷体",
    "仿宋",
    "思源",
    "苹方",
)


def has_cjk(text: str) -> bool:
    """Return True if ``text`` contains any CJK ideograph or full-width CJK punctuation."""
    for ch in str(text or ""):
        o = ord(ch)
        if (0x3000 <= o <= 0x9FFF) or (0xF900 <= o <= 0xFAFF) or (0xFF00 <= o <= 0xFFEF):
            return True
    return False


def normalize_font_name(font_name: Optional[str]) -> Optional[str]:
    """Normalize a user-supplied font name or Chinese alias to a canonical CDXML/OS font family."""
    if font_name is None:
        return None
    raw = str(font_name).strip()
    if not raw:
        return None
    return _FONT_ALIASES.get(raw.lower(), raw)


def is_cjk_font_name(font_name: Optional[str]) -> bool:
    """Return True if ``font_name`` denotes a CJK font family requiring GB2312 charset in CDXML."""
    norm = normalize_font_name(font_name)
    if not norm:
        return False
    low = norm.lower()
    return any(kw in low for kw in _CJK_FONT_KEYWORDS) or has_cjk(norm)


class FontTable:
    """Dynamic CDXML <fonttable> registry (id=3 Arial iso-8859-1, id=7 Symbol x-mac-roman, 8+ custom/GB2312)."""

    def __init__(
        self,
        *,
        default_label_font: str = "Arial",
        default_cjk_font: str = "Microsoft YaHei",
    ) -> None:
        self._default_label_font = normalize_font_name(default_label_font) or "Arial"
        self._default_cjk_font = normalize_font_name(default_cjk_font) or "Microsoft YaHei"
        self._entries: List[Tuple[int, str, str]] = [
            (3, "iso-8859-1", self._default_label_font),
            (7, "x-mac-roman", "Symbol"),
        ]
        self._name_to_id: Dict[str, int] = {
            self._default_label_font.lower(): 3,
            "symbol": 7,
        }
        self._next_id = 8

    @property
    def default_cjk_font(self) -> str:
        return self._default_cjk_font

    def register(self, font_name: Optional[str], *, charset: Optional[str] = None) -> int:
        norm = normalize_font_name(font_name)
        if not norm:
            return 3
        key = norm.lower()
        if key in self._name_to_id:
            return self._name_to_id[key]
        cs = charset or ("GB2312" if is_cjk_font_name(norm) else "iso-8859-1")
        fid = self._next_id
        self._next_id += 1
        self._entries.append((fid, cs, norm))
        self._name_to_id[key] = fid
        return fid

    def resolve_for_span(self, sp: "RichSpan", *, line_has_cjk: bool = False) -> int:
        if sp.is_symbol:
            return 7
        if sp.font_family:
            return self.register(sp.font_family)
        if line_has_cjk or has_cjk(sp.text):
            return self.register(self._default_cjk_font, charset="GB2312")
        return 3

    def to_xml_element(self) -> ET.Element:
        ft = ET.Element("fonttable")
        for fid, cs, name in self._entries:
            ET.SubElement(ft, "font", {"id": str(fid), "charset": cs, "name": name})
        return ft


@dataclass(frozen=True)
class RichSpan:
    """Single formatted text run in ChemSmith Workbench."""

    text: str
    color: str = "#000000"
    bold: bool = False
    italic: bool = False
    underline: bool = False
    script: str = "normal"  # "normal" | "sub" | "super"
    is_symbol: bool = False
    size: Optional[float] = None
    font_family: Optional[str] = None

    @property
    def face(self) -> int:
        fc = (1 if self.bold else 0) | (2 if self.italic else 0) | (4 if self.underline else 0)
        if self.script == "sub":
            fc |= 32
        elif self.script == "super":
            fc |= 64
        return fc

    def with_color(self, color: str) -> "RichSpan":
        return RichSpan(
            text=self.text,
            color=normalize_hex_color(color),
            bold=self.bold,
            italic=self.italic,
            underline=self.underline,
            script=self.script,
            is_symbol=self.is_symbol,
            size=self.size,
            font_family=self.font_family,
        )

    def with_size(self, size: Optional[float]) -> "RichSpan":
        return RichSpan(
            text=self.text,
            color=self.color,
            bold=self.bold,
            italic=self.italic,
            underline=self.underline,
            script=self.script,
            is_symbol=self.is_symbol,
            size=float(size) if size is not None else None,
            font_family=self.font_family,
        )

    def with_font(self, font_family: Optional[str]) -> "RichSpan":
        return RichSpan(
            text=self.text,
            color=self.color,
            bold=self.bold,
            italic=self.italic,
            underline=self.underline,
            script=self.script,
            is_symbol=self.is_symbol,
            size=self.size,
            font_family=normalize_font_name(font_family),
        )

    def to_dict(self) -> Dict[str, Any]:
        d: Dict[str, Any] = {
            "text": self.text,
            "color": self.color,
        }
        if self.bold:
            d["bold"] = True
        if self.italic:
            d["italic"] = True
        if self.underline:
            d["underline"] = True
        if self.script != "normal":
            d["script"] = self.script
        if self.is_symbol:
            d["is_symbol"] = True
        if self.size is not None:
            d["size"] = float(self.size)
        if self.font_family:
            d["font_family"] = str(self.font_family)
        return d

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "RichSpan":
        return cls(
            text=str(data.get("text", "")),
            color=normalize_hex_color(str(data.get("color", "#000000"))),
            bold=bool(data.get("bold", False)),
            italic=bool(data.get("italic", False)),
            underline=bool(data.get("underline", False)),
            script=str(data.get("script", "normal")),
            is_symbol=bool(data.get("is_symbol", False)),
            size=float(data["size"]) if data.get("size") is not None else None,
            font_family=normalize_font_name(data.get("font_family")),
        )


def _find_matching_brace(s: str, open_idx: int) -> int:
    depth = 0
    for i in range(open_idx, len(s)):
        if s[i] == "{":
            depth += 1
        elif s[i] == "}":
            depth -= 1
            if depth == 0:
                return i
    return -1


def _is_color_tag(tag: str) -> bool:
    t = tag.strip()
    if not t:
        return False
    return (t.lower() in PALETTE) or bool(_HEX_RE.match(t))


_UNICODE_SUBSCRIPT_MAP: Dict[str, str] = {
    "\u2080": "0", "\u2081": "1", "\u2082": "2", "\u2083": "3", "\u2084": "4",
    "\u2085": "5", "\u2086": "6", "\u2087": "7", "\u2088": "8", "\u2089": "9",
    "\u208a": "+", "\u208b": "\u2013", "\u208c": "=", "\u208d": "(", "\u208e": ")",
    "\u2090": "a", "\u2091": "e", "\u2092": "o", "\u2093": "x", "\u2095": "h",
    "\u2096": "k", "\u2097": "l", "\u2098": "m", "\u2099": "n", "\u209a": "p",
    "\u209b": "s", "\u209c": "t", "\u1d62": "i", "\u1d63": "r", "\u1d64": "u",
    "\u1d65": "v", "\u2c7c": "j",
}

_UNICODE_SUPERSCRIPT_MAP: Dict[str, str] = {
    "\u2070": "0", "\u00b9": "1", "\u00b2": "2", "\u00b3": "3", "\u2074": "4",
    "\u2075": "5", "\u2076": "6", "\u2077": "7", "\u2078": "8", "\u2079": "9",
    "\u207a": "+", "\u207b": "\u2013", "\u207c": "=", "\u207d": "(", "\u207e": ")",
    "\u1d43": "a", "\u1d47": "b", "\u1d9c": "c", "\u1d48": "d", "\u1d49": "e",
    "\u1da0": "f", "\u1d4d": "g", "\u02b0": "h", "\u2071": "i", "\u02b2": "j",
    "\u1d4f": "k", "\u02e1": "l", "\u1d50": "m", "\u207f": "n", "\u1d52": "o",
    "\u1d56": "p", "\u02b3": "r", "\u02e2": "s", "\u1d57": "t", "\u1d58": "u",
    "\u1d5b": "v", "\u02b7": "w", "\u02e3": "x", "\u02b8": "y", "\u1dbb": "z",
}


def _emit_greek_and_dots(
    text: str,
    *,
    color: str,
    bold: bool,
    italic: bool,
    script: str,
    size: Optional[float],
    out: List[RichSpan],
) -> None:
    """Split Unicode Greek into Symbol-font runs, normalize Unicode sub/superscripts, and bolden radical dots '•'."""
    if not text:
        return
    buf: List[str] = []
    cur_key: Optional[Tuple[str, str]] = None  # (mode, effective_script)

    def flush() -> None:
        if not buf or cur_key is None:
            return
        mode, eff_scr = cur_key
        chunk = "".join(buf)
        buf.clear()
        if mode == "sym":
            out.append(
                RichSpan(
                    text=chunk,
                    color=color,
                    bold=bold,
                    italic=italic,
                    script=eff_scr,
                    is_symbol=True,
                    size=size,
                )
            )
        elif mode == "dot":
            out.append(
                RichSpan(
                    text=chunk,
                    color=color,
                    bold=True,
                    italic=False,
                    script=eff_scr,
                    is_symbol=False,
                    size=size,
                )
            )
        else:
            out.append(
                RichSpan(
                    text=chunk,
                    color=color,
                    bold=bold,
                    italic=italic,
                    script=eff_scr,
                    is_symbol=False,
                    size=size,
                )
            )

    for ch in text:
        mapped = _UNICODE_GREEK_TO_SYMBOL.get(ch)
        if mapped is not None:
            key = ("sym", script)
            ch_out = mapped
        elif ch == "\u2022":
            key = ("dot", script)
            ch_out = ch
        elif ch in _UNICODE_SUBSCRIPT_MAP:
            key = ("plain", "sub")
            ch_out = _UNICODE_SUBSCRIPT_MAP[ch]
        elif ch in _UNICODE_SUPERSCRIPT_MAP:
            key = ("plain", "super")
            ch_out = _UNICODE_SUPERSCRIPT_MAP[ch]
        else:
            key = ("plain", script)
            ch_out = ch
        if cur_key is not None and key != cur_key:
            flush()
        cur_key = key
        buf.append(ch_out)
    flush()


def _emit_plain_chunk(
    chunk: str,
    *,
    color: str,
    bold: bool,
    italic: bool,
    script: str,
    size: Optional[float],
    auto_chem: bool,
    out: List[RichSpan],
) -> None:
    if not chunk:
        return
    if script != "normal":
        _emit_greek_and_dots(chunk, color=color, bold=bold, italic=italic, script=script, size=size, out=out)
        return

    if auto_chem:
        for f_chunk, f_scr in split_formula_segments(chunk):
            var_it = (f_scr == "sub") and (f_chunk.strip() in _ITALIC_SUB_VARS)
            if f_scr == "super" and f_chunk in ("-", "\u2212"):
                f_chunk = "\u2013"
            _emit_greek_and_dots(
                f_chunk,
                color=color,
                bold=bold,
                italic=italic or var_it,
                script=f_scr,
                size=size,
                out=out,
            )
    else:
        _emit_greek_and_dots(chunk, color=color, bold=bold, italic=italic, script="normal", size=size, out=out)


def _merge_spans(spans: Sequence[RichSpan]) -> List[RichSpan]:
    merged: List[RichSpan] = []
    for sp in spans:
        if not sp.text:
            continue
        if (
            merged
            and merged[-1].color == sp.color
            and merged[-1].bold == sp.bold
            and merged[-1].italic == sp.italic
            and merged[-1].script == sp.script
            and merged[-1].is_symbol == sp.is_symbol
            and merged[-1].size == sp.size
            and merged[-1].font_family == sp.font_family
        ):
            merged[-1] = RichSpan(
                text=merged[-1].text + sp.text,
                color=sp.color,
                bold=sp.bold,
                italic=sp.italic,
                script=sp.script,
                is_symbol=sp.is_symbol,
                size=sp.size,
                font_family=sp.font_family,
            )
        else:
            merged.append(sp)
    return merged


def parse_workbench_text(
    text: str,
    *,
    default_color: str = "black",
    default_bold: bool = False,
    default_italic: bool = False,
    default_size: Optional[float] = None,
    default_font: Optional[str] = None,
    auto_chem: bool = False,
    literal: bool = False,
) -> List[RichSpan]:
    """Parse universal Workbench chemistry rich-text markup into RichSpan runs.

    Supported markup:
      - Color spans: ``{ochre:R•}``, ``{blue:+ Nu–H}``, ``{#17497B:ORPC}``, ``{color:blue|text}``
      - Bold / Italic: ``**Path A:**``, ``*or*``, ``*fac*-Ir(ppy)_3``, ``*(Z)*-selective``, ``(OPG)_*n*``
      - Subscripts: ``H_2O``, ``CF_3``, ``CH_2Cl_2``, ``Na_2HPO_4``, ``R_fSO_2Na``, ``(OPG)_n``, ``_(n)``, ``_*n*``, ``_{...}``
      - Superscripts: ``R^1``, ``e^-``, ``H^+``, ``Pt(+)``, ``C(-)``, ``^{2+}``
      - Auto-formula mode (``auto_chem=True``): ``CF3``, ``CCl3``, ``(OPG)n``, ``Rf``, ``R^1``
      - Literal mode (``literal=True``): preserve exact text verbatim (code snippets, IDs with underscores)
      - Multi-line via ``\\n``
    """
    raw = str(text or "")
    if not raw:
        return []

    base_col = normalize_hex_color(default_color, default="#000000")
    norm_font = normalize_font_name(default_font)
    if literal:
        lit_out: List[RichSpan] = []
        parts = raw.split("\n")
        for idx_l, part in enumerate(parts):
            if part:
                lit_out.append(
                    RichSpan(
                        text=part,
                        color=base_col,
                        bold=default_bold,
                        italic=default_italic,
                        script="normal",
                        is_symbol=False,
                        size=default_size,
                        font_family=norm_font,
                    )
                )
            if idx_l + 1 < len(parts):
                lit_out.append(
                    RichSpan(
                        text="\n",
                        color=base_col,
                        bold=default_bold,
                        italic=default_italic,
                        script="normal",
                        is_symbol=False,
                        size=default_size,
                        font_family=norm_font,
                    )
                )
        return lit_out

    out: List[RichSpan] = []

    def walk(s: str, col: str, bold: bool, italic: bool, script: str) -> None:
        i = 0
        n = len(s)
        plain: List[str] = []

        def flush_plain() -> None:
            if plain:
                _emit_plain_chunk(
                    "".join(plain),
                    color=col,
                    bold=bold,
                    italic=italic,
                    script=script,
                    size=default_size,
                    auto_chem=auto_chem,
                    out=out,
                )
                plain.clear()

        while i < n:
            ch = s[i]

            # 1. Explicit newline boundary
            if ch == "\n":
                flush_plain()
                out.append(RichSpan(text="\n", color=col, bold=bold, italic=italic, script="normal", size=default_size))
                i += 1
                continue

            # 2. Inline color span: {ochre:...} / {#17497B:...} / {color:blue|...}
            if ch == "{":
                end = _find_matching_brace(s, i)
                if end != -1:
                    inner = s[i + 1 : end]
                    if inner.startswith("color:") and "|" in inner:
                        cname, body = inner[6:].split("|", 1)
                        flush_plain()
                        walk(body, normalize_hex_color(cname.strip(), default=col), bold, italic, script)
                        i = end + 1
                        continue
                    if ":" in inner:
                        tag, body = inner.split(":", 1)
                        if _is_color_tag(tag):
                            flush_plain()
                            walk(body, normalize_hex_color(tag.strip(), default=col), bold, italic, script)
                            i = end + 1
                            continue

            # 3. Bold **...**
            if s.startswith("**", i):
                end = s.find("**", i + 2)
                if end != -1 and end > i + 2:
                    flush_plain()
                    walk(s[i + 2 : end], col, True, italic, script)
                    i = end + 2
                    continue

            # 4. Italic *...* (allowed after punctuation/start, OR inline chemical physical-quantity italics like p*K*_{a})
            if ch == "*" and not (i > 0 and s[i - 1].isdigit()):
                end = s.find("*", i + 1)
                if end != -1 and end > i + 1 and s[i + 1] != " " and s[end - 1] != " ":
                    inner_it = s[i + 1 : end]
                    if i == 0 or not s[i - 1].isalnum() or inner_it.isalpha():
                        flush_plain()
                        walk(inner_it, col, bold, True, script)
                        i = end + 1
                        continue

            # 5. Subscript _...
            if ch == "_" and i + 1 < n:
                nxt = s[i + 1]
                # 5a. _{...}
                if nxt == "{":
                    end = _find_matching_brace(s, i + 1)
                    if end != -1:
                        flush_plain()
                        walk(s[i + 2 : end], col, bold, italic, "sub")
                        i = end + 1
                        continue
                # 5b. _*x* -> italic subscript
                if nxt == "*":
                    end = s.find("*", i + 2)
                    if end != -1 and end > i + 2:
                        flush_plain()
                        walk(s[i + 2 : end], col, bold, True, "sub")
                        i = end + 1
                        continue
                # 5c. _(n) -> italic variable subscript (or braced parenthetical var)
                if nxt == "(":
                    end = s.find(")", i + 2)
                    if end != -1 and 1 <= (end - (i + 2)) <= 4:
                        sub_body = s[i + 2 : end]
                        flush_plain()
                        is_var = sub_body.isalpha()
                        walk(sub_body, col, bold, italic or is_var, "sub")
                        i = end + 1
                        continue
                # 5d. _<digits> -> upright numeric subscript
                if nxt.isdigit():
                    j = i + 1
                    while j < n and s[j].isdigit():
                        j += 1
                    flush_plain()
                    _emit_greek_and_dots(s[i + 1 : j], color=col, bold=bold, italic=italic, script="sub", size=default_size, out=out)
                    i = j
                    continue
                # 5e. _f / _n / _m / _x / _k (single variable not followed by lowercase letter)
                if nxt in _ITALIC_SUB_VARS and (i + 2 >= n or not s[i + 2].islower()):
                    flush_plain()
                    _emit_greek_and_dots(nxt, color=col, bold=bold, italic=True, script="sub", size=default_size, out=out)
                    i += 2
                    continue

            # 6. Superscript ^...
            if ch == "^" and i + 1 < n:
                nxt = s[i + 1]
                # 6a. ^{...}
                if nxt == "{":
                    end = _find_matching_brace(s, i + 1)
                    if end != -1:
                        body_sup = s[i + 2 : end]
                        if body_sup in ("-", "\u2212"):
                            body_sup = "\u2013"
                        elif len(body_sup) >= 2 and body_sup[:-1].isdigit() and body_sup[-1] in ("-", "\u2212"):
                            body_sup = body_sup[:-1] + "\u2013"
                        flush_plain()
                        walk(body_sup, col, bold, italic, "super")
                        i = end + 1
                        continue
                # 6a2. ^(+)/^(-)/^(–) explicit parenthesized superscript
                if nxt == "(":
                    end = s.find(")", i + 2)
                    if end != -1 and 1 <= (end - (i + 2)) <= 4:
                        body_p = s[i + 1 : end + 1].replace("-", "\u2013").replace("\u2212", "\u2013")
                        flush_plain()
                        walk(body_p, col, bold, italic, "super")
                        i = end + 1
                        continue
                # 6b. ^<digits>[+-–] or ^<digits>
                if nxt.isdigit():
                    j = i + 1
                    while j < n and s[j].isdigit():
                        j += 1
                    if j < n and s[j] in ("+", "-", "\u2212", "\u2013"):
                        sup_txt = s[i + 1 : j] + ("\u2013" if s[j] in ("-", "\u2212") else s[j])
                        j += 1
                    else:
                        sup_txt = s[i + 1 : j]
                    flush_plain()
                    _emit_greek_and_dots(sup_txt, color=col, bold=bold, italic=italic, script="super", size=default_size, out=out)
                    i = j
                    continue
                # 6b2. Roman oxidation states after ^ (e.g. Fe^III, Pd^II, Mn^IV)
                m_rom_sup = re.match(r"^(VIII|VII|III|VI|IV|II)\b", s[i + 1 :])
                if m_rom_sup:
                    rom_txt = m_rom_sup.group(1)
                    flush_plain()
                    _emit_greek_and_dots(rom_txt, color=col, bold=bold, italic=italic, script="super", size=default_size, out=out)
                    i += 1 + len(rom_txt)
                    continue
                # 6c. ^+ / ^- / ^– / ^‡ / ^† / ^* / ^<single_letter>
                if nxt in ("+", "-", "\u2212", "\u2013", "\u2021", "\u2020", "*") or nxt.isalpha():
                    sup_ch = "\u2013" if nxt in ("-", "\u2212") else nxt
                    flush_plain()
                    _emit_greek_and_dots(sup_ch, color=col, bold=bold, italic=italic, script="super", size=default_size, out=out)
                    i += 2
                    continue

            plain.append(ch)
            i += 1

        flush_plain()

    walk(raw, base_col, default_bold, default_italic, "normal")
    if norm_font:
        out = [sp if sp.is_symbol else sp.with_font(norm_font) for sp in out]
    return _merge_spans(out)


def split_rich_lines(spans: Sequence[RichSpan]) -> List[List[RichSpan]]:
    """Split a flat RichSpan list into per-line RichSpan lists on '\\n'."""
    lines: List[List[RichSpan]] = [[]]
    for sp in spans:
        parts = sp.text.split("\n")
        for idx, part in enumerate(parts):
            if idx > 0:
                lines.append([])
            if part:
                lines[-1].append(
                    RichSpan(
                        text=part,
                        color=sp.color,
                        bold=sp.bold,
                        italic=sp.italic,
                        script=sp.script,
                        is_symbol=sp.is_symbol,
                        size=sp.size,
                        font_family=sp.font_family,
                    )
                )
    return lines


def measure_rich_lines(
    lines: Sequence[Sequence[RichSpan]],
    default_size: float = 11.5,
    line_height_ratio: float = 1.28,
) -> Tuple[float, float, List[float]]:
    """Measure (max_width_pt, total_height_pt, per_line_widths) matching Arial / VectorDoc metrics."""
    if not lines:
        return (0.0, 0.0, [])
    line_ws: List[float] = []
    max_sz = float(default_size)
    for ln in lines:
        w = 0.0
        for sp in ln:
            sz = float(sp.size if sp.size is not None else default_size)
            max_sz = max(max_sz, sz)
            eff_sz = sz * (0.72 if sp.script in ("sub", "super") else 1.0)
            bold_mul = 1.12 if sp.bold else 1.0
            txt_m = symbol_ascii_to_unicode(sp.text) if sp.is_symbol else sp.text
            for ch in txt_m:
                w += estimate_char_width(ch, eff_sz) * bold_mul
        line_ws.append(w)
    max_w = max(line_ws, default=0.0)
    n_lines = max(1, len(lines))
    total_h = 0.86 * max_sz + (n_lines - 1) * line_height_ratio * max_sz
    return (max_w, total_h, line_ws)


def measure_rich_spans(
    spans: Sequence[RichSpan],
    default_size: float = 11.5,
    line_height_ratio: float = 1.28,
) -> Tuple[float, float]:
    """Return (width_pt, height_pt) for a RichSpan sequence (multi-line aware)."""
    lines = split_rich_lines(spans)
    w, h, _ = measure_rich_lines(lines, default_size=default_size, line_height_ratio=line_height_ratio)
    return (w, h)


def measure_rich_bbox(
    spans: Sequence[RichSpan],
    x: float,
    y: float,
    *,
    just: str = "Center",
    default_size: float = 11.5,
    line_height_ratio: float = 1.28,
) -> Tuple[float, float, float, float]:
    """Compute tight visual ink bbox (x0, y0, x1, y1) for a <t> element anchored at baseline (x, y)."""
    lines = split_rich_lines(spans)
    w, _, line_ws = measure_rich_lines(lines, default_size=default_size, line_height_ratio=line_height_ratio)
    max_sz = max((float(sp.size) for ln in lines for sp in ln if sp.size is not None), default=float(default_size))
    al = str(just or "Center").strip().lower()
    if al == "right":
        right_ext = max(
            (
                w_ln + right_aligned_left_ink_buffer(ln, max_sz)
                for w_ln, ln in zip(line_ws, lines)
            ),
            default=w,
        )
        x0, x1 = x - max(w, right_ext), x
    elif al == "center":
        x0, x1 = x - 0.5 * w, x + 0.5 * w
    else:
        x0, x1 = x, x + w

    first_ln = lines[0] if lines else ()
    last_ln = lines[-1] if lines else ()
    has_asc = any(sp.script == "super" or any(c in "()[]{}" for c in sp.text) for sp in first_ln)
    has_desc = any(sp.script == "sub" or any(c in "()[]{}gjpqy," for c in sp.text) for sp in last_ln)
    y0 = y - (0.80 if has_asc else 0.74) * max_sz
    last_base = y + max(0, len(lines) - 1) * line_height_ratio * max_sz
    y1 = last_base + (0.24 if has_desc else 0.08) * max_sz
    return (x0, y0, x1, y1)


def spans_to_s_elements(
    parent_t: ET.Element,
    spans: Sequence[RichSpan],
    color_table: ColorTable,
    *,
    default_size: float = 11.5,
    label_font_id: int = 3,
    symbol_font_id: int = 7,
    font_table: Optional[FontTable] = None,
) -> None:
    """Append CDXML <s> child elements to a <t> element from RichSpan runs."""
    block_has_cjk = any(has_cjk(sp.text) for sp in spans if not sp.is_symbol)
    for sp in spans:
        if not sp.text:
            continue
        sz = float(sp.size if sp.size is not None else default_size)
        cidx = color_table.register(sp.color)
        if font_table is not None:
            fid = font_table.resolve_for_span(sp, line_has_cjk=block_has_cjk)
        else:
            fid = symbol_font_id if sp.is_symbol else label_font_id
        attrs: Dict[str, str] = {
            "font": str(fid),
            "size": f"{sz:.1f}",
            "color": str(cidx),
        }
        fc = sp.face
        if fc:
            attrs["face"] = str(fc)
        else:
            attrs["face"] = "0"
        s_el = ET.SubElement(parent_t, "s", attrs)
        s_el.text = sp.text


__all__ = [
    "PALETTE",
    "SOFT_HIGHLIGHT_MAP",
    "ColorTable",
    "FontTable",
    "RichSpan",
    "has_cjk",
    "is_cjk_font_name",
    "normalize_font_name",
    "normalize_hex_color",
    "resolve_highlight_hex",
    "hex_to_rgb01",
    "parse_workbench_text",
    "split_rich_lines",
    "measure_rich_lines",
    "measure_rich_spans",
    "measure_rich_bbox",
    "spans_to_s_elements",
]
