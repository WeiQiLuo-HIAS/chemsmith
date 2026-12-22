"""Local-First Lab Reagent Inventory Engine (X-MOL / Excel / CSV -> SQLite Low-Context Index).

Designed specifically so AI Agents can design reactions, verify in-stock lab reagents, and pull exact
CAS numbers and cabinet/fridge locations WITHOUT ever stuffing a 3,000-row Excel file into LLM context.

Zero-heavy-dependency parsing (100% offline, self-contained in PyInstaller builds):
- Native pure-Python OLE2 Compound File + Excel 97-2003 BIFF8 (`.xls`, the exact format exported by X-MOL)
- Native pure-stdlib OOXML (`.xlsx` via `zipfile` + `xml.etree.ElementTree`)
- HTML-table `.xls` fallback + `.csv` / `.tsv` (UTF-8-sig / UTF-8 / GB18030 auto-detection)
"""

from __future__ import annotations

import csv
import datetime as _dt
import html
import io
import math
import os
import re
import sqlite3
import struct
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union

__all__ = [
    "COMMON_REAGENT_ALIASES",
    "inventory_db_path",
    "import_inventory",
    "inventory_status",
    "search_inventory",
    "check_reagents",
    "check_canvas_inventory",
    "clear_inventory",
]

# ---------------------------------------------------------------------------
# 1. Common Organic / Catalysis / Photocatalysis / Fluorination Reagent Map
#    canonical_key -> (display_name, cas, extra_synonyms)
# ---------------------------------------------------------------------------

_COMMON_REAGENTS_RAW: Tuple[Tuple[str, str, Tuple[str, ...]], ...] = (
    # Palladium / Nickel / Copper / Iron / Gold / Silver / Ruthenium / Iridium Catalysts
    ("Pd(PPh3)4", "14221-01-3", ("tetrakis(triphenylphosphine)palladium", "四(三苯基膦)钯", "pdpph34")),
    ("Pd(OAc)2", "3375-31-3", ("palladium(ii) acetate", "醋酸钯", "乙酸钯", "pdoac2")),
    ("Pd2(dba)3", "51364-51-3", ("tris(dibenzylideneacetone)dipalladium", "三(二亚苄基丙酮)二钯", "pd2dba3")),
    ("Pd(dppf)Cl2", "72287-26-4", ("pddppfcl2", "1,1'-双(二苯基膦)二茂铁二氯化钯")),
    ("PdCl2(PPh3)2", "13965-03-2", ("pd(pph3)2cl2", "双(三苯基膦)二氯化钯")),
    ("PdCl2", "7647-10-1", ("palladium chloride", "氯化钯")),
    ("Pd/C", "7440-05-3", ("palladium on carbon", "钯碳")),
    ("CuI", "7681-65-4", ("copper(i) iodide", "碘化亚铜")),
    ("CuBr", "7787-70-4", ("copper(i) bromide", "溴化亚铜")),
    ("CuCl", "7758-89-6", ("copper(i) chloride", "氯化亚铜")),
    ("Cu(OAc)2", "142-71-2", ("copper(ii) acetate", "醋酸铜", "乙酸铜")),
    ("Cu(OTf)2", "34946-82-2", ("copper(ii) trifluoromethanesulfonate", "三氟甲磺酸铜")),
    ("AgOTf", "2923-28-6", ("silver trifluoromethanesulfonate", "三氟甲磺酸银")),
    ("Ag2CO3", "534-16-7", ("silver carbonate", "碳酸银")),
    ("AgBF4", "14104-20-2", ("silver tetrafluoroborate", "四氟硼酸银")),
    ("AgNO3", "7761-88-8", ("silver nitrate", "硝酸银")),
    ("NiCl2", "7718-54-9", ("nickel(ii) chloride", "氯化镍")),
    ("NiCl2(dme)", "29046-78-4", ("nicl2·dme", "nicl2.dme", "氯化镍乙二醇二甲醚")),
    ("NiBr2(dme)", "28923-39-9", ("nibr2·dme", "溴化镍乙二醇二甲醚")),
    ("Ni(cod)2", "1295-35-8", ("bis(1,5-cyclooctadiene)nickel", "双(1,5-环辛二烯)镍")),
    ("FeCl3", "7705-08-0", ("iron(iii) chloride", "三氯化铁")),
    ("Fe(OTf)3", "63295-48-7", ("iron(iii) triflate", "三氟甲磺酸铁")),
    ("Fe(acac)3", "14024-18-1", ("乙酰丙酮铁",)),
    ("PPh3AuCl", "14243-64-2", ("aucl(pph3)", "三苯基膦氯化金")),
    # Photocatalysts
    ("fac-Ir(ppy)3", "94928-86-6", ("ir(ppy)3", "irppy3", "fac-ir(ppy)3", "三(2-苯基吡啶)合铱")),
    ("[Ir(dF(CF3)ppy)2(dtbbpy)]PF6", "870987-63-6", ("ir[df(cf3)ppy]2(dtbbpy)pf6", "ir(df(cf3)ppy)2(dtbbpy)pf6")),
    ("4CzIPN", "1416881-52-1", ("2,4,5,6-四(9-咔唑基)-间苯二腈",)),
    ("Eosin Y", "17372-87-1", ("eosin y disodium", "eosin y (2na)", "伊红y", "曙红y")),
    ("Eosin Y (free acid)", "15086-94-9", ("eosin y acid",)),
    ("Ru(bpy)3Cl2", "14323-06-9", ("ru(bpy)3cl2·6h2o", "三(联吡啶)氯化钌")),
    ("Ru(bpy)3(PF6)2", "60804-74-2", ("三(2,2'-联吡啶)二六氟磷酸钌",)),
    ("Acr+-Mes", "674783-97-2", ("mes-acr+", "9-均三甲苯基-10-甲基吖啶高氯酸盐")),
    # Ligands
    ("PPh3", "603-35-0", ("triphenylphosphine", "三苯基膦")),
    ("XPhos", "564483-18-7", ("2-二环己基膦-2',4',6'-三异丙基联苯",)),
    ("SPhos", "657408-07-6", ("2-二环己基膦-2',6'-二甲氧基联苯",)),
    ("RuPhos", "787618-22-8", ("2-二环己基膦-2',6'-二异丙氧基联苯",)),
    ("BrettPhos", "1070663-78-3", ()),
    ("BINAP", "98327-87-8", ("2,2'-双(二苯膦基)-1,1'-联萘",)),
    ("Xantphos", "161265-03-8", ("4,5-双二苯基膦-9,9-二甲基氧杂蒽",)),
    ("dppf", "12150-46-8", ("1,1'-双(二苯基膦)二茂铁",)),
    ("2,2'-bpy", "366-18-7", ("bpy", "2,2'-联吡啶")),
    ("dtbbpy", "72914-19-3", ("4,4'-二叔丁基-2,2'-联吡啶",)),
    ("1,10-phen", "66-71-7", ("phen", "1,10-菲啰啉", "邻菲啰啉")),
    # Bases & Inorganic Salts
    ("K2CO3", "584-08-7", ("potassium carbonate", "碳酸钾")),
    ("Cs2CO3", "534-17-8", ("cesium carbonate", "碳酸铯")),
    ("Na2CO3", "497-19-8", ("sodium carbonate", "碳酸钠")),
    ("NaHCO3", "144-55-8", ("sodium bicarbonate", "碳酸氢钠")),
    ("KHCO3", "298-14-6", ("potassium bicarbonate", "碳酸氢钾")),
    ("K3PO4", "7778-53-2", ("potassium phosphate", "磷酸钾")),
    ("K2HPO4", "7758-11-4", ("磷酸氢二钾",)),
    ("Na2S2O3", "7772-98-7", ("sodium thiosulfate", "硫代硫酸钠")),
    ("Na2SO4", "7757-82-6", ("sodium sulfate", "无水硫酸钠", "硫酸钠")),
    ("MgSO4", "7487-88-9", ("magnesium sulfate", "无水硫酸镁", "硫酸镁")),
    ("KOtBu", "865-47-4", ("t-buok", "tbuok", "叔丁醇钾")),
    ("NaOtBu", "865-48-5", ("t-buona", "叔丁醇钠")),
    ("NaOMe", "124-41-4", ("meona", "甲醇钠")),
    ("KOH", "1310-58-3", ("potassium hydroxide", "氢氧化钾")),
    ("NaOH", "1310-73-2", ("sodium hydroxide", "氢氧化钠")),
    ("LiOH", "1310-65-2", ("lithium hydroxide", "氢氧化锂")),
    ("NaH", "7646-69-7", ("sodium hydride", "氢化钠")),
    ("Et3N", "121-44-8", ("tea", "triethylamine", "三乙胺")),
    ("DIPEA", "7087-68-5", ("diea", "hunig", "n,n-二异丙基乙胺")),
    ("DBU", "6674-22-2", ("1,8-二氮杂二环十一碳-7-烯",)),
    ("DABCO", "280-57-9", ("三乙烯二胺",)),
    ("Pyridine", "110-86-1", ("py", "吡啶")),
    ("DMAP", "1122-58-3", ("4-二甲氨基吡啶",)),
    ("2,6-Lutidine", "108-48-5", ("lutidine", "2,6-二甲基吡啶")),
    ("Imidazole", "288-32-4", ("咪唑",)),
    ("n-BuLi", "109-72-8", ("buli", "正丁基锂")),
    ("LiHMDS", "4039-32-1", ("双(三甲基硅基)氨基锂",)),
    ("NaHMDS", "1070-89-9", ("双(三甲基硅基)氨基钠",)),
    ("KHMDS", "40949-94-8", ("双(三甲基硅基)氨基钾",)),
    ("CsF", "13400-13-0", ("cesium fluoride", "氟化铯")),
    ("KF", "7789-23-3", ("potassium fluoride", "氟化钾")),
    # Fluorination / Radical / Glycosylation / Coupling / Protection Reagents
    ("Selectfluor", "140681-55-6", ("f-teda-bf4", "选择性氟试剂", "1-氯甲基-4-氟-1,4-二氮杂双环[2.2.2]辛烷双四氟硼酸盐")),
    ("NFSI", "133745-75-2", ("n-氟代双苯磺酰胺",)),
    ("Togni I", "887144-94-7", ("togni", "togni reagent i", "togni试剂")),
    ("Togni II", "887144-97-0", ("togni reagent ii",)),
    ("C4F9I", "423-39-2", ("nonafluoro-1-iodobutane", "全氟丁基碘", "九氟丁基碘")),
    ("BrCF2CO2Et", "667-27-6", ("ethyl bromodifluoroacetate", "溴二氟乙酸乙酯")),
    ("TMSCF3", "81290-20-2", ("ruppert-prakash", "三氟甲基三甲基硅烷")),
    ("TMSOTf", "27607-77-8", ("trimethylsilyl trifluoromethanesulfonate", "三氟甲磺酸三甲基硅酯")),
    ("TfOH", "1493-13-6", ("triflic acid", "三氟甲磺酸")),
    ("BF3·OEt2", "109-63-7", ("bf3.oet2", "bf3-oet2", "三氟化硼乙醚")),
    ("TFA", "76-05-1", ("trifluoroacetic acid", "三氟乙酸")),
    ("TFAA", "407-25-0", ("trifluoroacetic anhydride", "三氟乙酸酐")),
    ("AcOH", "64-19-7", ("acetic acid", "冰醋酸", "乙酸")),
    ("p-TsOH·H2O", "6192-52-5", ("ptsa", "tsoh", "对甲苯磺酸一水合物", "对甲苯磺酸")),
    ("NIS", "516-12-1", ("n-iodosuccinimide", "n-碘代丁二酰亚胺")),
    ("NBS", "128-08-5", ("n-bromosuccinimide", "n-溴代丁二酰亚胺")),
    ("NCS", "128-09-6", ("n-chlorosuccinimide", "n-氯代丁二酰亚胺")),
    ("mCPBA", "937-14-4", ("间氯过氧苯甲酸",)),
    ("DMP", "87413-09-0", ("dess-martin", "戴斯-马丁氧化剂")),
    ("IBX", "61717-82-6", ("2-碘酰基苯甲酸",)),
    ("TEMPO", "2564-83-2", ("2,2,6,6-四甲基哌啶氧化物",)),
    ("NaBH4", "16940-66-2", ("sodium borohydride", "硼氢化钠")),
    ("LiAlH4", "16853-85-3", ("lah", "四氢铝锂")),
    ("DIBAL-H", "1191-15-7", ("二异丁基氢化铝",)),
    ("HATU", "148893-10-1", ()),
    ("HBTU", "94790-37-1", ()),
    ("EDCI", "25952-53-8", ("edc", "edci·hcl", "1-(3-二甲氨基丙基)-3-乙基碳二亚胺盐酸盐")),
    ("HOBt", "2592-95-2", ("1-羟基苯并三唑",)),
    ("DCC", "538-75-0", ("二环己基碳二亚胺",)),
    ("TBAF", "429-41-4", ("四丁基氟化铵",)),
    ("TBSCl", "18162-48-6", ("tbdmscl", "叔丁基二甲基氯硅烷")),
    ("TMSCl", "75-77-4", ("三甲基氯硅烷",)),
    ("TMSN3", "4648-54-8", ("叠氮基三甲基硅烷",)),
    ("TMSCN", "7677-24-9", ("三甲基氰硅烷",)),
    ("Ac2O", "108-24-7", ("acetic anhydride", "乙酸酐", "醋酐")),
    ("Boc2O", "24424-99-5", ("二碳酸二叔丁酯",)),
    ("BnBr", "100-39-0", ("benzyl bromide", "溴苄", "苄基溴")),
    ("MeI", "74-88-4", ("iodomethane", "碘甲烷")),
    ("TsCl", "98-59-9", ("对甲苯磺酰氯",)),
    ("MsCl", "124-63-0", ("甲基磺酰氯",)),
    ("Tf2O", "358-23-6", ("三氟甲磺酸酐",)),
    ("B2pin2", "73183-34-3", ("联硼酸频那醇酯",)),
    ("PhB(OH)2", "98-80-6", ("phenylboronic acid", "苯硼酸")),
    # Common Solvents
    ("THF", "109-99-9", ("tetrahydrofuran", "四氢呋喃")),
    ("DCM", "75-09-2", ("ch2cl2", "dichloromethane", "二氯甲烷")),
    ("DCE", "107-06-2", ("1,2-dichloroethane", "1,2-二氯乙烷", "二氯乙烷")),
    ("DMF", "68-12-2", ("n,n-dimethylformamide", "n,n-二甲基甲酰胺")),
    ("DMAc", "127-19-5", ("dma", "n,n-二甲基乙酰胺")),
    ("DMSO", "67-68-5", ("dimethyl sulfoxide", "二甲基亚砜")),
    ("MeCN", "75-05-8", ("ch3cn", "acetonitrile", "乙腈")),
    ("Toluene", "108-88-3", ("phme", "甲苯")),
    ("1,4-Dioxane", "123-91-1", ("dioxane", "1,4-二氧六环", "二氧六环")),
    ("MeOH", "67-56-1", ("methanol", "甲醇")),
    ("EtOH", "64-17-5", ("ethanol", "乙醇")),
    ("EtOAc", "141-78-6", ("ea", "ethyl acetate", "乙酸乙酯")),
    ("Et2O", "60-29-7", ("diethyl ether", "乙醚")),
    ("CHCl3", "67-66-3", ("chloroform", "氯仿", "三氯甲烷")),
    ("Acetone", "67-64-1", ("丙酮",)),
    ("DME", "110-71-4", ("1,2-二甲氧基乙烷",)),
    ("NMP", "872-50-4", ("n-甲基吡咯烷酮",)),
    ("HFIP", "920-66-1", ("1,1,1,3,3,3-六氟异丙醇", "六氟异丙醇")),
    ("TFE", "75-89-8", ("2,2,2-三氟乙醇", "三氟乙醇")),
    ("n-Hexane", "110-54-3", ("hexane", "正己烷")),
    ("H2O", "7732-18-5", ("water", "水")),
)


def _norm_alias_key(s: str) -> str:
    return re.sub(r"[\s_\u00a0\u200b]+", "", str(s or "").strip().lower()).replace("·", ".")


COMMON_REAGENT_ALIASES: Dict[str, Tuple[str, str]] = {}
for _disp, _cas, _syns in _COMMON_REAGENTS_RAW:
    COMMON_REAGENT_ALIASES[_norm_alias_key(_disp)] = (_disp, _cas)
    for _syn in _syns:
        COMMON_REAGENT_ALIASES[_norm_alias_key(_syn)] = (_disp, _cas)


# ---------------------------------------------------------------------------
# 2. Zero-Dependency OLE2 / BIFF8 (.xls) + OOXML (.xlsx) + HTML / CSV Readers
# ---------------------------------------------------------------------------

_OLE2_MAGIC = b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1"
_FREE_SECT = 0xFFFFFFFF
_ENDOFCHAIN = 0xFFFFFFFE
_FATSECT = 0xFFFFFFFD
_DIFSECT = 0xFFFFFFFC


def _extract_ole2_stream(data: bytes, target_names: Sequence[str]) -> Optional[bytes]:
    """Pure-Python OLE2 Compound File Binary reader extracting a named stream (e.g. 'Workbook' or 'Book')."""
    if len(data) < 512 or data[:8] != _OLE2_MAGIC:
        return None
    sec_shift = struct.unpack_from("<H", data, 30)[0]
    mini_shift = struct.unpack_from("<H", data, 32)[0]
    sec_size = 1 << sec_shift
    mini_size = 1 << mini_shift
    first_dir_sect = struct.unpack_from("<I", data, 48)[0]
    mini_cutoff = struct.unpack_from("<I", data, 56)[0]
    first_minifat_sect = struct.unpack_from("<I", data, 60)[0]
    num_minifat_sect = struct.unpack_from("<I", data, 64)[0]
    first_difat_sect = struct.unpack_from("<I", data, 68)[0]
    num_difat_sect = struct.unpack_from("<I", data, 72)[0]

    def _sec_bytes(sid: int) -> bytes:
        off = (sid + 1) * sec_size
        return data[off : off + sec_size]

    # 1. Build FAT sector list from header DIFAT (109 entries) + extra DIFAT chain
    fat_sids: List[int] = [
        sid for sid in struct.unpack_from("<109I", data, 76)
        if sid < 0xFFFFFFFA
    ]
    dif_sid = first_difat_sect
    for _ in range(num_difat_sect):
        if dif_sid >= 0xFFFFFFFA:
            break
        blk = _sec_bytes(dif_sid)
        if len(blk) < sec_size:
            break
        cnt = (sec_size // 4) - 1
        vals = struct.unpack_from(f"<{cnt + 1}I", blk, 0)
        fat_sids.extend(s for s in vals[:cnt] if s < 0xFFFFFFFA)
        dif_sid = vals[cnt]

    # 2. Build full FAT table
    fat: List[int] = []
    ints_per_sec = sec_size // 4
    for fsid in fat_sids:
        blk = _sec_bytes(fsid)
        if len(blk) == sec_size:
            fat.extend(struct.unpack_from(f"<{ints_per_sec}I", blk, 0))

    def _read_fat_chain(start_sid: int, max_len: Optional[int] = None) -> bytes:
        out = bytearray()
        sid = start_sid
        seen: set = set()
        while sid < len(fat) and sid not in seen and sid < 0xFFFFFFFA:
            seen.add(sid)
            out.extend(_sec_bytes(sid))
            if max_len is not None and len(out) >= max_len:
                break
            sid = fat[sid]
        return bytes(out[:max_len]) if max_len is not None else bytes(out)

    # 3. Parse directory entries (128 bytes each)
    dir_bytes = _read_fat_chain(first_dir_sect)
    root_mini_start = _ENDOFCHAIN
    root_mini_size = 0
    targets_low = {t.lower() for t in target_names}
    found_entry: Optional[Tuple[int, int]] = None

    for off in range(0, len(dir_bytes) - 127, 128):
        name_len = struct.unpack_from("<H", dir_bytes, off + 64)[0]
        obj_type = dir_bytes[off + 66]
        if obj_type == 0 or name_len < 2 or name_len > 64:
            continue
        raw_nm = dir_bytes[off : off + name_len - 2]
        nm = raw_nm.decode("utf-16le", errors="ignore")
        start_s = struct.unpack_from("<I", dir_bytes, off + 116)[0]
        stream_sz = struct.unpack_from("<I", dir_bytes, off + 120)[0]
        if obj_type == 5:  # Root Entry
            root_mini_start = start_s
            root_mini_size = stream_sz
        elif obj_type == 2 and nm.lower() in targets_low:
            found_entry = (start_s, stream_sz)

    if found_entry is None:
        return None
    s_start, s_size = found_entry
    if s_size >= mini_cutoff or root_mini_start >= 0xFFFFFFFA:
        return _read_fat_chain(s_start, s_size)

    # Small stream stored inside MiniStream
    minifat_bytes = _read_fat_chain(first_minifat_sect, num_minifat_sect * sec_size)
    minifat = list(struct.unpack_from(f"<{len(minifat_bytes) // 4}I", minifat_bytes, 0)) if minifat_bytes else []
    ministream = _read_fat_chain(root_mini_start, root_mini_size)
    out = bytearray()
    msid = s_start
    seen_m: set = set()
    while msid < len(minifat) and msid not in seen_m and msid < 0xFFFFFFFA:
        seen_m.add(msid)
        pos = msid * mini_size
        out.extend(ministream[pos : pos + mini_size])
        if len(out) >= s_size:
            break
        msid = minifat[msid]
    return bytes(out[:s_size])


def _decode_rk_number(rk: int) -> float:
    is_div100 = bool(rk & 0x01)
    is_int = bool(rk & 0x02)
    if is_int:
        val = float(rk >> 2) if rk < 0x80000000 else float(((rk ^ 0xFFFFFFFF) + 1) * -1 >> 2)
    else:
        raw_hi = rk & 0xFFFFFFFC
        val = struct.unpack("<d", struct.pack("<II", 0, raw_hi))[0]
    if is_div100:
        val /= 100.0
    return val


def _fmt_excel_number(val: float) -> str:
    if math.isnan(val) or math.isinf(val):
        return ""
    if abs(val - round(val)) < 1e-9 and abs(val) < 1e15:
        return str(int(round(val)))
    return f"{val:g}"


def _parse_biff8_sst(chunks: List[bytes]) -> List[str]:
    """Decode BIFF8 Shared String Table (SST + CONTINUE records) accurately across split Unicode strings."""
    if not chunks:
        return []
    ci = 0
    pos = 8  # skip cstTotal (4) + cstUnique (4)
    if len(chunks[0]) < 8:
        return []
    cst_unique = struct.unpack_from("<I", chunks[0], 4)[0]

    def _ensure(n_bytes: int) -> bool:
        nonlocal ci, pos
        while ci < len(chunks) and pos >= len(chunks[ci]):
            ci += 1
            pos = 0
        return ci < len(chunks) and (pos + n_bytes <= len(chunks[ci]))

    def _read_exact(n_bytes: int) -> bytes:
        nonlocal ci, pos
        out = bytearray()
        rem = n_bytes
        while rem > 0 and ci < len(chunks):
            avail = len(chunks[ci]) - pos
            if avail <= 0:
                ci += 1
                pos = 0
                continue
            take = min(rem, avail)
            out.extend(chunks[ci][pos : pos + take])
            pos += take
            rem -= take
        return bytes(out)

    strings: List[str] = []
    for _ in range(cst_unique):
        if not _ensure(3):
            break
        cch = struct.unpack_from("<H", chunks[ci], pos)[0]
        pos += 2
        flags = chunks[ci][pos]
        pos += 1
        is_utf16 = bool(flags & 0x01)
        has_ext = bool(flags & 0x04)
        has_rich = bool(flags & 0x08)
        rt_runs = 0
        ext_len = 0
        if has_rich:
            rt_runs = struct.unpack("<H", _read_exact(2))[0]
        if has_ext:
            ext_len = struct.unpack("<I", _read_exact(4))[0]

        parts: List[str] = []
        rem_chars = cch
        while rem_chars > 0 and ci < len(chunks):
            avail = len(chunks[ci]) - pos
            if avail <= 0:
                ci += 1
                pos = 0
                if ci >= len(chunks):
                    break
                # Every CONTINUE record that resumes a split SST string begins with a 1-byte compression flag!
                cont_flag = chunks[ci][0]
                pos = 1
                is_utf16 = bool(cont_flag & 0x01)
                avail = len(chunks[ci]) - pos
            bpc = 2 if is_utf16 else 1
            can_chars = avail // bpc
            if can_chars <= 0:
                ci += 1
                pos = 0
                continue
            take_chars = min(rem_chars, can_chars)
            raw_seg = chunks[ci][pos : pos + take_chars * bpc]
            pos += take_chars * bpc
            rem_chars -= take_chars
            if is_utf16:
                parts.append(raw_seg.decode("utf-16le", errors="replace"))
            else:
                parts.append(raw_seg.decode("latin-1", errors="replace"))

        skip_bytes = rt_runs * 4 + ext_len
        if skip_bytes > 0:
            _read_exact(skip_bytes)
        strings.append("".join(parts))
    return strings


def _read_biff8_xls(path: Path) -> Tuple[str, List[List[str]]]:
    """Read first worksheet rows from a binary OLE2 Excel 97-2003 (.xls) workbook without external libraries."""
    raw = path.read_bytes()
    wb_stream = _extract_ole2_stream(raw, ("Workbook", "Book"))
    if not wb_stream:
        raise ValueError("Unable to locate BIFF8 Workbook stream inside .xls file.")

    # Walk top-level records to extract SST and first BOUNDSHEET offset
    n = len(wb_stream)
    pos = 0
    sst_chunks: List[bytes] = []
    sheet_offsets: List[Tuple[str, int]] = []
    in_sst = False
    while pos + 4 <= n:
        rec_id, rec_len = struct.unpack_from("<HH", wb_stream, pos)
        pos += 4
        payload = wb_stream[pos : pos + rec_len]
        pos += rec_len
        if rec_id == 0x00FC:  # SST
            sst_chunks = [payload]
            in_sst = True
            continue
        if rec_id == 0x003C and in_sst:  # CONTINUE belonging to SST
            sst_chunks.append(payload)
            continue
        in_sst = False
        if rec_id == 0x0085 and len(payload) >= 8:  # BOUNDSHEET
            bs_off = struct.unpack_from("<I", payload, 0)[0]
            cch = payload[6]
            fl = payload[7]
            if fl & 0x01:
                sname = payload[8 : 8 + cch * 2].decode("utf-16le", errors="replace")
            else:
                sname = payload[8 : 8 + cch].decode("latin-1", errors="replace")
            sheet_offsets.append((sname, bs_off))
        elif rec_id == 0x000A:  # EOF of workbook globals
            break

    sst = _parse_biff8_sst(sst_chunks)
    sheet_name = sheet_offsets[0][0] if sheet_offsets else "Sheet1"
    spos = sheet_offsets[0][1] if sheet_offsets else pos

    cells: Dict[Tuple[int, int], str] = {}
    max_row = -1
    max_col = -1
    pending_formula_cell: Optional[Tuple[int, int]] = None

    while spos + 4 <= n:
        rec_id, rec_len = struct.unpack_from("<HH", wb_stream, spos)
        spos += 4
        payload = wb_stream[spos : spos + rec_len]
        spos += rec_len

        if rec_id == 0x000A:  # EOF of worksheet
            break
        if rec_id == 0x0207 and pending_formula_cell is not None and len(payload) >= 3:  # STRING result of FORMULA
            cch = struct.unpack_from("<H", payload, 0)[0]
            fl = payload[2]
            if fl & 0x01:
                sval = payload[3 : 3 + cch * 2].decode("utf-16le", errors="replace")
            else:
                sval = payload[3 : 3 + cch].decode("latin-1", errors="replace")
            cells[pending_formula_cell] = sval
            pending_formula_cell = None
            continue
        pending_formula_cell = None

        if rec_id == 0x00FD and len(payload) >= 10:  # LABELSST
            r, c, _xf, isst = struct.unpack_from("<HHHI", payload, 0)
            if isst < len(sst):
                cells[(r, c)] = sst[isst]
                max_row = max(max_row, r)
                max_col = max(max_col, c)
        elif rec_id in (0x0204, 0x00D6) and len(payload) >= 9:  # LABEL / RSTRING
            r, c, _xf, cch = struct.unpack_from("<HHHH", payload, 0)
            fl = payload[8]
            if fl & 0x01:
                sval = payload[9 : 9 + cch * 2].decode("utf-16le", errors="replace")
            else:
                sval = payload[9 : 9 + cch].decode("latin-1", errors="replace")
            cells[(r, c)] = sval
            max_row = max(max_row, r)
            max_col = max(max_col, c)
        elif rec_id == 0x0203 and len(payload) >= 14:  # NUMBER
            r, c, _xf = struct.unpack_from("<HHH", payload, 0)
            num = struct.unpack_from("<d", payload, 6)[0]
            cells[(r, c)] = _fmt_excel_number(num)
            max_row = max(max_row, r)
            max_col = max(max_col, c)
        elif rec_id == 0x027E and len(payload) >= 10:  # RK
            r, c, _xf, rk = struct.unpack_from("<HHHI", payload, 0)
            cells[(r, c)] = _fmt_excel_number(_decode_rk_number(rk))
            max_row = max(max_row, r)
            max_col = max(max_col, c)
        elif rec_id == 0x00BD and len(payload) >= 6:  # MULRK
            r, c_first = struct.unpack_from("<HH", payload, 0)
            c_last = struct.unpack_from("<H", payload, len(payload) - 2)[0]
            off = 4
            for col in range(c_first, c_last + 1):
                if off + 6 > len(payload) - 2:
                    break
                _xf, rk = struct.unpack_from("<HI", payload, off)
                off += 6
                cells[(r, col)] = _fmt_excel_number(_decode_rk_number(rk))
                max_row = max(max_row, r)
                max_col = max(max_col, col)
        elif rec_id == 0x0006 and len(payload) >= 14:  # FORMULA
            r, c, _xf = struct.unpack_from("<HHH", payload, 0)
            max_row = max(max_row, r)
            max_col = max(max_col, c)
            if payload[12] == 0xFF and payload[13] == 0xFF:
                if payload[6] == 0x00:  # string cached in next STRING record
                    pending_formula_cell = (r, c)
                elif payload[6] == 0x01:
                    cells[(r, c)] = "TRUE" if payload[8] else "FALSE"
            else:
                num = struct.unpack_from("<d", payload, 6)[0]
                cells[(r, c)] = _fmt_excel_number(num)

    if max_row < 0 or max_col < 0:
        return sheet_name, []
    rows_out: List[List[str]] = []
    for r in range(max_row + 1):
        row = [cells.get((r, c), "") for c in range(max_col + 1)]
        if any(cell.strip() for cell in row):
            rows_out.append(row)
    return sheet_name, rows_out


def _col_letters_to_idx(ref: str) -> int:
    col = 0
    for ch in ref:
        if ch.isalpha():
            col = col * 26 + (ord(ch.upper()) - ord("A") + 1)
        else:
            break
    return max(0, col - 1)


def _read_xlsx(path: Path) -> Tuple[str, List[List[str]]]:
    """Pure-stdlib OOXML .xlsx reader (handles sharedStrings, inlineStr, and sparse cell references)."""
    with zipfile.ZipFile(path, "r") as zf:
        names = set(zf.namelist())
        shared: List[str] = []
        if "xl/sharedStrings.xml" in names:
            root_ss = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root_ss.iter():
                if si.tag.endswith("}si") or si.tag == "si":
                    parts = [el.text or "" for el in si.iter() if el.tag.endswith("}t") or el.tag == "t"]
                    shared.append("".join(parts))

        sheet_target = "xl/worksheets/sheet1.xml"
        sheet_name = "Sheet1"
        if "xl/workbook.xml" in names:
            try:
                wb_root = ET.fromstring(zf.read("xl/workbook.xml"))
                for sh in wb_root.iter():
                    if sh.tag.endswith("}sheet") or sh.tag == "sheet":
                        sheet_name = sh.attrib.get("name") or sheet_name
                        break
            except Exception:
                pass
        if sheet_target not in names:
            cands = sorted(nm for nm in names if nm.startswith("xl/worksheets/sheet") and nm.endswith(".xml"))
            if not cands:
                raise ValueError("No worksheet XML found inside .xlsx archive.")
            sheet_target = cands[0]

        sh_root = ET.fromstring(zf.read(sheet_target))
        rows_out: List[List[str]] = []
        for row_el in sh_root.iter():
            if not (row_el.tag.endswith("}row") or row_el.tag == "row"):
                continue
            row_map: Dict[int, str] = {}
            max_c = -1
            cur_c = 0
            for c_el in row_el:
                if not (c_el.tag.endswith("}c") or c_el.tag == "c"):
                    continue
                ref = c_el.attrib.get("r")
                c_idx = _col_letters_to_idx(ref) if ref else cur_c
                cur_c = c_idx + 1
                ctype = c_el.attrib.get("t", "")
                val = ""
                if ctype == "s":
                    v_el = next((ch for ch in c_el if ch.tag.endswith("}v") or ch.tag == "v"), None)
                    if v_el is not None and v_el.text and v_el.text.strip().isdigit():
                        idx_s = int(v_el.text.strip())
                        if 0 <= idx_s < len(shared):
                            val = shared[idx_s]
                elif ctype == "inlineStr":
                    val = "".join(t.text or "" for t in c_el.iter() if t.tag.endswith("}t") or t.tag == "t")
                else:
                    v_el = next((ch for ch in c_el if ch.tag.endswith("}v") or ch.tag == "v"), None)
                    if v_el is not None and v_el.text is not None:
                        val = v_el.text
                row_map[c_idx] = val
                if c_idx > max_c:
                    max_c = c_idx
            if max_c >= 0:
                row_vals = [row_map.get(i, "") for i in range(max_c + 1)]
                if any(v.strip() for v in row_vals):
                    rows_out.append(row_vals)
        return sheet_name, rows_out


def _read_html_table_xls(raw: bytes) -> Tuple[str, List[List[str]]]:
    """Parse HTML-table files disguised as .xls (common export format of older web ELNs)."""
    txt = ""
    for enc in ("utf-8-sig", "utf-8", "gb18030", "latin-1"):
        try:
            txt = raw.decode(enc)
            break
        except Exception:
            continue
    rows_out: List[List[str]] = []
    for tr_m in re.finditer(r"<tr\b[^>]*>(.*?)</tr>", txt, flags=re.IGNORECASE | re.DOTALL):
        cells = []
        for td_m in re.finditer(r"<t[dh]\b[^>]*>(.*?)</t[dh]>", tr_m.group(1), flags=re.IGNORECASE | re.DOTALL):
            clean = re.sub(r"<[^>]+>", "", td_m.group(1))
            cells.append(html.unescape(clean).strip())
        if any(cells):
            rows_out.append(cells)
    return "HTMLTable", rows_out


def _read_csv_or_tsv(path: Path) -> Tuple[str, List[List[str]]]:
    raw = path.read_bytes()
    txt = ""
    for enc in ("utf-8-sig", "utf-8", "gb18030", "gbk", "latin-1"):
        try:
            txt = raw.decode(enc)
            break
        except Exception:
            continue
    delim = "\t" if path.suffix.lower() == ".tsv" else ","
    first_line = txt.splitlines()[0] if txt else ""
    if first_line.count("\t") > first_line.count(","):
        delim = "\t"
    reader = csv.reader(io.StringIO(txt), delimiter=delim)
    rows_out = [[str(c) for c in row] for row in reader if any(str(c).strip() for c in row)]
    return path.stem, rows_out


def _read_spreadsheet_rows(path: Path) -> Tuple[str, List[List[str]]]:
    """Auto-detect format by magic bytes (not file extension) and return (sheet_name, rows)."""
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"Inventory file not found: {p}")
    head = p.read_bytes()[:2048]
    if head.startswith(_OLE2_MAGIC):
        return _read_biff8_xls(p)
    if zipfile.is_zipfile(p):
        return _read_xlsx(p)
    head_low = head.lower()
    if b"<table" in head_low or b"<html" in head_low or b"<tr" in head_low:
        return _read_html_table_xls(p.read_bytes())
    return _read_csv_or_tsv(p)


# ---------------------------------------------------------------------------
# 3. Header Mapping, Dirty-Data Cleaning & SQLite Storage
# ---------------------------------------------------------------------------

_HEADER_SYNONYMS: Dict[str, Tuple[str, ...]] = {
    "code": ("产品编号", "编号", "试剂编号", "货号", "catalog", "catalog_no", "item_no", "sku", "id"),
    "cas": ("cas号", "cas", "cas_no", "cas number", "casno", "cas编号"),
    "name_en": ("产品英文名称", "英文名称", "英文名", "english name", "name_en", "chemical name", "reagent", "name"),
    "name_zh": ("产品中文名称", "中文名称", "中文名", "药品名称", "试剂名称", "名称", "品名", "chinese name", "name_zh"),
    "category": ("分类", "类别", "试剂分类", "category", "type"),
    "brand": ("品牌", "brand", "manufacturer"),
    "supplier": ("供应商", "厂家", "supplier", "vendor"),
    "purity": ("纯度", "规格纯度", "purity", "grade"),
    "spec": ("包装规格", "规格", "包装", "spec", "specification", "size", "package"),
    "quantity": ("库存量", "库存", "余量", "数量", "qty", "quantity", "stock", "amount"),
    "batch": ("产品批次号", "批次号", "批号", "batch", "lot", "lot_no"),
    "location": ("库存地", "存放位置", "位置", "柜号", "冰箱", "存放地", "location", "storage", "cabinet", "shelf"),
    "price": ("价格", "单价", "price"),
    "barcode": ("条码", "条形码", "barcode"),
    "expiry": ("过期时间", "有效期", "到期时间", "expiry", "expiration"),
    "created_at": ("入库时间", "入库日期", "创建时间", "日期", "created_at", "date"),
    "owner": ("创建人", "登记人", "领用人", "保管人", "owner", "creator"),
    "notes": ("备注", "说明", "notes", "remark", "comment"),
}

_CAS_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")
_CAS_EXTRACT_RE = re.compile(r"\b(\d{2,7}-\d{2}-\d)\b")
_LOCATION_HINT_RE = re.compile(
    r"(?:柜|冰箱|冷柜|冷冻|冷藏|干燥|手套箱|通风橱|溶剂|实验室|房间|货架|药品柜|防爆|^[A-Z]{1,3}\d+[A-Z]?-\d+)",
    re.IGNORECASE,
)
_DEPLETED_LOC_RE = re.compile(r"(?:已用完|用完|空瓶|缺货|耗尽|empty|out\s*of\s*stock|depleted)", re.IGNORECASE)
_ZERO_QTY_RE = re.compile(r"^0+(?:\.0+)?\s*(?:g|mg|ml|l|瓶|支|盒|kg|%)?$", re.IGNORECASE)


def _clean_text(val: Any) -> str:
    s = str(val or "").replace("\u00a0", " ").replace("\u200b", "").replace("\ufeff", "").strip()
    s = re.sub(r"\s+", " ", s)
    return s


def _clean_cas(val: Any) -> str:
    s = _clean_text(val).replace("–", "-").replace("—", "-").replace("−", "-")
    s = re.sub(r"\s+", "", s)
    m = _CAS_EXTRACT_RE.search(s)
    return m.group(1) if m else s


def _clean_reagent_name(val: Any) -> str:
    s = _clean_text(val)
    if s in ("", "1", "-", "--", "/", "无", "null", "None", "N/A", "n/a"):
        return ""
    return s


def _infer_column_map(header_row: Sequence[str]) -> Dict[str, int]:
    col_map: Dict[str, int] = {}
    norm_hdrs = [_clean_text(h).lower().replace(" ", "") for h in header_row]
    for field, syns in _HEADER_SYNONYMS.items():
        syn_norm = [s.lower().replace(" ", "") for s in syns]
        # Exact match first
        for idx, nh in enumerate(norm_hdrs):
            if nh in syn_norm and field not in col_map:
                col_map[field] = idx
                break
        if field in col_map:
            continue
        # Substring fallback for slightly renamed columns
        for idx, nh in enumerate(norm_hdrs):
            if nh and any(sn in nh for sn in syn_norm if len(sn) >= 2):
                if idx not in col_map.values():
                    col_map[field] = idx
                    break
    return col_map


def inventory_db_path(home: Optional[Union[str, Path]] = None) -> Path:
    base = Path(home).expanduser().resolve() if home is not None else (Path.home() / ".chemsmith")
    return base / "inventory" / "reagents.sqlite3"


def _connect_db(home: Optional[Union[str, Path]] = None) -> sqlite3.Connection:
    dbp = inventory_db_path(home)
    dbp.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(str(dbp))
    conn.row_factory = sqlite3.Row
    conn.execute(
        """
        CREATE TABLE IF NOT EXISTS inventory_meta (
            k TEXT PRIMARY KEY,
            v TEXT NOT NULL
        )
        """
    )
    conn.execute(
        """
        CREATE TABLE IF NOT EXISTS reagents (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            code TEXT,
            cas TEXT,
            name_en TEXT,
            name_zh TEXT,
            category TEXT,
            brand TEXT,
            supplier TEXT,
            purity TEXT,
            spec TEXT,
            quantity TEXT,
            location TEXT,
            batch TEXT,
            expiry TEXT,
            created_at TEXT,
            notes TEXT,
            in_stock INTEGER NOT NULL DEFAULT 1,
            search_blob TEXT NOT NULL
        )
        """
    )
    conn.execute("CREATE INDEX IF NOT EXISTS idx_reagents_cas ON reagents(cas)")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_reagents_loc ON reagents(location)")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_reagents_instock ON reagents(in_stock)")
    return conn


def import_inventory(
    file_path: Union[str, Path],
    *,
    mode: str = "replace",
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Import an X-MOL / Excel / CSV reagent spreadsheet into ChemSmith's local SQLite inventory index."""
    src = Path(file_path).expanduser().resolve()
    sheet_name, rows = _read_spreadsheet_rows(src)
    if len(rows) < 2:
        raise ValueError(f"Spreadsheet '{src.name}' has no data rows to import.")

    # Locate the header row within the first 5 rows (handles occasional title banner lines)
    header_idx = 0
    col_map: Dict[str, int] = {}
    for cand_i in range(min(5, len(rows))):
        cmap = _infer_column_map(rows[cand_i])
        if len(cmap) >= 2 and ("cas" in cmap or "name_zh" in cmap or "name_en" in cmap):
            header_idx = cand_i
            col_map = cmap
            break
    if not col_map:
        raise ValueError(
            "Could not recognize reagent inventory columns (expected CAS号 / 产品中文名称 / 产品英文名称 / 库存地 etc.)."
        )

    def _cell(row: Sequence[str], key: str) -> str:
        idx = col_map.get(key)
        if idx is None or idx >= len(row):
            return ""
        return _clean_text(row[idx])

    parsed_rows: List[Tuple[Any, ...]] = []
    skipped_blank = 0
    depleted_count = 0
    recovered_loc_count = 0

    for row in rows[header_idx + 1 :]:
        code = _cell(row, "code")
        cas = _clean_cas(_cell(row, "cas"))
        name_en = _clean_reagent_name(_cell(row, "name_en"))
        name_zh = _clean_reagent_name(_cell(row, "name_zh"))
        if not (cas or name_en or name_zh):
            skipped_blank += 1
            continue
        category = _cell(row, "category")
        brand = _cell(row, "brand")
        supplier = _cell(row, "supplier")
        purity = _cell(row, "purity")
        spec = _cell(row, "spec")
        quantity = _cell(row, "quantity")
        location = _cell(row, "location")
        batch = _cell(row, "batch")
        expiry = _cell(row, "expiry")
        created_at = _cell(row, "created_at")
        notes = _cell(row, "notes")

        # Recover shifted cabinet/fridge code when location is empty
        if not location:
            for cand_txt in (spec, quantity, notes):
                if cand_txt and _LOCATION_HINT_RE.search(cand_txt):
                    location = cand_txt
                    recovered_loc_count += 1
                    break

        is_depleted = bool(
            (quantity and _ZERO_QTY_RE.match(quantity))
            or (location and _DEPLETED_LOC_RE.search(location))
            or (notes and _DEPLETED_LOC_RE.search(notes))
        )
        in_stock = 0 if is_depleted else 1
        if is_depleted:
            depleted_count += 1

        # Compact lowercased search blob for fast substring queries
        search_blob = " | ".join(
            part.lower()
            for part in (cas, name_zh, name_en, location, brand, purity, spec, code, notes)
            if part
        )
        parsed_rows.append(
            (
                code, cas, name_en, name_zh, category, brand, supplier,
                purity, spec, quantity, location, batch, expiry, created_at,
                notes, in_stock, search_blob,
            )
        )

    eff_mode = str(mode or "replace").strip().lower()
    conn = _connect_db(home)
    try:
        with conn:
            if eff_mode != "merge":
                conn.execute("DELETE FROM reagents")
            conn.executemany(
                """
                INSERT INTO reagents (
                    code, cas, name_en, name_zh, category, brand, supplier,
                    purity, spec, quantity, location, batch, expiry, created_at,
                    notes, in_stock, search_blob
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                parsed_rows,
            )
            now_iso = _dt.datetime.now().isoformat(timespec="seconds")
            total_rows = conn.execute("SELECT COUNT(*) FROM reagents").fetchone()[0]
            unique_cas = conn.execute("SELECT COUNT(DISTINCT cas) FROM reagents WHERE cas != ''").fetchone()[0]
            in_stock_rows = conn.execute("SELECT COUNT(*) FROM reagents WHERE in_stock = 1").fetchone()[0]
            meta_items = {
                "source_file": src.name,
                "sheet_name": sheet_name,
                "imported_at": now_iso,
                "mode": eff_mode,
                "total_rows": str(total_rows),
                "unique_cas": str(unique_cas),
                "in_stock_rows": str(in_stock_rows),
            }
            for mk, mv in meta_items.items():
                conn.execute("INSERT OR REPLACE INTO inventory_meta (k, v) VALUES (?, ?)", (mk, mv))
    finally:
        conn.close()

    return {
        "ok": True,
        "source_file": src.name,
        "sheet_name": sheet_name,
        "mode": eff_mode,
        "imported_rows": len(parsed_rows),
        "skipped_blank": skipped_blank,
        "depleted_rows": depleted_count,
        "recovered_locations": recovered_loc_count,
        "total_rows": total_rows,
        "unique_cas": unique_cas,
        "in_stock_rows": in_stock_rows,
        "db_path": str(inventory_db_path(home)),
    }


def inventory_status(home: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    """Return lightweight metadata about the local reagent inventory (zero context bloat)."""
    dbp = inventory_db_path(home)
    if not dbp.is_file():
        return {
            "ok": True,
            "loaded": False,
            "total_rows": 0,
            "unique_cas": 0,
            "in_stock_rows": 0,
            "source_file": None,
            "imported_at": None,
            "db_path": str(dbp),
        }
    conn = _connect_db(home)
    try:
        meta = {r["k"]: r["v"] for r in conn.execute("SELECT k, v FROM inventory_meta").fetchall()}
        total_rows = conn.execute("SELECT COUNT(*) FROM reagents").fetchone()[0]
        unique_cas = conn.execute("SELECT COUNT(DISTINCT cas) FROM reagents WHERE cas != ''").fetchone()[0]
        in_stock_rows = conn.execute("SELECT COUNT(*) FROM reagents WHERE in_stock = 1").fetchone()[0]
    finally:
        conn.close()
    return {
        "ok": True,
        "loaded": total_rows > 0,
        "total_rows": int(total_rows),
        "unique_cas": int(unique_cas),
        "in_stock_rows": int(in_stock_rows),
        "source_file": meta.get("source_file"),
        "imported_at": meta.get("imported_at"),
        "db_path": str(dbp),
    }


def clear_inventory(home: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    """Clear all rows from the local reagent inventory database."""
    dbp = inventory_db_path(home)
    if dbp.is_file():
        conn = _connect_db(home)
        try:
            with conn:
                conn.execute("DELETE FROM reagents")
                conn.execute("DELETE FROM inventory_meta")
        finally:
            conn.close()
    return {"ok": True, "cleared": True, "db_path": str(dbp)}


# ---------------------------------------------------------------------------
# 4. Ultra-Low-Context Search, Batch Reagent Check & Live Canvas Check
# ---------------------------------------------------------------------------

def _resolve_query_to_cas_and_terms(query: str) -> Tuple[Optional[str], List[str]]:
    """Map chemical abbreviations/formulas/CAS strings to exact CAS + fallback text terms."""
    raw = _clean_text(query)
    if not raw:
        return None, []
    # Strip trailing loading annotations like "(5 mol%)", "(2.0 eq)", "(0.1 M)"
    core = re.sub(r"\([^)]*(?:eq|equiv|mol\s*%|M\b|mol/L|%|当量)[^)]*\)", "", raw, flags=re.IGNORECASE).strip()
    core = re.sub(r"\b\d+(?:\.\d+)?\s*(?:eq(?:uiv)?\.?|mol\s*%|当量)\b", "", core, flags=re.IGNORECASE).strip(" ,;:/()[]")
    if not core:
        core = raw

    cas_m = _CAS_EXTRACT_RE.search(core)
    if cas_m:
        return cas_m.group(1), [cas_m.group(1)]

    alias_key = _norm_alias_key(core)
    if alias_key in COMMON_REAGENT_ALIASES:
        disp, cas = COMMON_REAGENT_ALIASES[alias_key]
        terms = [t for t in (core, disp) if t]
        return cas, terms

    return None, [core]


def _format_bottle_summary(row: sqlite3.Row) -> str:
    loc = row["location"] or "未填位置"
    spec = row["spec"] or row["quantity"] or ""
    purity = row["purity"] or ""
    parts = [loc]
    if spec:
        parts.append(spec)
    if purity:
        parts.append(purity)
    if not row["in_stock"] and "已用完" not in loc:
        parts.append("已用完")
    return " · ".join(parts)


def search_inventory(
    query: str = "",
    *,
    cas: Optional[str] = None,
    location: Optional[str] = None,
    in_stock_only: bool = False,
    limit: int = 12,
    group_by_cas: bool = True,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Search local lab reagent inventory and return compact, low-token JSON results."""
    st = inventory_status(home=home)
    if not st["loaded"]:
        return {
            "ok": True,
            "loaded": False,
            "query": query,
            "total_matched": 0,
            "items": [],
            "hint": "尚未导入课题组试剂库存表。请在 ChemSmith 菜单「结构与计算 → 课题组试剂库存」导入 X-MOL Excel，或运行 cs inventory import <file.xls>。",
        }

    eff_limit = max(1, min(100, int(limit or 12)))
    resolved_cas = _clean_cas(cas) if cas else None
    alias_cas, terms = _resolve_query_to_cas_and_terms(query)
    if not resolved_cas and alias_cas:
        resolved_cas = alias_cas

    conn = _connect_db(home)
    try:
        where: List[str] = []
        params: List[Any] = []
        if in_stock_only:
            where.append("in_stock = 1")
        if location:
            where.append("LOWER(location) LIKE ?")
            params.append(f"%{location.strip().lower()}%")

        rows: List[sqlite3.Row] = []
        # 1. Exact CAS match first (highest precision for aliases like Pd(PPh3)4 / Selectfluor / DMF)
        if resolved_cas:
            w_cas = list(where) + ["cas = ?"]
            p_cas = list(params) + [resolved_cas]
            sql = (
                "SELECT * FROM reagents WHERE "
                + " AND ".join(w_cas)
                + " ORDER BY in_stock DESC, created_at DESC, id DESC"
            )
            rows = conn.execute(sql, p_cas).fetchall()

        # 2. Substring text search fallback when CAS lookup returned nothing or query wasn't CAS-only
        if not rows and terms:
            or_clauses: List[str] = []
            or_params: List[Any] = []
            for t in terms:
                toks = [tk for tk in re.split(r"[\s,;/]+", t.strip().lower()) if tk]
                if not toks:
                    continue
                and_part = " AND ".join("search_blob LIKE ?" for _ in toks)
                or_clauses.append(f"({and_part})")
                or_params.extend(f"%{tk}%" for tk in toks)
            if or_clauses:
                w_txt = list(where) + [f"({' OR '.join(or_clauses)})"]
                sql = (
                    "SELECT * FROM reagents WHERE "
                    + " AND ".join(w_txt)
                    + " ORDER BY in_stock DESC, created_at DESC, id DESC LIMIT 400"
                )
                rows = conn.execute(sql, list(params) + or_params).fetchall()
        elif not rows and not resolved_cas and not terms:
            w_all = ("WHERE " + " AND ".join(where)) if where else ""
            sql = f"SELECT * FROM reagents {w_all} ORDER BY in_stock DESC, created_at DESC, id DESC LIMIT 200"
            rows = conn.execute(sql, params).fetchall()
    finally:
        conn.close()

    if not group_by_cas:
        items_flat = []
        for r in rows[:eff_limit]:
            items_flat.append(
                {
                    "cas": r["cas"] or "-",
                    "name_zh": r["name_zh"] or "",
                    "name_en": r["name_en"] or "",
                    "spec": r["spec"] or r["quantity"] or "",
                    "purity": r["purity"] or "",
                    "location": r["location"] or "",
                    "brand": r["brand"] or "",
                    "in_stock": bool(r["in_stock"]),
                    "created_at": (r["created_at"] or "")[:10],
                }
            )
        return {
            "ok": True,
            "loaded": True,
            "query": query,
            "resolved_cas": resolved_cas,
            "total_matched": len(rows),
            "items": items_flat,
        }

    # Group multiple bottles sharing the same CAS into one compact entry (saves 5-10x tokens!)
    groups: Dict[str, List[sqlite3.Row]] = {}
    order_keys: List[str] = []
    for r in rows:
        gkey = r["cas"] if r["cas"] else f"name:{(r['name_zh'] or r['name_en'] or str(r['id'])).lower()}"
        if gkey not in groups:
            groups[gkey] = []
            order_keys.append(gkey)
        groups[gkey].append(r)

    items_grouped: List[Dict[str, Any]] = []
    for gkey in order_keys[:eff_limit]:
        grows = groups[gkey]
        first = grows[0]
        name_zh = next((r["name_zh"] for r in grows if r["name_zh"]), "")
        name_en = next((r["name_en"] for r in grows if r["name_en"]), "")
        in_stock_bottles = [r for r in grows if r["in_stock"]]
        locs_compact: List[str] = []
        seen_loc: set = set()
        for r in (in_stock_bottles or grows)[:4]:
            s_loc = _format_bottle_summary(r)
            if s_loc not in seen_loc:
                seen_loc.add(s_loc)
                locs_compact.append(s_loc)
        items_grouped.append(
            {
                "cas": first["cas"] or "-",
                "name_zh": name_zh,
                "name_en": name_en,
                "in_stock": bool(in_stock_bottles),
                "bottles": len(in_stock_bottles) if in_stock_bottles else 0,
                "total_records": len(grows),
                "locations": locs_compact,
                "latest_in": (first["created_at"] or "")[:10],
            }
        )

    return {
        "ok": True,
        "loaded": True,
        "query": query,
        "resolved_cas": resolved_cas,
        "total_matched": len(order_keys),
        "items": items_grouped,
    }


def check_reagents(
    reagents: Sequence[str],
    *,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Batch-check a list of reagent names/abbreviations/CAS strings against local inventory."""
    st = inventory_status(home=home)
    if not st["loaded"]:
        return {
            "ok": True,
            "loaded": False,
            "in_stock": [],
            "depleted": [],
            "missing": [str(r) for r in reagents if str(r).strip()],
            "hint": "尚未导入课题组试剂库存表。",
        }

    in_stock_list: List[Dict[str, Any]] = []
    depleted_list: List[Dict[str, Any]] = []
    missing_list: List[str] = []

    seen: set = set()
    for raw_r in reagents:
        q = _clean_text(raw_r)
        if not q or q.lower() in seen:
            continue
        seen.add(q.lower())
        res = search_inventory(q, limit=2, group_by_cas=True, home=home)
        hits = res.get("items") or []
        if not hits:
            missing_list.append(q)
            continue
        top = hits[0]
        rec = {
            "query": q,
            "cas": top["cas"],
            "name": top["name_zh"] or top["name_en"] or q,
            "bottles": top["bottles"],
            "locations": top["locations"][:2],
        }
        if top["in_stock"]:
            in_stock_list.append(rec)
        else:
            depleted_list.append(rec)

    return {
        "ok": True,
        "loaded": True,
        "checked_count": len(seen),
        "in_stock": in_stock_list,
        "depleted": depleted_list,
        "missing": missing_list,
    }


def check_canvas_inventory(
    wb: Any,
    *,
    annotate_mols: bool = False,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Extract reagents/solvents from arrow conditions + reactants on a live Canvas and check lab stock."""
    from .publishing import _TEMP_OR_TIME_RE

    queries: List[str] = []
    mol_by_query: Dict[str, Any] = {}

    arrows = [it for it in getattr(wb, "_items", []) if getattr(it, "kind", "") == "arrow"]
    mols = [it for it in getattr(wb, "_items", []) if getattr(it, "kind", "") == "mol"]
    split_x = None
    if arrows:
        ab = arrows[0].bbox()
        split_x = 0.5 * (ab[0] + ab[2])
        for ar in arrows:
            for attr in ("above_text", "below_text"):
                val = getattr(ar, attr, None)
                if not val:
                    continue
                for seg in re.split(r"[,;\n/]+", str(val)):
                    seg_s = _clean_text(seg)
                    if not seg_s or _TEMP_OR_TIME_RE.match(seg_s):
                        continue
                    # Strip leading/trailing loading or ratio notes like "(10:1, 0.05 M)"
                    if re.fullmatch(r"[\d.:\s%°ChminrtdaysWnmArN2]+", seg_s, flags=re.IGNORECASE):
                        continue
                    queries.append(seg_s)

    # Also check reactants carrying bound CAS or meaningful reagent names
    for m_it in mols:
        cx = 0.5 * (m_it.bbox()[0] + m_it.bbox()[2])
        if split_x is not None and cx > split_x:
            continue
        m_st = getattr(m_it, "stoich", None) or {}
        if m_st.get("cas"):
            q_cas = str(m_st["cas"]).strip()
            queries.append(q_cas)
            mol_by_query[q_cas.lower()] = m_it
        elif m_it.name and not re.fullmatch(r"(?:mol|m|s|r|p|sm|prod)\d*[a-z]?", m_it.name.lower()):
            queries.append(m_it.name)
            mol_by_query[m_it.name.lower()] = m_it

    res = check_reagents(queries, home=home)
    if annotate_mols and res.get("in_stock"):
        for hit in res["in_stock"]:
            m_it = mol_by_query.get(str(hit["query"]).lower())
            if m_it is not None:
                st = dict(getattr(m_it, "stoich", None) or {})
                if hit.get("cas") and hit["cas"] != "-":
                    st["cas"] = hit["cas"]
                if hit.get("locations"):
                    st["location"] = hit["locations"][0].split(" · ")[0]
                m_it.stoich = st
    return res
