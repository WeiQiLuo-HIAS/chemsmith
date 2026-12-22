"""ChemSmith Pro v0.8.5: Complete 118-Element Offline Periodic Table (Human Interactive + Agent API).

Zero-network, deterministic IUPAC element reference powered by RDKit's PeriodicTable for
exact atomic weights and most-abundant isotope masses, enriched with Chinese/English names,
standard periodic grid coordinates (row 1..10, col 1..18), chemical categories, Pauling
electronegativity, common oxidation states, and electron configurations.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple, Union

from rdkit import Chem

__all__ = [
    "ELEMENT_CATEGORIES",
    "get_periodic_table",
    "lookup_element",
]

ELEMENT_CATEGORIES: Dict[str, Dict[str, str]] = {
    "nonmetal": {"zh": "非金属", "bg": "#DBEAFE", "fg": "#1E40AF"},
    "noble_gas": {"zh": "稀有气体", "bg": "#EDE9FE", "fg": "#5B21B6"},
    "alkali_metal": {"zh": "碱金属", "bg": "#FEE2E2", "fg": "#991B1B"},
    "alkaline_earth": {"zh": "碱土金属", "bg": "#FFEDD5", "fg": "#9A3412"},
    "metalloid": {"zh": "类金属", "bg": "#CCFBF1", "fg": "#115E59"},
    "halogen": {"zh": "卤素", "bg": "#FEF9C3", "fg": "#854D0E"},
    "transition_metal": {"zh": "过渡金属", "bg": "#E0E7FF", "fg": "#3730A3"},
    "post_transition": {"zh": "主族金属", "bg": "#D1FAE5", "fg": "#065F46"},
    "lanthanide": {"zh": "镧系元素", "bg": "#FCE7F3", "fg": "#9D174D"},
    "actinide": {"zh": "锕系元素", "bg": "#FAE8FF", "fg": "#86198F"},
}

# (Z, symbol, zh_name, en_name, grid_row, grid_col, category, electronegativity, oxidation_states, e_config)
# Grid rows 1..7 are main table; rows 9 (La-Lu) & 10 (Ac-Lr) are f-block rows at cols 4..18.
_ELEMENTS_RAW: Tuple[Tuple[int, str, str, str, int, int, str, Optional[float], str, str], ...] = (
    (1, "H", "氢", "Hydrogen", 1, 1, "nonmetal", 2.20, "-1, +1", "1s1"),
    (2, "He", "氦", "Helium", 1, 18, "noble_gas", None, "0", "1s2"),
    (3, "Li", "锂", "Lithium", 2, 1, "alkali_metal", 0.98, "+1", "[He] 2s1"),
    (4, "Be", "铍", "Beryllium", 2, 2, "alkaline_earth", 1.57, "+2", "[He] 2s2"),
    (5, "B", "硼", "Boron", 2, 13, "metalloid", 2.04, "+3", "[He] 2s2 2p1"),
    (6, "C", "碳", "Carbon", 2, 14, "nonmetal", 2.55, "-4, +2, +4", "[He] 2s2 2p2"),
    (7, "N", "氮", "Nitrogen", 2, 15, "nonmetal", 3.04, "-3, +3, +5", "[He] 2s2 2p3"),
    (8, "O", "氧", "Oxygen", 2, 16, "nonmetal", 3.44, "-2", "[He] 2s2 2p4"),
    (9, "F", "氟", "Fluorine", 2, 17, "halogen", 3.98, "-1", "[He] 2s2 2p5"),
    (10, "Ne", "氖", "Neon", 2, 18, "noble_gas", None, "0", "[He] 2s2 2p6"),
    (11, "Na", "钠", "Sodium", 3, 1, "alkali_metal", 0.93, "+1", "[Ne] 3s1"),
    (12, "Mg", "镁", "Magnesium", 3, 2, "alkaline_earth", 1.31, "+2", "[Ne] 3s2"),
    (13, "Al", "铝", "Aluminium", 3, 13, "post_transition", 1.61, "+3", "[Ne] 3s2 3p1"),
    (14, "Si", "硅", "Silicon", 3, 14, "metalloid", 1.90, "-4, +4", "[Ne] 3s2 3p2"),
    (15, "P", "磷", "Phosphorus", 3, 15, "nonmetal", 2.19, "-3, +3, +5", "[Ne] 3s2 3p3"),
    (16, "S", "硫", "Sulfur", 3, 16, "nonmetal", 2.58, "-2, +4, +6", "[Ne] 3s2 3p4"),
    (17, "Cl", "氯", "Chlorine", 3, 17, "halogen", 3.16, "-1, +1, +3, +5, +7", "[Ne] 3s2 3p5"),
    (18, "Ar", "氩", "Argon", 3, 18, "noble_gas", None, "0", "[Ne] 3s2 3p6"),
    (19, "K", "钾", "Potassium", 4, 1, "alkali_metal", 0.82, "+1", "[Ar] 4s1"),
    (20, "Ca", "钙", "Calcium", 4, 2, "alkaline_earth", 1.00, "+2", "[Ar] 4s2"),
    (21, "Sc", "钪", "Scandium", 4, 3, "transition_metal", 1.36, "+3", "[Ar] 3d1 4s2"),
    (22, "Ti", "钛", "Titanium", 4, 4, "transition_metal", 1.54, "+2, +3, +4", "[Ar] 3d2 4s2"),
    (23, "V", "钒", "Vanadium", 4, 5, "transition_metal", 1.63, "+2, +3, +4, +5", "[Ar] 3d3 4s2"),
    (24, "Cr", "铬", "Chromium", 4, 6, "transition_metal", 1.66, "+2, +3, +6", "[Ar] 3d5 4s1"),
    (25, "Mn", "锰", "Manganese", 4, 7, "transition_metal", 1.55, "+2, +4, +7", "[Ar] 3d5 4s2"),
    (26, "Fe", "铁", "Iron", 4, 8, "transition_metal", 1.83, "+2, +3", "[Ar] 3d6 4s2"),
    (27, "Co", "钴", "Cobalt", 4, 9, "transition_metal", 1.88, "+2, +3", "[Ar] 3d7 4s2"),
    (28, "Ni", "镍", "Nickel", 4, 10, "transition_metal", 1.91, "0, +2, +3", "[Ar] 3d8 4s2"),
    (29, "Cu", "铜", "Copper", 4, 11, "transition_metal", 1.90, "+1, +2", "[Ar] 3d10 4s1"),
    (30, "Zn", "锌", "Zinc", 4, 12, "transition_metal", 1.65, "+2", "[Ar] 3d10 4s2"),
    (31, "Ga", "镓", "Gallium", 4, 13, "post_transition", 1.81, "+3", "[Ar] 3d10 4s2 4p1"),
    (32, "Ge", "锗", "Germanium", 4, 14, "metalloid", 2.01, "+2, +4", "[Ar] 3d10 4s2 4p2"),
    (33, "As", "砷", "Arsenic", 4, 15, "metalloid", 2.18, "-3, +3, +5", "[Ar] 3d10 4s2 4p3"),
    (34, "Se", "硒", "Selenium", 4, 16, "nonmetal", 2.55, "-2, +4, +6", "[Ar] 3d10 4s2 4p4"),
    (35, "Br", "溴", "Bromine", 4, 17, "halogen", 2.96, "-1, +1, +5", "[Ar] 3d10 4s2 4p5"),
    (36, "Kr", "氪", "Krypton", 4, 18, "noble_gas", 3.00, "0, +2", "[Ar] 3d10 4s2 4p6"),
    (37, "Rb", "铷", "Rubidium", 5, 1, "alkali_metal", 0.82, "+1", "[Kr] 5s1"),
    (38, "Sr", "锶", "Strontium", 5, 2, "alkaline_earth", 0.95, "+2", "[Kr] 5s2"),
    (39, "Y", "钇", "Yttrium", 5, 3, "transition_metal", 1.22, "+3", "[Kr] 4d1 5s2"),
    (40, "Zr", "锆", "Zirconium", 5, 4, "transition_metal", 1.33, "+4", "[Kr] 4d2 5s2"),
    (41, "Nb", "铌", "Niobium", 5, 5, "transition_metal", 1.60, "+5", "[Kr] 4d4 5s1"),
    (42, "Mo", "钼", "Molybdenum", 5, 6, "transition_metal", 2.16, "+4, +6", "[Kr] 4d5 5s1"),
    (43, "Tc", "锝", "Technetium", 5, 7, "transition_metal", 1.90, "+4, +7", "[Kr] 4d5 5s2"),
    (44, "Ru", "钌", "Ruthenium", 5, 8, "transition_metal", 2.20, "+2, +3, +4, +8", "[Kr] 4d7 5s1"),
    (45, "Rh", "铑", "Rhodium", 5, 9, "transition_metal", 2.28, "+1, +3", "[Kr] 4d8 5s1"),
    (46, "Pd", "钯", "Palladium", 5, 10, "transition_metal", 2.20, "0, +2, +4", "[Kr] 4d10"),
    (47, "Ag", "银", "Silver", 5, 11, "transition_metal", 1.93, "+1", "[Kr] 4d10 5s1"),
    (48, "Cd", "镉", "Cadmium", 5, 12, "transition_metal", 1.69, "+2", "[Kr] 4d10 5s2"),
    (49, "In", "铟", "Indium", 5, 13, "post_transition", 1.78, "+1, +3", "[Kr] 4d10 5s2 5p1"),
    (50, "Sn", "锡", "Tin", 5, 14, "post_transition", 1.96, "+2, +4", "[Kr] 4d10 5s2 5p2"),
    (51, "Sb", "锑", "Antimony", 5, 15, "metalloid", 2.05, "-3, +3, +5", "[Kr] 4d10 5s2 5p3"),
    (52, "Te", "碲", "Tellurium", 5, 16, "metalloid", 2.10, "-2, +4, +6", "[Kr] 4d10 5s2 5p4"),
    (53, "I", "碘", "Iodine", 5, 17, "halogen", 2.66, "-1, +1, +3, +5, +7", "[Kr] 4d10 5s2 5p5"),
    (54, "Xe", "氙", "Xenon", 5, 18, "noble_gas", 2.60, "0, +2, +4, +6", "[Kr] 4d10 5s2 5p6"),
    (55, "Cs", "铯", "Cesium", 6, 1, "alkali_metal", 0.79, "+1", "[Xe] 6s1"),
    (56, "Ba", "钡", "Barium", 6, 2, "alkaline_earth", 0.89, "+2", "[Xe] 6s2"),
    # Lanthanides (57-71) -> row 9, cols 4..18
    (57, "La", "镧", "Lanthanum", 9, 4, "lanthanide", 1.10, "+3", "[Xe] 5d1 6s2"),
    (58, "Ce", "铈", "Cerium", 9, 5, "lanthanide", 1.12, "+3, +4", "[Xe] 4f1 5d1 6s2"),
    (59, "Pr", "镨", "Praseodymium", 9, 6, "lanthanide", 1.13, "+3", "[Xe] 4f3 6s2"),
    (60, "Nd", "钕", "Neodymium", 9, 7, "lanthanide", 1.14, "+3", "[Xe] 4f4 6s2"),
    (61, "Pm", "钷", "Promethium", 9, 8, "lanthanide", 1.13, "+3", "[Xe] 4f5 6s2"),
    (62, "Sm", "钐", "Samarium", 9, 9, "lanthanide", 1.17, "+2, +3", "[Xe] 4f6 6s2"),
    (63, "Eu", "铕", "Europium", 9, 10, "lanthanide", 1.20, "+2, +3", "[Xe] 4f7 6s2"),
    (64, "Gd", "钆", "Gadolinium", 9, 11, "lanthanide", 1.20, "+3", "[Xe] 4f7 5d1 6s2"),
    (65, "Tb", "铽", "Terbium", 9, 12, "lanthanide", 1.20, "+3", "[Xe] 4f9 6s2"),
    (66, "Dy", "镝", "Dysprosium", 9, 13, "lanthanide", 1.22, "+3", "[Xe] 4f10 6s2"),
    (67, "Ho", "钬", "Holmium", 9, 14, "lanthanide", 1.23, "+3", "[Xe] 4f11 6s2"),
    (68, "Er", "铒", "Erbium", 9, 15, "lanthanide", 1.24, "+3", "[Xe] 4f12 6s2"),
    (69, "Tm", "铥", "Thulium", 9, 16, "lanthanide", 1.25, "+3", "[Xe] 4f13 6s2"),
    (70, "Yb", "镱", "Ytterbium", 9, 17, "lanthanide", 1.10, "+2, +3", "[Xe] 4f14 6s2"),
    (71, "Lu", "镥", "Lutetium", 9, 18, "lanthanide", 1.27, "+3", "[Xe] 4f14 5d1 6s2"),
    (72, "Hf", "铪", "Hafnium", 6, 4, "transition_metal", 1.30, "+4", "[Xe] 4f14 5d2 6s2"),
    (73, "Ta", "钽", "Tantalum", 6, 5, "transition_metal", 1.50, "+5", "[Xe] 4f14 5d3 6s2"),
    (74, "W", "钨", "Tungsten", 6, 6, "transition_metal", 2.36, "+4, +6", "[Xe] 4f14 5d4 6s2"),
    (75, "Re", "铼", "Rhenium", 6, 7, "transition_metal", 1.90, "+4, +7", "[Xe] 4f14 5d5 6s2"),
    (76, "Os", "锇", "Osmium", 6, 8, "transition_metal", 2.20, "+4, +8", "[Xe] 4f14 5d6 6s2"),
    (77, "Ir", "铱", "Iridium", 6, 9, "transition_metal", 2.20, "+1, +3, +4", "[Xe] 4f14 5d7 6s2"),
    (78, "Pt", "铂", "Platinum", 6, 10, "transition_metal", 2.28, "0, +2, +4", "[Xe] 4f14 5d9 6s1"),
    (79, "Au", "金", "Gold", 6, 11, "transition_metal", 2.54, "+1, +3", "[Xe] 4f14 5d10 6s1"),
    (80, "Hg", "汞", "Mercury", 6, 12, "transition_metal", 2.00, "+1, +2", "[Xe] 4f14 5d10 6s2"),
    (81, "Tl", "铊", "Thallium", 6, 13, "post_transition", 1.62, "+1, +3", "[Xe] 4f14 5d10 6s2 6p1"),
    (82, "Pb", "铅", "Lead", 6, 14, "post_transition", 2.33, "+2, +4", "[Xe] 4f14 5d10 6s2 6p2"),
    (83, "Bi", "铋", "Bismuth", 6, 15, "post_transition", 2.02, "+3, +5", "[Xe] 4f14 5d10 6s2 6p3"),
    (84, "Po", "钋", "Polonium", 6, 16, "post_transition", 2.00, "+2, +4", "[Xe] 4f14 5d10 6s2 6p4"),
    (85, "At", "砹", "Astatine", 6, 17, "halogen", 2.20, "-1, +1", "[Xe] 4f14 5d10 6s2 6p5"),
    (86, "Rn", "氡", "Radon", 6, 18, "noble_gas", None, "0", "[Xe] 4f14 5d10 6s2 6p6"),
    (87, "Fr", "钫", "Francium", 7, 1, "alkali_metal", 0.70, "+1", "[Rn] 7s1"),
    (88, "Ra", "镭", "Radium", 7, 2, "alkaline_earth", 0.90, "+2", "[Rn] 7s2"),
    # Actinides (89-103) -> row 10, cols 4..18
    (89, "Ac", "锕", "Actinium", 10, 4, "actinide", 1.10, "+3", "[Rn] 6d1 7s2"),
    (90, "Th", "钍", "Thorium", 10, 5, "actinide", 1.30, "+4", "[Rn] 6d2 7s2"),
    (91, "Pa", "镤", "Protactinium", 10, 6, "actinide", 1.50, "+5", "[Rn] 5f2 6d1 7s2"),
    (92, "U", "铀", "Uranium", 10, 7, "actinide", 1.38, "+4, +6", "[Rn] 5f3 6d1 7s2"),
    (93, "Np", "镎", "Neptunium", 10, 8, "actinide", 1.36, "+5", "[Rn] 5f4 6d1 7s2"),
    (94, "Pu", "钚", "Plutonium", 10, 9, "actinide", 1.28, "+4", "[Rn] 5f6 7s2"),
    (95, "Am", "镅", "Americium", 10, 10, "actinide", 1.30, "+3", "[Rn] 5f7 7s2"),
    (96, "Cm", "锔", "Curium", 10, 11, "actinide", 1.30, "+3", "[Rn] 5f7 6d1 7s2"),
    (97, "Bk", "锫", "Berkelium", 10, 12, "actinide", 1.30, "+3", "[Rn] 5f9 7s2"),
    (98, "Cf", "锎", "Californium", 10, 13, "actinide", 1.30, "+3", "[Rn] 5f10 7s2"),
    (99, "Es", "锿", "Einsteinium", 10, 14, "actinide", 1.30, "+3", "[Rn] 5f11 7s2"),
    (100, "Fm", "镄", "Fermium", 10, 15, "actinide", 1.30, "+3", "[Rn] 5f12 7s2"),
    (101, "Md", "钔", "Mendelevium", 10, 16, "actinide", 1.30, "+3", "[Rn] 5f13 7s2"),
    (102, "No", "锘", "Nobelium", 10, 17, "actinide", 1.30, "+2, +3", "[Rn] 5f14 7s2"),
    (103, "Lr", "铹", "Lawrencium", 10, 18, "actinide", 1.30, "+3", "[Rn] 5f14 7s2 7p1"),
    (104, "Rf", "𬬻", "Rutherfordium", 7, 4, "transition_metal", None, "+4", "[Rn] 5f14 6d2 7s2"),
    (105, "Db", "𬭊", "Dubnium", 7, 5, "transition_metal", None, "+5", "[Rn] 5f14 6d3 7s2"),
    (106, "Sg", "𬭳", "Seaborgium", 7, 6, "transition_metal", None, "+6", "[Rn] 5f14 6d4 7s2"),
    (107, "Bh", "𬭛", "Bohrium", 7, 7, "transition_metal", None, "+7", "[Rn] 5f14 6d5 7s2"),
    (108, "Hs", "𬭶", "Hassium", 7, 8, "transition_metal", None, "+8", "[Rn] 5f14 6d6 7s2"),
    (109, "Mt", "鿏", "Meitnerium", 7, 9, "transition_metal", None, "-", "[Rn] 5f14 6d7 7s2"),
    (110, "Ds", "𫟼", "Darmstadtium", 7, 10, "transition_metal", None, "-", "[Rn] 5f14 6d8 7s2"),
    (111, "Rg", "𬬭", "Roentgenium", 7, 11, "transition_metal", None, "-", "[Rn] 5f14 6d9 7s2"),
    (112, "Cn", "鿔", "Copernicium", 7, 12, "transition_metal", None, "+2", "[Rn] 5f14 6d10 7s2"),
    (113, "Nh", "鿭", "Nihonium", 7, 13, "post_transition", None, "+1", "[Rn] 5f14 6d10 7s2 7p1"),
    (114, "Fl", "𫓧", "Flerovium", 7, 14, "post_transition", None, "+2", "[Rn] 5f14 6d10 7s2 7p2"),
    (115, "Mc", "镆", "Moscovium", 7, 15, "post_transition", None, "+1, +3", "[Rn] 5f14 6d10 7s2 7p3"),
    (116, "Lv", "𫟷", "Livermorium", 7, 16, "post_transition", None, "+2", "[Rn] 5f14 6d10 7s2 7p4"),
    (117, "Ts", "鿬", "Tennessine", 7, 17, "halogen", None, "-1, +1", "[Rn] 5f14 6d10 7s2 7p5"),
    (118, "Og", "鿫", "Oganesson", 7, 18, "noble_gas", None, "0", "[Rn] 5f14 6d10 7s2 7p6"),
)

_BUILT_ELEMENTS: Optional[List[Dict[str, Any]]] = None


def _ensure_table() -> List[Dict[str, Any]]:
    global _BUILT_ELEMENTS
    if _BUILT_ELEMENTS is not None:
        return _BUILT_ELEMENTS
    pt = Chem.GetPeriodicTable()
    out: List[Dict[str, Any]] = []
    for z, sym, zh, en, row, col, cat, eneg, ox, cfg in _ELEMENTS_RAW:
        try:
            aw = round(float(pt.GetAtomicWeight(z)), 4)
        except Exception:
            aw = float(z) * 2.0
        try:
            iso = round(float(pt.GetMostCommonIsotopeMass(z)), 4)
        except Exception:
            iso = aw
        try:
            cov_r = round(float(pt.GetRcovalent(z)), 2)
        except Exception:
            cov_r = None
        cat_info = ELEMENT_CATEGORIES.get(cat, {"zh": cat, "bg": "#F1F5F9", "fg": "#0F172A"})
        out.append(
            {
                "number": z,
                "symbol": sym,
                "zh_name": zh,
                "en_name": en,
                "period": 6 if 57 <= z <= 71 else (7 if 89 <= z <= 103 else row),
                "group": col if row <= 7 else None,
                "grid_row": row,
                "grid_col": col,
                "category": cat,
                "category_zh": cat_info["zh"],
                "bg": cat_info["bg"],
                "fg": cat_info["fg"],
                "atomic_weight": aw,
                "exact_mass": iso,
                "covalent_radius": cov_r,
                "electronegativity": eneg,
                "oxidation_states": ox,
                "electron_config": cfg,
            }
        )
    _BUILT_ELEMENTS = out
    return _BUILT_ELEMENTS


def get_periodic_table(
    *,
    category: Optional[str] = None,
    query: str = "",
) -> Dict[str, Any]:
    """Return all 118 elements (or filtered subset) with IUPAC atomic weights and grid coordinates."""
    rows = _ensure_table()
    cat = str(category or "").strip().lower()
    q = str(query or "").strip().lower()
    filtered: List[Dict[str, Any]] = []
    for el in rows:
        if cat and el["category"] != cat and el["category_zh"] != cat:
            continue
        if q:
            hay = f"{el['number']} {el['symbol']} {el['zh_name']} {el['en_name']} {el['category_zh']}".lower()
            if q not in hay:
                continue
        filtered.append(dict(el))
    return {
        "ok": True,
        "count": len(filtered),
        "categories": ELEMENT_CATEGORIES,
        "elements": filtered,
    }


def lookup_element(query: Union[int, str]) -> Dict[str, Any]:
    """Look up an element by atomic number (46), symbol ('Pd'), Chinese name ('钯'), or English name ('Palladium')."""
    rows = _ensure_table()
    if isinstance(query, int):
        for el in rows:
            if el["number"] == query:
                return {"ok": True, **el}
        return {"ok": False, "error": f"Unknown atomic number: {query}"}
    s = str(query or "").strip()
    if not s:
        return {"ok": False, "error": "Empty element query."}
    if s.isdigit():
        return lookup_element(int(s))
    low = s.lower()
    for el in rows:
        if el["symbol"].lower() == low or el["zh_name"] == s or el["en_name"].lower() == low:
            return {"ok": True, **el}
    return {"ok": False, "error": f"Element '{s}' not found."}
