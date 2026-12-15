"""Visual Template Gallery generator for ChemSmith (multimodal agent & chemist visual lookup).

Renders high-resolution grid galleries where every cell shows the real engine output
alongside the exact copy-paste one-line ``Mol.stamp(...)`` / ``Mol.decorate(...)`` call.
"""

from __future__ import annotations

import os
import tempfile
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple, Union

from .canvas import Canvas
from .mol import Mol

GALLERY_FILENAMES: Tuple[str, str] = (
    "gallery_sugar_intermediates.png",
    "gallery_templates_and_decorations.png",
)


def _builtin_gallery_dir() -> Path:
    return Path(__file__).resolve().parents[1] / "assets" / "gallery"


def _default_cache_gallery_dir() -> Path:
    home = os.environ.get("CHEMSMITH_HOME")
    if home:
        return Path(home).expanduser() / "gallery"
    return Path.home() / ".chemsmith" / "gallery"


def _sugar_intermediates_specs() -> List[Dict[str, Any]]:
    return [
        {
            "title": "1. Generic 4C1 Donor",
            "code": 'Mol.stamp("generic_pyranose_4c1", c1="OABz", c1_dir="wavy")',
            "build": lambda: Mol.stamp("generic_pyranose_4c1", c1="OABz", c1_dir="wavy"),
        },
        {
            "title": "2. Generic exo-Glycal",
            "code": 'Mol.stamp("generic_exo_glycal")',
            "build": lambda: Mol.stamp("generic_exo_glycal"),
        },
        {
            "title": "3. Generic 1,2-endo-Glycal",
            "code": 'Mol.stamp("generic_endo_glycal")',
            "build": lambda: Mol.stamp("generic_endo_glycal"),
        },
        {
            "title": "4. 4H3 Half-Chair Oxocarbenium",
            "code": 'Mol.stamp("generic_4h3_oxo")',
            "build": lambda: Mol.stamp("generic_4h3_oxo"),
        },
        {
            "title": "5. Tertiary 4H3 Oxo (C1-CH2E)",
            "code": 'Mol.stamp("generic_4h3_oxo", c1="CH2E")',
            "build": lambda: Mol.stamp("generic_4h3_oxo", c1="CH2E"),
        },
        {
            "title": "6. L-Series 3H4 Oxocarbenium",
            "code": 'Mol.stamp("generic_3h4_oxo")',
            "build": lambda: Mol.stamp("generic_3h4_oxo"),
        },
        {
            "title": "7. Side-on 4H3 (Woerpel)",
            "code": 'Mol.stamp("generic_4h3_sideon_oxo")',
            "build": lambda: Mol.stamp("generic_4h3_sideon_oxo"),
        },
        {
            "title": "8. Furanose 3E Oxocarbenium",
            "code": 'Mol.stamp("generic_furanose_oxo")',
            "build": lambda: Mol.stamp("generic_furanose_oxo"),
        },
        {
            "title": "9. Anomeric C1 Radical",
            "code": 'Mol.stamp("generic_c1_radical")',
            "build": lambda: Mol.stamp("generic_c1_radical"),
        },
        {
            "title": "10. Tertiary C1 Radical (CH2E)",
            "code": 'Mol.stamp("generic_c1_radical", c1="CH2E")',
            "build": lambda: Mol.stamp("generic_c1_radical", c1="CH2E"),
        },
        {
            "title": "11. Anomeric C1 Carbene",
            "code": 'Mol.stamp("generic_c1_carbene")',
            "build": lambda: Mol.stamp("generic_c1_carbene"),
        },
        {
            "title": "12. Truncated Haworth Oxo",
            "code": 'Mol.stamp("generic_haworth_oxo", c1="CH2E")',
            "build": lambda: Mol.stamp("generic_haworth_oxo", c1="CH2E"),
        },
    ]


def _templates_and_decorations_specs() -> List[Dict[str, Any]]:
    return [
        {
            "title": "1. alpha-D-Glcp (4C1, tetra-Bn)",
            "code": 'Mol.stamp("alpha-D-Glcp", pg="Bn", subs={"C1":"OMe"})',
            "build": lambda: Mol.stamp("alpha-D-Glcp", pg="Bn", subs={"C1": "OMe"}),
        },
        {
            "title": "2. alpha-L-Rhap (1C4, tri-Ac)",
            "code": 'Mol.stamp("alpha-L-Rhap", pg="Ac", subs={"C1":"SPh"})',
            "build": lambda: Mol.stamp("alpha-L-Rhap", pg="Ac", subs={"C1": "SPh"}),
        },
        {
            "title": "3. alpha-D-Neu5Ac (2C5)",
            "code": 'Mol.stamp("alpha-D-Neu5Ac", subs={"C1":"CO2Me","C2":"SPh"})',
            "build": lambda: Mol.stamp("alpha-D-Neu5Ac", subs={"C1": "CO2Me", "C2": "SPh"}),
        },
        {
            "title": "4. beta-D-Ribf (Haworth, Bz)",
            "code": 'Mol.stamp("beta-D-Ribf", pg="Bz", subs={"C1":"OMe"})',
            "build": lambda: Mol.stamp("beta-D-Ribf", pg="Bz", subs={"C1": "OMe"}),
        },
        {
            "title": "5. Concrete 4H3 Oxo (tetra-Bn)",
            "code": 'Mol.stamp("oxo_4h3", pg="Bn")',
            "build": lambda: Mol.stamp("oxo_4h3", pg="Bn"),
        },
        {
            "title": "6. Chair-Direct 4C1 Oxo (Bn)",
            "code": 'Mol.stamp("oxo_chair_4c1", pg="Bn")',
            "build": lambda: Mol.stamp("oxo_chair_4c1", pg="Bn"),
        },
        {
            "title": "7. 1,2-Orthoester (4C1)",
            "code": 'Mol.stamp("1,2_orthoester")',
            "build": lambda: Mol.stamp("1,2_orthoester"),
        },
        {
            "title": "8. 4,6-O-Benzylidene Sugar",
            "code": 'Mol.stamp("4,6_benzylidene")',
            "build": lambda: Mol.stamp("4,6_benzylidene"),
        },
        {
            "title": "9. Estrane (Steroid Core)",
            "code": 'Mol.stamp("estrane")',
            "build": lambda: Mol.stamp("estrane"),
        },
        {
            "title": "10. Adamantane Cage",
            "code": 'Mol.stamp("adamantane")',
            "build": lambda: Mol.stamp("adamantane"),
        },
        {
            "title": "11. Double-Lobe pShaded + Radical",
            "code": 'mol.decorate("C1", "p_shaded").decorate("C1", "radical")',
            "build": lambda: Mol.stamp("generic_pyranose_4c1")
            .decorate("C1", "p_shaded", pos="down_right")
            .decorate("C1", "radical", pos="right"),
        },
        {
            "title": "12. Empty Orbital + LonePair",
            "code": 'mol.decorate("C1", "lobe").decorate("C1", "lone_pair")',
            "build": lambda: Mol.stamp("generic_pyranose_4c1")
            .decorate("C1", "lobe", pos="right")
            .decorate("C1", "lone_pair", pos="down"),
        },
    ]


def _render_gallery_sheet(
    *,
    filename: str,
    header: str,
    subtitle: str,
    entries: List[Dict[str, Any]],
    out_dir: Path,
    cell_w: float,
    cell_h: float,
    cols: int = 4,
    width_px: int = 2600,
    emit_cdxml: bool = False,
) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    gap_x = 18.0
    gap_y = 18.0
    pad_l = 24.0
    top_y = 66.0
    total_w = cols * cell_w + (cols - 1) * gap_x

    cv = Canvas(preset="paper", use_local_prefs=False)
    cv.text(
        header,
        at=(pad_l, 24.0),
        just="Left",
        size=16.5,
        bold=True,
        color="#0F172A",
        literal=True,
    )
    cv.text(
        subtitle,
        at=(pad_l, 45.0),
        just="Left",
        size=10.5,
        color="#475569",
        literal=True,
    )

    entry_summaries: List[Dict[str, str]] = []
    for idx, spec in enumerate(entries):
        r, c = divmod(idx, cols)
        x0 = pad_l + c * (cell_w + gap_x)
        y0 = top_y + r * (cell_h + gap_y)
        x1 = x0 + cell_w
        y1 = y0 + cell_h
        cx = 0.5 * (x0 + x1)

        cv.box(
            bounds=(x0, y0, x1, y1),
            fill="#F8FAFC",
            border="#CBD5E1",
            line_width=0.9,
            rounded=True,
            corner_radius=450.0,
            layer="background",
        )
        cv.text(
            spec["title"],
            at=(x0 + 10.0, y0 + 18.0),
            just="Left",
            size=10.5,
            bold=True,
            color="#1E293B",
            literal=True,
        )

        mol: Mol = spec["build"]()
        # Center molecule strictly by its true visual_bbox inside the card bay (between title and code line)
        mol_cy = y0 + 26.0 + 0.5 * (cell_h - 50.0)
        cv.place(mol, align_cx=cx, align_y=mol_cy)

        code_str = str(spec["code"])
        code_sz = 8.4 if len(code_str) > 48 else (9.0 if len(code_str) > 38 else 9.5)
        cv.text(
            code_str,
            at=(cx, y1 - 11.0),
            just="Center",
            size=code_sz,
            color="#1D4ED8",
            literal=True,
        )
        entry_summaries.append({"title": str(spec["title"]), "code": code_str})

    png_path = out_dir / filename
    cdxml_path = out_dir / (Path(filename).stem + ".cdxml")
    if emit_cdxml:
        res = cv.save(cdxml_path, emit_cdx=False, emit_png=True, width_px=width_px, margin_pt=18.0, margin_px=28)
        actual_png = Path(res["png"])
    else:
        with tempfile.TemporaryDirectory(prefix="chemsmith_gallery_") as tmpd:
            tmp_cdxml = Path(tmpd) / (Path(filename).stem + ".cdxml")
            res = cv.save(tmp_cdxml, emit_cdx=False, emit_png=True, width_px=width_px, margin_pt=18.0, margin_px=28)
            tmp_png = Path(res["png"])
            png_path.write_bytes(tmp_png.read_bytes())
            actual_png = png_path

    out_item: Dict[str, Any] = {
        "name": Path(filename).stem,
        "title": header,
        "png": str(actual_png.resolve()),
        "gate2": res.get("gate2"),
        "entries": entry_summaries,
    }
    if emit_cdxml:
        out_item["cdxml"] = str(cdxml_path.resolve())
    return out_item


def generate_template_gallery(
    out_dir: Optional[Union[str, Path]] = None,
    *,
    width_px: int = 2600,
    emit_cdxml: bool = False,
) -> Dict[str, Any]:
    """Render both Visual Template Gallery PNG sheets and return paths, copy-paste codes, and Gate 2 summaries."""
    target_dir = Path(out_dir).expanduser() if out_dir is not None else _default_cache_gallery_dir()
    sheet1 = _render_gallery_sheet(
        filename=GALLERY_FILENAMES[0],
        header="ChemSmith Visual Template Gallery — 1. Generic (OPG)n Skeletons & Reactive Intermediates",
        subtitle="Inspect visually and copy any one-line Mol.stamp(...) call below directly into Workbench or draw_workbench.",
        entries=_sugar_intermediates_specs(),
        out_dir=target_dir,
        cell_w=278.0,
        cell_h=178.0,
        cols=4,
        width_px=width_px,
        emit_cdxml=emit_cdxml,
    )
    sheet2 = _render_gallery_sheet(
        filename=GALLERY_FILENAMES[1],
        header="ChemSmith Visual Template Gallery — 2. Sugar Truth, Organic Scaffolds & Native Orbitals",
        subtitle="21 PubChem-verified sugars + concrete protecting groups (pg='Bn'|'Ac'|'Bz') + native Symbol/Orbital decorations.",
        entries=_templates_and_decorations_specs(),
        out_dir=target_dir,
        cell_w=286.0,
        cell_h=228.0,
        cols=4,
        width_px=width_px,
        emit_cdxml=emit_cdxml,
    )
    return {
        "ok": True,
        "gallery_dir": str(target_dir.resolve()),
        "images": [sheet1, sheet2],
        "usage_hint": (
            "Multimodal agents: inspect these PNG gallery sheets with read_file before drawing so you can "
            "visually pick native conformers (4H3/3H4/4H3_sideon/3E), generic (OPG)n skeletons, and one-line "
            "Mol.stamp(...) / Mol.decorate(...) calls instead of hand-building rings."
        ),
    }


def get_builtin_gallery_paths(*, ensure_exists: bool = True) -> Dict[str, Any]:
    """Return local absolute paths to ChemSmith's pre-rendered Visual Template Gallery PNGs (auto-building if missing)."""
    builtin_dir = _builtin_gallery_dir()
    builtin_files = [builtin_dir / fn for fn in GALLERY_FILENAMES]
    if all(p.is_file() for p in builtin_files):
        specs_all = (_sugar_intermediates_specs(), _templates_and_decorations_specs())
        titles = (
            "Generic (OPG)n Skeletons & Reactive Intermediates",
            "Sugar Truth, Organic Scaffolds & Native Orbitals",
        )
        return {
            "ok": True,
            "source": "builtin",
            "gallery_dir": str(builtin_dir.resolve()),
            "images": [
                {
                    "name": p.stem,
                    "title": t,
                    "png": str(p.resolve()),
                    "entries": [{"title": str(s["title"]), "code": str(s["code"])} for s in sp_list],
                }
                for p, t, sp_list in zip(builtin_files, titles, specs_all)
            ],
            "usage_hint": (
                "Multimodal agents: call read_file on these PNG gallery paths before drawing to visually pick "
                "native conformers, generic (OPG)n skeletons, and copy-paste Mol.stamp(...) / Mol.decorate(...) calls."
            ),
        }

    cache_dir = _default_cache_gallery_dir()
    cache_files = [cache_dir / fn for fn in GALLERY_FILENAMES]
    if all(p.is_file() for p in cache_files):
        specs_all = (_sugar_intermediates_specs(), _templates_and_decorations_specs())
        titles = (
            "Generic (OPG)n Skeletons & Reactive Intermediates",
            "Sugar Truth, Organic Scaffolds & Native Orbitals",
        )
        return {
            "ok": True,
            "source": "cache",
            "gallery_dir": str(cache_dir.resolve()),
            "images": [
                {
                    "name": p.stem,
                    "title": t,
                    "png": str(p.resolve()),
                    "entries": [{"title": str(s["title"]), "code": str(s["code"])} for s in sp_list],
                }
                for p, t, sp_list in zip(cache_files, titles, specs_all)
            ],
            "usage_hint": (
                "Multimodal agents: call read_file on these PNG gallery paths before drawing to visually pick "
                "native conformers, generic (OPG)n skeletons, and copy-paste Mol.stamp(...) / Mol.decorate(...) calls."
            ),
        }

    if ensure_exists:
        gen = generate_template_gallery(cache_dir)
        gen["source"] = "generated"
        return gen

    return {
        "ok": False,
        "source": "missing",
        "gallery_dir": str(builtin_dir.resolve()),
        "images": [],
    }


__all__ = [
    "GALLERY_FILENAMES",
    "generate_template_gallery",
    "get_builtin_gallery_paths",
]
