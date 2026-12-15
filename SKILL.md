---
name: chemsmith
description: Deterministic Agent-Native ChemDraw engine for verified organic/carbohydrate structures, reaction schemes, mechanisms, catalytic cycles, stoichiometry/HRMS, and CDXML/CDX/SVG/PNG export.
cloud: false
network: []
offline_mode: true
api_keys: []
permissions:
  filesystem: read-write (output .cdxml/.cdx/.svg/.png files and ~/.dsh/chemsmith local venv during installation)
  network: none at runtime (PyPI package download during initial installation only)
retention: "none"
---

# ChemSmith

ChemSmith is an **Agent-Native ChemDraw** providing deterministic molecular geometry, stereochemistry, RDKit stoichiometry/4-decimal HRMS, and strict DTD `.cdxml`/`.cdx`/`.svg`/`.png` output.

## Scope & Workflow
- **Chemistry drawings & calculations**: Use ChemSmith for chemical structures, reaction schemes, mechanisms, catalytic cycles, and `.cdxml`/`.cdx` files (ordinary experimental data plots such as line/bar/spectra charts are unaffected). Use `chem_stoich` for MW, HRMS adducts, and yields.
- **Two routes**: Use `chem_draw` for quick single molecules or standard one-step reactions; use Python `Canvas` + `Mol` (`from chemsmith.workbench import Canvas, Mol`) or `draw_workbench` for multi-step schemes, catalytic cycles, multi-panel figures, and exact site/alignment control.
- **Built-in verification**: `chem_draw` and `draw_workbench` already execute Gate 1 (identity) + Gate 2 (geometry). When they return `ok: true`, inspect the `.png` directly—call `chem_verify` only for external `.cdxml` files or pre-draw checks.
- **On-demand catalog**: Query `chem_catalog(section=...)` instead of memorizing names: `workbench`, `templates`, `gallery` (visual PNG pickers), `styles`, `abbreviations`, `scenes`, `starters`, `playbooks`, `preferences`.

## Seven MCP Tools
1. `chem_catalog(section="all", genre="all")` — On-demand lookup of workbench ops/primitives, ring & sugar templates, visual gallery PNGs, styles, abbreviations, scenes, starters, playbooks, and learned preferences.
2. `chem_draw(...)` — Quick declarative renderer (`smiles` | `sugar_spec` | `ir` | `reactants`+`products` | `recipe`) with built-in Gate 1 + Gate 2 checks.
3. `draw_workbench(...)` — Composable Agent-ChemDraw canvas (`ops`, `preset="paper"|"thesis_a4"|"slide_16_9"`, fixed `frame_width_pt`, reversible `.csmith.json`, built-in Gate 2).
4. `chem_verify(...)` — Validate an external `.cdxml` file or pre-check `smiles`/`sugar_spec`/`ir` before drawing.
5. `chem_read(cdxml_path)` — Parse `.cdxml` back into verified `ChemIR`, SMILES, formula, and InChIKey.
6. `chem_stoich(entries, scale_mmol=None)` — Deterministic RDKit formula, MW, 4-decimal HRMS adducts, equiv/mmol/mass/volume, and yields.
7. `normalize_cdxml(input_path, ...)` — Clean external desktop ChemDraw `.cdx`/`.cdxml` (strip outer borders, unify monochrome/Arial, rescale bond length, tight-crop).

## Minimal Workbench Example
```python
from chemsmith.workbench import Canvas, Mol

cv = Canvas(preset="thesis_a4")  # or "paper" / "slide_16_9"
m1 = Mol.stamp("alpha-D-Glcp", subs={"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"})
m2 = m1.clone().clear_site("C1").attach("C1", "OEt", dir="eq")
h1 = cv.place(m1)
cv.step(h1, m2, above="Cat. (5 mol%)", below="CH2Cl2, rt")
res = cv.save("reaction.cdxml", emit_cdx=True, emit_png=True)
```

Docs: [`AI_SETUP.md`](AI_SETUP.md) · [`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md) · [`CHANGELOG.md`](CHANGELOG.md)
