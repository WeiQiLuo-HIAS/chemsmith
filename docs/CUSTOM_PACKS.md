# Custom Packs & Zero-Code Extensibility Guide

ChemSmith is designed so **any chemist — across organometallics, catalysis, heterocycles, medicinal chemistry, natural products, peptides, materials science, or carbohydrates — can add their own ligands, protecting groups, color palettes, ring templates, and reusable Workbench recipes with zero edits to ChemSmith core.**

All user extensions live in self-contained folders under `~/.chemsmith/packs/` (or any shared project/team directory listed in `CHEMSMITH_PACKS_DIR`). Updating ChemSmith never overwrites your packs, and you can share a pack across an entire research group by syncing one folder.

---

## 1. Folder Structure & Discovery

ChemSmith automatically discovers every enabled pack folder containing a `pack.json` manifest in:

1. Directories listed in the `CHEMSMITH_PACKS_DIR` environment variable (separated by `:` on macOS/Linux or `;` on Windows)
2. `~/.chemsmith/packs/<pack_name>/`

```text
~/.chemsmith/packs/
└── catalysis-and-medchem/
    ├── pack.json                # Required manifest (name, version, enabled)
    ├── fragments/
    │   ├── ligands.json         # Custom superatom abbreviations (auto-loaded)
    │   └── medchem_groups.json  # Multiple JSON files are merged in sorted order
    ├── styles/
    │   └── journal_palette.json # Custom style presets & color tables (auto-loaded)
    ├── templates/
    │   └── custom_rings.json    # Declarative 2D ring/scaffold coordinates
    └── recipes/
        └── cross_coupling.json  # Reusable Workbench Mol/Canvas ops blueprints
```

### Minimal `pack.json` Manifest

```json
{
  "name": "catalysis-and-medchem",
  "version": "1.0.0",
  "description": "Phosphine/NHC ligands, medicinal bioisosteres, and custom slide palette",
  "enabled": true
}
```

Set `"enabled": false` at any time to temporarily disable a pack without deleting files.

Verify discovered packs from the CLI or MCP:

```bash
chemsmith packs
```

Or via MCP: `chem_catalog(section="packs")` (with `include_user_packs: true`, the default).

---

## 2. Custom Superatom Abbreviations (`fragments/*.json`)

ChemSmith automatically collapses matching substituents in SMILES into clean ChemDraw superatom nicknames (`PPh3`, `Bpin`, `OTf`, `NHBoc`, etc.) and handles left-attachment formula reversal (`CF3` → `F3C`, `OBn` → `BnO`) and subscripts automatically.

Drop any `*.json` file into `fragments/` containing a JSON list of entries. Each entry specifies:

- `label`: Displayed nickname text (chemical digits are subscripted automatically)
- `smiles`: Attachment SMILES starting with `[*]` at the bond to the parent core
- `priority`: Higher integer wins when two abbreviations match overlapping atoms (built-in standard abbreviations span `10`–`98`; use `>= 90` for bulky ligands or specific protecting groups)
- `category`: Organizational tag (`ligand`, `protecting_group`, `bioisostere`, `linker`, `peptide`, `material`, `leaving_group`, `substituent`)
- `default_collapse` *(optional, boolean)*: Set `false` to register the group without auto-collapsing unless requested

### Cross-Discipline Examples (`fragments/custom_groups.json`)

```json
[
  {
    "label": "PCy3",
    "smiles": "[*]P(C1CCCCC1)(C1CCCCC1)C1CCCCC1",
    "priority": 92,
    "category": "ligand"
  },
  {
    "label": "XPhos",
    "smiles": "[*]P(C1CCCCC1)(C1CCCCC1)c1ccccc1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
    "priority": 96,
    "category": "ligand"
  },
  {
    "label": "IMes",
    "smiles": "[*]c1n(c2c(C)cc(C)cc2C)ccn1c1c(C)cc(C)cc1C",
    "priority": 95,
    "category": "ligand"
  },
  {
    "label": "BCP",
    "smiles": "[*]C12CC(C1)C2",
    "priority": 82,
    "category": "bioisostere"
  },
  {
    "label": "Trt",
    "smiles": "[*]C(c1ccccc1)(c1ccccc1)c1ccccc1",
    "priority": 88,
    "category": "protecting_group"
  },
  {
    "label": "DBCO",
    "smiles": "[*]C(=O)CCC(=O)N1Cc2ccccc2C#Cc2ccccc21",
    "priority": 94,
    "category": "bioconjugation"
  },
  {
    "label": "C8H17",
    "smiles": "[*]CCCCCCCC",
    "priority": 60,
    "category": "material",
    "default_collapse": false
  }
]
```

> **Override rule:** Using the same `label` as a built-in abbreviation cleanly overrides its SMILES, priority, or `default_collapse` behavior locally—no edits to ChemSmith source files required.

---

## 3. Custom Style Presets & Color Palettes (`styles/*.json`)

Drop any `*.json` file into `styles/` mapping one or more style preset names to ChemDraw geometry and color definitions. Style packs automatically merge with the built-in presets (`standard_acs`, `rsc`, `angew`, `thesis_clean`, `thesis_minimal`, `presentation`).

### Example (`styles/group_palette.json`)

```json
{
  "nat_chem_compact": {
    "name": "nat_chem_compact",
    "description": "Compact single-column journal styling with muted mineral accents",
    "ring_orientation_policy": "horizontal_only",
    "bond_length": 22.0,
    "label_size": 12.0,
    "caption_size": 10.5,
    "line_width": 1.35,
    "bold_width": 3.1,
    "bond_spacing": 17,
    "hash_spacing": 4.5,
    "margin_width": 1.85,
    "label_font_id": 3,
    "label_font_name": "Arial",
    "symbol_font_id": 7,
    "symbol_font_name": "Symbol",
    "tight_canvas": true,
    "canvas_pad_pt": 14.0,
    "colors": {
      "bg": "#FFFFFF",
      "fg": "#000000",
      "accent_blue": "#17497B",
      "accent_orange": "#B96A00",
      "accent_purple": "#5B3E8C",
      "accent_teal": "#1E6B45",
      "accent_rose": "#B83227",
      "muted_gray": "#808080",
      "optimal_red": "#B83227",
      "accent_green": "#1E6B45"
    },
    "color_indices": {
      "bg": 2,
      "fg": 3,
      "accent_blue": 4,
      "accent_orange": 5,
      "accent_purple": 6,
      "accent_teal": 7,
      "accent_rose": 8,
      "muted_gray": 9,
      "optimal_red": 10,
      "accent_green": 11
    }
  }
}
```

Use your custom preset anywhere immediately:

```bash
chemsmith draw --smiles "Brc1ccc(C#N)cc1" --style nat_chem_compact -o aryl_nitrile.cdxml
```

Or in Workbench ops, reference any custom hex color directly (`"#17497B"`, `"#B96A00"`) or built-in semantic palette names (`"blue"`, `"ochre"`, `"red"`, `"green"`, `"purple"`, `"gray"`).

---

## 4. Custom JSON Ring & Scaffold Templates (`templates/*.json`)

For perspective ring projections, bridged cages, metallacycles, macrocycles, or specialized conformers where standard 2D coordinate generation is not enough, store declarative coordinates in `BondLength` (`BL`) units (screen **y-down**, origin near ring center) inside `templates/*.json`:

### Declarative Template JSON Schema (`templates/bridged_and_macrocycles.json`)

```json
[
  {
    "name": "bicyclo_321_octanone",
    "ring_size": 8,
    "role_order": ["C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8"],
    "coords": {
      "C1": [-0.95, 0.20],
      "C2": [-0.50, 0.85],
      "C3": [0.00, 0.55],
      "C4": [0.50, 0.85],
      "C5": [0.95, 0.20],
      "C6": [0.55, -0.55],
      "C7": [-0.55, -0.55],
      "C8": [0.00, -0.15]
    },
    "bold_edges": [["C2", "C3"], ["C3", "C4"]],
    "wedge_edges": [["C1", "C2"], ["C5", "C4"]],
    "notes": "Perspective bicyclo[3.2.1]octane scaffold in BondLength units (y-down)"
  },
  {
    "name": "porphyrin_core_flat",
    "ring_size": 16,
    "role_order": [
      "N1", "N2", "N3", "N4",
      "M1", "M2", "M3", "M4"
    ],
    "coords": {
      "N1": [0.00, -1.00],
      "N2": [1.00, 0.00],
      "N3": [0.00, 1.00],
      "N4": [-1.00, 0.00],
      "M1": [1.65, -1.65],
      "M2": [1.65, 1.65],
      "M3": [-1.65, 1.65],
      "M4": [-1.65, -1.65]
    },
    "bold_edges": [],
    "wedge_edges": [],
    "notes": "Symmetric planar tetrapyrrole anchor coordinates (BL units)"
  }
]
```

### Registering Custom `RingTemplate` Entries at Runtime (Zero Core Edits)

Any script or local plugin can register JSON templates directly into ChemSmith's live `RING_TEMPLATES` registry via `register_template`:

```python
import json
from pathlib import Path
from chemsmith.scaffolds import RingTemplate, register_template

def load_custom_templates(templates_json: Path) -> list[str]:
    loaded = []
    for row in json.loads(templates_json.read_text(encoding="utf-8")):
        tpl = RingTemplate(
            name=row["name"],
            ring_size=int(row["ring_size"]),
            role_order=tuple(row["role_order"]),
            coords={k: (float(v[0]), float(v[1])) for k, v in row["coords"].items()},
            bold_edges=tuple(tuple(e) for e in row.get("bold_edges", [])),
            wedge_edges=tuple(tuple(e) for e in row.get("wedge_edges", [])),
            notes=str(row.get("notes", "")),
        )
        register_template(tpl)
        loaded.append(tpl.name)
    return loaded
```

Once registered, the template is immediately recognized by `DisplayIntent(conformer="<name>")`, `chem_catalog(section="templates")`, and `Mol.stamp(...)`.

---

## 5. Reusable Workbench `Mol` & `Canvas` Recipes (`recipes/*.json`)

For recurring figures—such as a palladium cross-coupling mechanism, a heterocyclic SAR scope row, a peptide coupling scheme, a photoredox dual-pathway diagram, or a carbohydrate glycosylation cascade—save flat JSON Workbench blueprints in `recipes/*.json`.

Each blueprint composes atomic ChemDraw operations (`stamp`, `clone`, `clear_site`, `attach`, `set_label`, `recolor`, `dim`, `show_terminal_me`, `decorate`, `flip_h`, `flip_v`, `rotate`, `place`, `step`, `bracket`, `arrow`, `curved_arrow`, `text`, `divider`, `align`, `distribute`) with exact `ring_cy` alignment and optional fixed-width locking frames (`frame_width_pt`).

### Example: Universal Catalysis / Heterocycle Scheme (`recipes/suzuki_coupling.json`)

```json
{
  "preset": "paper",
  "frame_width_pt": 480,
  "white_frame": true,
  "emit_cdx": true,
  "emit_png": true,
  "ops": [
    {"op": "stamp", "as": "aryl_br", "smiles": "COc1ccc(Br)cc1"},
    {"op": "stamp", "as": "boronic", "smiles": "OB(O)c1ccncc1"},
    {"op": "stamp", "as": "biaryl", "smiles": "COc1ccc(-c2ccncc2)cc1"},
    {"op": "recolor", "mol": "biaryl", "color": "blue"},
    {"op": "place", "mol": "aryl_br", "as": "h_sm1", "x": 0, "y": 0},
    {"op": "text", "content": "+", "right_of": "h_sm1", "align_ring_y": "h_sm1", "gap": 12, "as": "h_plus"},
    {"op": "place", "mol": "boronic", "as": "h_sm2", "right_of": "h_plus", "align_ring_y": "h_sm1", "gap": 12},
    {
      "op": "step",
      "src": "h_sm2",
      "mol": "biaryl",
      "as": "h_prod",
      "above": "Pd(OAc)_{2} (2 mol%), XPhos",
      "below": "K_{3}PO_{4}, THF/H_{2}O, 60 °C"
    },
    {"op": "text", "content": "**1a**", "below": "h_sm1", "align_cx": "h_sm1", "gap": 10},
    {"op": "text", "content": "**2a**", "below": "h_sm2", "align_cx": "h_sm2", "gap": 10},
    {"op": "text", "content": "**3a** (94%)", "below": "h_prod", "align_cx": "h_prod", "gap": 10}
  ]
}
```

### Run Any Workbench Recipe Directly via CLI, MCP, or Python

**CLI:**

```bash
chemsmith workbench ~/.chemsmith/packs/catalysis-and-medchem/recipes/suzuki_coupling.json \
  -o suzuki_coupling.cdxml \
  --preset paper \
  --frame-width-pt 480
```

**MCP (`draw_workbench`):**

```json
{
  "spec": "~/.chemsmith/packs/catalysis-and-medchem/recipes/suzuki_coupling.json",
  "out_cdxml": "suzuki_coupling.cdxml",
  "preset": "paper",
  "frame_width_pt": 480,
  "emit_cdx": true,
  "emit_png": true
}
```

**Python:**

```python
import json
from pathlib import Path
from chemsmith.workbench.ops import run_workbench_ops

spec = json.loads(
    Path("~/.chemsmith/packs/catalysis-and-medchem/recipes/suzuki_coupling.json")
    .expanduser()
    .read_text(encoding="utf-8")
)
res = run_workbench_ops(spec, out_cdxml="suzuki_coupling.cdxml")
print(res["cdxml"], res["cdx"], res["png"])
```

---

## 6. Sharing Packs Across a Team or Project

- **Project-local pack:** Commit a `.chemsmith-packs/<my-pack>/` directory inside your paper or thesis repository and set `CHEMSMITH_PACKS_DIR=./.chemsmith-packs` before running `chemsmith` or starting the MCP server.
- **Multiple roots:** Separate multiple pack directories with `:` (Linux/macOS) or `;` (Windows). Later directories override earlier ones when style names or abbreviation labels collide.
- **Encoding hygiene:** Always save all `*.json` pack files as **UTF-8 without BOM** (especially on Windows) so symbols such as `°C`, `α`, `β`, `→`, and `Δ` load cleanly across macOS, Linux, and Windows.
- **Quick sanity check:** Run `chemsmith packs` after adding or editing any pack to confirm your pack name appears in `loaded_packs`, your custom presets appear in `styles`, and `abbreviation_count` increases as expected.

---

## 7. Learned Local Preferences & Rationale-Annotated Feedback (`v0.5.1`)

ChemSmith can also learn your research group's drawing habits automatically from real micro-adjustments without touching core source files:

1. **Save reversible project documents (`.csmith.json`)** alongside `.cdxml`/`.cdx`/`.png` using `cv.save(..., emit_doc=True)`, `chemsmith workbench --emit-doc`, or MCP `draw_workbench(..., emit_doc=True)`.
2. **Reload and tweak semantically** via `Canvas.load_doc("draft.csmith.json")` or `chemsmith workbench --load-doc draft.csmith.json`.
3. **Record semantic diffs + human rationales** into `~/.chemsmith/corpus/edit_journal.jsonl` (strictly local and private; override root via `$CHEMSMITH_HOME`):
   ```bash
   chemsmith feedback \
     --before draft.csmith.json \
     --after final.csmith.json \
     --category visual_hierarchy \
     --category group_house_style \
     --note "Dim failed (N.D.) target structures in #808080 on 16:9 slides." \
     --scope local_lab_preference \
     --pin
   ```
4. **Inspect or brief active preferences** stored at `~/.chemsmith/packs/learned/preferences.json`:
   ```bash
   chemsmith prefs list
   chemsmith prefs brief --preset slide_16_9
   chemsmith prefs promote --min-count 2
   ```

Every cold-start `Canvas` / `draw_workbench` session automatically applies enabled rules from `preferences.json` (opt out anytime via `use_local_prefs=False` or `--no-local-prefs`), while `chem_catalog(section="preferences")` and `chemsmith prefs brief` give any AI agent your lab's distilled human rationales before drawing. See [`DESIGN_V051_HUMAN_IN_THE_LOOP.md`](DESIGN_V051_HUMAN_IN_THE_LOOP.md) for the full schema.
