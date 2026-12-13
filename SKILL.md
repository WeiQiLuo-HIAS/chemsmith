---
name: chemsmith
description: Clean-room chemistry vector drawing engine for publication-grade general organic reaction schemes, mechanisms, catalytic cycles, condition screening tables, and substrate scopes alongside stereochemical and carbohydrate scaffolds (chairs, Haworth, half-chairs, oxocarbeniums, [3.3.0] envelopes), exporting strict DTD CDXML, SVG, and PNG.
cloud: false
network: []
offline_mode: true
api_keys: []
permissions:
  filesystem: read-write (output .cdxml/.svg/.png files and ~/.dsh/chemsmith local venv during installation)
  network: none at runtime (PyPI package download during initial installation only)
retention: "none"
---

# ChemSmith Agent Skill

ChemSmith converts `SMILES`, carbohydrate `sugar_spec`, `ChemIR`, `generic_haworth`, or YAML/JSON recipes into **verified** `.cdxml`, `.svg`, and `.png` figures, computes deterministic RDKit stoichiometry, and normalizes external ChemDraw `.cdx`/`.cdxml` files. For release history see [`CHANGELOG.md`](CHANGELOG.md); for dynamic catalogs call `chem_catalog`.

## 1. Coaching Protocol (Fast-Lane vs Mentor Mode)

- **Plain chemistry language**: Speak in chemistry terms (`4C1` chair, `α/β`, `[TS]‡`, SMILES); never dump raw YAML/JSON or stack traces unless asked. Accept SMILES, screenshots/sketches, `.cdxml` files (`chem_read`), or plain-language descriptions.
- **Fast-Lane (Explicit Specs -> 0 Extra Turns)**: If the user gives SMILES, reaction equations, `.cdxml`, or explicit layout choices, call `chem_draw` immediately.
- **Mentor Mode (Vague 1-Line Requests)**: Call `chem_catalog(section="playbooks", genre=...)` (`mechanism` | `control_experiments` | `condition_screening` | `substrate_scope` | `lab_notebook`), ask 2–3 short chemistry framing questions (never hex codes or pixel margins), confirm stoichiometry/stereocenters, and render cleanly.
- **Verify & deliver**: Confirm `result["ok"] == True` (Gate 1 identity + Gate 2 geometry/hygiene), inspect the `.png`, return exact `.png` + `.cdxml` paths, and remind the user to double-check stereochemistry in ChemDraw. Onboarding a beginner? See [`AI_SETUP.md`](AI_SETUP.md), [`docs/BEGINNER_GUIDE_ZH.md`](docs/BEGINNER_GUIDE_ZH.md), and working recipes in `examples/01_*`–`examples/11_*`.

## 2. Six Converged MCP Tools

1. `chem_catalog(section="all", genre="all")` — Inspect built-in style packs, `29` ring templates, `74` superatom abbreviations, `16` scene kinds, packs, and `playbooks`.
2. `chem_draw(...)` — Render from `recipe` (path/string/dict) OR `out_cdxml` + (`smiles` | `sugar_spec` | `ir` | `generic_haworth` | `items` | `reactants`+`products` | `intent` | `kind`). Supports flat shortcuts (`title`, `subtitle`, `kind`, `style_pack`/`style`, `reagent`, `condition`, `yield`, `style_overrides`, `scaffolds`, `alkyne_dir`). Runs Gate 1 + Gate 2 before exporting `.cdxml`/`.svg`/`.png`/`.cdx`.
3. `chem_verify(...)` — Validate `smiles`/`sugar_spec`/`ir` pre-draw, or verify an existing `.cdxml` file (Gate 2 + optional Gate 1).
4. `chem_read(cdxml_path)` — Parse `.cdxml` back into verified `ChemIR`, SMILES, formula, InChIKey, and fragments.
5. `chem_stoich(entries, scale_mmol=None)` — Deterministic RDKit formula, MW, exact mass, equiv/`mol%`, mmol, mass (mg), volume (mL/uL), and theoretical/isolated yield % (alias `target_scale_mmol`). Never compute MW or yields mentally.
6. `normalize_cdxml(input_path, output_path=None, ...)` — Clean external ChemDraw `.cdx`/`.cdxml` files: strip outer slide frames, unify text color (`monochrome_text`/`monochrome_all`) and Latin font (`Arial`, preserving Symbol Greek & CJK), rescale to `target_bond_length`, tight-crop, and optionally emit `.cdx`/`.svg`/`.png`.

## 3. Multiple-Choice Menu

### Style Presets (`style_pack` / `style`)
- `thesis_minimal` — Anti-AI-clutter pure-chemistry thesis/paper mode: zero outer cards/banners, crisp `a)`/`b)` labels, open unboxed cycles, monochrome 3-line tables & scopes.
- `thesis_clean` — Tight Word-width academic manuscript style (pure Arial, 3-line tables, minimal-rule scopes, suppressed halos).
- `presentation` — High-legibility slide preset (larger labels/captions, tight canvas).
- `standard_acs` (alias `acs_1996`) | `rsc` | `angew` (alias `angewandte_compact`) | `ppt_16_9` (adds 16:9 slide frame).

### Scene Layouts (`scene.kind` — 16 Kinds)
- **Core**: `single`, `reaction` (`arrows`/`connectors`, `wrap_after`, `failed`/`cross`, `convergent_branch`), `divergent` (`branch_style`: `fork`|`y_fork`|`bracket`).
- **Tables & Cycles**: `scope_grid`, `three_line_scope`, `condition_optimization`, `catalytic_cycle` (`cycle_nodes`, `steps`, `tangential_io`).
- **Composition**: `row`, `col`, `grid` (`center_last_row`, `align_row_arrows` default `true`, `panel_header` bold tag + regular title kept in `thesis_minimal`, `show_divider: true` thin black lines honored in `thesis_minimal`), `composite` (`blocks`/`children`, `block_arrows`, `align_columns: true` locking single-step `+`/arrow columns & shared right-hand `citation` axis plus regular-weight `yield_note`), `panel_grid`, `text_card`.
- **Carbohydrate & Freeform**: `substituent_legend`, `generic_haworth` (`variant`: `donor`|`product`|`oxocarbenium`, `pg_label`, `anomeric_group`, `anomeric_bond`, `circled_charge`, `counterion`), `canvas`.
- **First-Class Markush Shorthand**: `markush_protect: "(OR)n"` (or `{label, side, bond, length_bl, color, dy_bl}`) on `intent`/`items[]`/subblocks auto-attaches crossing protecting groups before reaction spacing (`>= 16 pt` arrow clearance) and lifts bare 6-membered `O`-rings / sugar δ-lactones into `4C1` chairs.

### Ring Templates (`29` Registered) & `conformer`
- Set `conformer` on `intent`, `items[]`, or `orientations.<id>` (`oxocarbenium_conformer` is a backwards-compatible alias). Both shorthand aliases and every canonical `RING_TEMPLATES` key from `chem_catalog(section="templates")` are accepted:
  - **Pyranose chairs & glycals**: `chair_4C1`/`4C1`, `chair_1C4`/`1C4`, `half_chair_4H5`/`4H5`, `half_chair_5H4`/`5H4`.
  - **6 oxocarbenium conformer families**: `chair` (`pyranose_oxo_chair_4C1`/`1C4`), `4E` (`pyranose_oxo_4E_envelope`), `4H3_generic`/`3H4_generic` (`oxo_half_chair_4H3`/`3H4`), `4H3_sideon`/`3H4_sideon` (`pyranose_oxo_4H3_sideon`/`3H4_sideon`), `B25`/`B2,5` (`pyranose_oxo_B25_boat`), plus `generic_haworth`.
  - **Furanose**: `furanose_haworth` (`haworth`), `furanose_oxo_E3` (`E3`), `furanose_oxo_3E` (`3E`), `furanose_oxo_bicyclic_330` (`envelope_330`/`bicyclic_330`).
- **Auto scaffolds & abbreviations**: Canonical adamantane cages, IUPAC `6-6-6-5` steroids, symmetric anhydride `(R-C(=O))2O` parentheses, and `74` built-in abbreviations (`OBn`, `OBz`, `OAc`, `OTf`, `Bpin`, `CF3`, `NHTs`, `PPh3`, ...) fold and left-flip automatically (`abbreviate.expand` / `auto_fold: false` overrides).

### Substituent Spheres & Unified Legends
- `substituent_spheres` (attach to `[*]`/terminal atom via `label`, `site`/`attach_atom`/`atom`, `fill`, `radius_bl`, `bond_color`, `bond_style: "Bold"`, `style: "sshaded"|"oval"`) and `balls` (replace intact subgraph with shaded sphere + optional inline legend).
- `scene.legend`: Unified legend supporting `kind: "text_def"` (inline `G = [motif]` box) or `kind: "sphere_def"` (rounded `[sShaded Sphere] === [motif + wavy cut]` frame); `legend_box` and `substituent_legend` remain supported aliases.

## 4. Four Strong-Model Escape Hatches

1. **`style_overrides`** (`intent` / top-level `chem_draw` / recipe): Inline overrides for `bond_length`, `label_size`, `caption_size`, `line_width`, `bold_width`, `label_font_name`, `caption_font_name`, `tight_canvas`, `colors`, `minimal_thesis`, `panel_label_style`, `cycle_box_nodes`, `cycle_show_center_title`, `suppress_decorations`.
2. **`scaffolds` + `alkyne_dir` + `AtomIR(x, y)`**: Set `scaffolds: false` (or `"none"`/`"coordgen_only"`) to bypass auto-chair/Haworth/anhydride rewriting; `alkyne_dir: "auto"|"up"|"down"` controls collinear alkyne direction; pass explicit `x`/`y` 2D hints on `AtomIR` dicts.
3. **Freeform `scene.kind: "canvas"`**: Place `blocks` (`mol`/`smiles`/`sugar_spec`/`generic_haworth`/`scene`/`text`) at exact `(x_bl, y_bl)` (`anchor: "center"|"top_left"`), connect via `arrows` (`from`/`to` block indices or `from_bl`/`to_bl`), and layer `annotations` with automatic tight bounds.
4. **Generic Primitive `annotations`**: `text` (`text`, `x_bl`/`y_bl` or `target`+`offset_bl`, `size`, `bold`, `italic`, `color`, `align`), `line` (`from_bl`/`to_bl`, `color`, `width`, `dashed`), `box` (`x_bl`/`y_bl`/`width_bl`/`height_bl` or `target`+`pad_bl`, `color`, `fill`, `rounded`, `dashed`), and `arrow` (`from_bl`/`to_bl`, `label`, `color`, `dashed`, `double_headed`) — alongside chemistry annotations (`orbital_2p`, `noesy`, `curved_arrow`, `steric_shield`, `attack_arrow`, `bracket`, `pi_coord`, `electron_push`, `ring_circle`, `circled_charge`, `markush_pg`).

## 5. Minimal Recipes & Practical Rules

```yaml
# Reaction scheme (or switch scene.kind to single / row / grid / scope_grid / canvas)
output: reaction.cdxml
style_pack: thesis_minimal
items:
  - sugar_spec: { sugar: alpha-D-Glcp, subs: { C1: OMe, C2: OBn, C3: OBn, C4: OBn, C6: OBn } }
  - sugar_spec: { sugar: beta-D-Glcp, subs: { C1: OMe, C2: OBn, C3: OBn, C4: OBn, C6: OBn } }
scene:
  kind: reaction
  arrows: [{ reagent: "Cat. (5 mol%)", condition: "CH2Cl2, rt", style: equilibrium }]
  titles: ["α-anomer", "β-anomer"]
  subtitles: ["", "92% yield"]
```

- Keep real `@`/`@@` and `/` `\` stereo in input SMILES (unassigned `C1` emits wavy automatically, or set `anomeric_bond_style: "wavy"`).
- Use `BondIR(..., kind="partial"|"hbond")` for dashed TS bonds and `BondIR(..., display="wavy"|"wedge"|"hash"|"plain"|"bold")` for explicit displays.
- Write Unicode Greek (`α`, `β`, `Δ`) normally in titles/reagents — ChemSmith automatically encodes Symbol `font="7"` in `.cdxml` and crisp Unicode in `.svg`/`.png`.
