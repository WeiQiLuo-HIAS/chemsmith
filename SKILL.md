---
name: chemsmith
description: Clean-room Agent-Native ChemDraw vector drawing engine for publication-grade general organic reaction schemes, mechanisms, catalytic cycles, condition screening tables, substrate scopes, and stereochemical/carbohydrate scaffolds (chairs, Haworth, half-chairs, oxocarbeniums, norbornanes, bicyclo[2.2.2], [3.3.0] envelopes), exporting strict DTD CDXML, binary CDX, SVG, and PNG.
cloud: false
network: []
offline_mode: true
api_keys: []
permissions:
  filesystem: read-write (output .cdxml/.cdx/.svg/.png files and ~/.dsh/chemsmith local venv during installation)
  network: none at runtime (PyPI package download during initial installation only)
retention: "none"
---

# ChemSmith Agent Skill

ChemSmith is an **Agent-Native ChemDraw**: it converts `SMILES`, `sugar_spec`, `ChemIR`, `generic_haworth`, declarative YAML/JSON recipes, or live Workbench ops (`Mol` + `Canvas`) into **verified** `.cdxml`, binary `.cdx`, `.svg`, and `.png` figures, computes deterministic RDKit stoichiometry + 4-decimal HRMS adducts, and normalizes external ChemDraw `.cdx`/`.cdxml` files. Never bypass ChemSmith with hand-written raw CDXML/SVG/matplotlib scripts. For history see [`CHANGELOG.md`](CHANGELOG.md); for custom packs see [`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md); for dynamic catalogs call `chem_catalog`.

## 1. Coaching Protocol (Fast-Lane vs Mentor Mode)

- **Plain chemistry language**: Speak in chemistry terms (`4C1` chair, `α/β`, `exo/endo`, `[TS]‡`, SMILES); never dump raw YAML/JSON or stack traces unless asked. Accept SMILES, screenshots/sketches, `.cdxml`/`.cdx` files (`chem_read`), or plain descriptions.
- **Fast-Lane (Explicit Specs -> 0 Extra Turns)**: When the user gives SMILES, reaction equations, `.cdxml`, or layout choices, call `chem_draw` or `draw_workbench` immediately (or copy a template via `chem_catalog(section="starters")`).
- **Mentor Mode (Vague 1-Line Requests)**: Call `chem_catalog(section="playbooks", genre=...)` (`mechanism` | `control_experiments` | `condition_screening` | `substrate_scope` | `lab_notebook`), ask 2–3 short chemistry questions (never hex codes or pixel margins), confirm stoichiometry/stereocenters, and render cleanly.
- **Verify & deliver**: Confirm `result["ok"] == True` (Gate 1 identity + Gate 2 geometry/hygiene), inspect the `.png`, return exact `.png` + `.cdxml`/`.cdx` paths, and remind the user to verify stereochemistry in ChemDraw. Onboarding? See [`AI_SETUP.md`](AI_SETUP.md), [`docs/BEGINNER_GUIDE_ZH.md`](docs/BEGINNER_GUIDE_ZH.md), and `examples/01_*`–`examples/11_*`.

## 2. Seven Converged MCP Tools

1. `chem_catalog(section="all", genre="all")` — Inspect style packs, `37` ring templates, `81` superatom abbreviations, `21` `sugar_truth` monosaccharides + generic `(OPG)n` & organic Workbench templates, pre-rendered Visual Template Gallery PNGs (`section="gallery"` — `read_file` to pick conformers & copy-paste one-line calls), `16` scene kinds, custom packs, `starters`, `playbooks`, and learned local lab `preferences`.
2. `chem_draw(...)` — Render from `recipe` OR `out_cdxml` + (`smiles` | `sugar_spec` | `ir` | `generic_haworth` | `items` | `reactants`+`products` | `intent` | `kind`). Supports flat shortcuts (`title`, `subtitle`, `kind`, `style_pack`/`style`, `reagent`, `condition`, `yield`, `style_overrides`, `scaffolds`, `alkyne_dir`), `canvas_frame_width_pt` / `white_frame` scale locking, `inherit_pose` (`PoseSeed` reaction-chain pose lock), `clone` + local `edits`, and Gate 1 + Gate 2 checks.
3. `draw_workbench(...)` — Execute live Agent-ChemDraw `ops` (`stamp` incl. `protect="TES"|"Bn"`, `anhydride_shorthand="bracket2"|"square"`, `conformer="flat_hexagon"|"diacetonide_flat"`, `oxocarbenium_conformer="bicyclic_330"`, `clone`, `markush`, `clear_site`, `attach`, `set_label`, `recolor`, `dim`, `show_terminal_me`, `decorate`, `flip_h`/`flip_v`, `rotate`, `place`, `move`, `set_text`, `set_style`, `set_role`, `remove`, `step`, `bracket`, `arrow` incl. `parallel_2`/`dashed`/`no_go`/`blocked`/`eq`/`retro`, `curved_arrow`, `text`, `divider`, `table` incl. `three_line`/`shaded_header`/`two_column="auto"`, `align`, `distribute`, `group`) on `Canvas` presets (`auto` | `paper` | `thesis_a4` | `slide_16_9` | `custom`) with `frame_width_pt`, reversible `.csmith.json` (`emit_doc`/`load_doc`), local preference auto-apply (`use_local_prefs`), and `feedback` diff/rationale/promote hooks. CLI fallback: `chemsmith workbench | feedback | prefs`.
4. `chem_verify(...)` — Validate `smiles`/`sugar_spec`/`ir` pre-draw, or verify an existing `.cdxml` file (Gate 2 + optional Gate 1).
5. `chem_read(cdxml_path)` — Parse `.cdxml` back into verified `ChemIR`, SMILES, formula, InChIKey, and fragments.
6. `chem_stoich(entries, scale_mmol=None)` — Deterministic RDKit formula, MW, `exact_mass`, 4-decimal `hrms` adducts (`[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M-H]-`, `[M+Cl]-`), equiv/`mol%`, mmol, mass (mg), volume (mL/uL), and theoretical/isolated yield % (alias `target_scale_mmol`). Never compute MW, HRMS, or yields mentally.
7. `normalize_cdxml(input_path, output_path=None, ...)` — Clean external ChemDraw `.cdx`/`.cdxml` files: strip outer slide frames, unify text color (`monochrome_text`/`monochrome_all`) and Latin font (`Arial`, preserving Symbol Greek & CJK), rescale to `target_bond_length`, tight-crop, and emit `.cdx`/`.svg`/`.png`.

## 3. Presets, White-Frame Lock & Correctness-by-Construction

### Style Presets & Fixed-Width Invisible White Frame
- **Styles (`style_pack` / `style`)**: `auto`, `thesis_minimal` (pure-chemistry thesis/paper mode: zero outer cards/banners, crisp `a)`/`b)` labels, open unboxed cycles, monochrome 3-line tables), `thesis_clean` (tight Word-width academic manuscript style), `presentation`, `standard_acs` (`acs_1996`), `rsc`, `angew`, `ppt_16_9`, `custom` (via `~/.chemsmith/packs/`).
- **Fixed-Width White Frame (`frame_width_pt` / `canvas_frame_width_pt`, `white_frame=True`)**: Use `Canvas(preset="thesis_a4")` (`1300 pt`), `Canvas(preset="slide_16_9")` (`1056×594 pt`), or `render_recipe(..., canvas_frame_width_pt=1300.0)` to lock identical printed bond-length scale across narrow and wide figures in Word/PPT and prevent ChemDraw OLE resize jumps (warns via `frame_overflow_warning` on overflow).

### Scene Layouts (`16` Kinds) & Ring Templates (`37` Registered)
- **Scenes**: `single`, `reaction` (`arrows`/`connectors`, `wrap_after`, `failed`/`cross`, `convergent_branch`, default `inherit_pose: true`), `divergent`, `scope_grid`, `three_line_scope`, `condition_optimization`, `catalytic_cycle`, `row`, `col`, `grid` (`center_last_row`, `align_row_arrows`, `panel_header`, `show_divider`), `composite` (`align_columns`, `citation`, `yield_note`), `panel_grid`, `text_card`, `substituent_legend`, `generic_haworth`, `canvas` (with `align_rules` / `distribute_rules`).
- **Templates (`conformer` / `oxocarbenium_conformer`)**: Pyranose chairs (`4C1`, `1C4`, `flat_hexagon` / `diacetonide_flat` for CAS 4064-06-6 bis-acetal pyranoses, true 3D `transform: "rotate_180_h"` `y_flip` keeping absolute stereo with front-bottom `Bold` `O5–C5`), `4H5`/`5H4` glycals & Ferrier rings, 6 oxocarbenium families (`chair`, `4E`, `4H3`/`3H4` generic & side-on, `B25`, `generic_haworth`), furanoses (`haworth`, `E3`, `3E`, `bicyclic_330`), plus `norbornane` (plain-solid `exo`/`endo` cage + `lift_3d`), `bicyclo_222`, `adamantane`, and IUPAC steroids.
- **Auto chemical correctness**: Plain-solid equatorial `4,6-O-benzylidene` `C7–Ph` (`lift_3d`), cyclic `[C+]–O` ↔ `C=[O+]` resonance canonicalization, `AuPPh3`/`Ph3PAu` folding, compact axial `O–CH2–CF3` & downward-right `C1–CH2–C(=O)Ph`, strict `±90°` vertical Haworth & axial shafts via semantic `LabelJustification`, zero-tilt upright `1→4`/`1→3` disaccharides with outward `C6–OPG`, glyph-aware clearance on di-heteroatom 3-membered spiro rings (`NH–NH`, `N=N`), unified `terminal_carbons` (`skeletal|hetero_me|all_me|alkene_ch2|all`, alias `explicit_methyl`), `label_bond_compensation`, `wavy_anomeric` / `bond_styles`, `protect="R"|"PG"|"TES"`, `markush_protect: "(OR)n"`, `substituent_spheres`, `scene.legend`, custom `O-[* label=X]` -> `OX/XO` folding, and `81` auto-reversing abbreviations (`abbreviate_exclude` / `abbreviate.expand` / `auto_fold: false` overrides; carbon-attached `SO2Me` stays expanded).
- **Agent-ChemDraw Workbench ergonomics**: Check `chem_catalog(section="gallery")` (`chemsmith gallery`) and `read_file` the two Visual Template Gallery PNGs to copy one-line calls for `sugar_truth` monosaccharides (`Mol.stamp("alpha-D-Neu5Ac", subs={"C1":"CO2Me","C2":"SPh"})`), generic `(OPG)n` skeletons & reactive intermediates (`generic_pyranose_4c1`, `generic_exo_glycal`, `generic_lactone`, `generic_4h3_oxo` with `c1="CH2E"`, `generic_spiroketal`, `generic_furanose_oxo`, `generic_c1_radical`, `generic_c1_carbene`, `generic_singlet_carbene`, `generic_radical_orbital`, `generic_haworth_oxo`), and organic scaffolds (`estrane`, `adamantane`, `mnba`); build seamless catalytic cycles with `Canvas.arc_arrow(...)` + `Canvas.branch_at(arc, t, to|from_pt)`, wavy cuts/legends with `Mol.truncate(...)` + `Canvas.sphere(...)` + `Canvas.fragment_badge(...)`; inspect via `Mol.inspect()`, edit live (`flip_chair`, `set_bond`, `set_label_just`, `swap_group`, `protect_oh`, `decorate`, `box(layer=...)`, `Canvas.from_cdxml`), and review automatic `layout_map` + `gate2` output. Python quick-import: `from chemsmith.workbench import Canvas, Mol, get_builtin_gallery_paths`.

## 4. Strong-Model Controls & Minimal Example

- **Escape hatches**: `style_overrides` (inline `bond_length`, `label_size`, `colors`, etc.); `scaffolds: false` + `alkyne_dir` + explicit `AtomIR(x, y)`; `draw_workbench` (`Mol` + `Canvas` ops) or freeform `scene.kind: "canvas"` + `align_rules`/`distribute_rules`; generic `annotations` (`text`, `line`, `box`, `arrow`, `fishhook`, `electron_push`, `orbital_2p`, `noesy`, `bracket`, `markush_pg`).
- **Zero-code custom packs**: Drop custom ligands/abbreviations, styles, ring templates, or Workbench blueprints in `~/.chemsmith/packs/` (`docs/CUSTOM_PACKS.md`).

```yaml
output: reaction.cdxml
style_pack: thesis_minimal
canvas_frame_width_pt: 1300
items:
  - id: donor
    sugar_spec: { sugar: alpha-D-Glcp, subs: { C1: OMe, C2: OBn, C3: OBn, C4: OBn, C6: OBn } }
  - id: prod
    clone: donor
    edits: [{ replace_site: C1, group: OEt, stereo: beta }]
scene:
  kind: reaction
  arrows: [{ reagent: "Cat. (5 mol%)", condition: "CH2Cl2, rt" }]
```

- Keep real `@`/`@@` and `/` `\` stereo in SMILES; write Unicode Greek (`α`, `β`, `Δ`) and Unicode subscripts/superscripts (`Cp₂TiMe₂`, `49%ᵃ`) directly in captions (auto-mapped to native CDXML Symbol `font="7"` and `<s face="32"/"64">` script faces).
