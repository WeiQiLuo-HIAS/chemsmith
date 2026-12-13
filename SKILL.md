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

ChemSmith converts `SMILES`, carbohydrate `sugar_spec`, `ChemIR`, or declarative YAML/JSON recipes into **verified** `.cdxml`, `.svg`, and `.png` figures—computes deterministic RDKit stoichiometry tables, and normalizes externally authored desktop ChemDraw `.cdx`/`.cdxml` files—via six converged MCP tools (`chem_draw`, `chem_verify`, `chem_read`, `chem_catalog`, `chem_stoich`, `normalize_cdxml`) or the `chemsmith` CLI.

## 0. Interactive Coaching Protocol (Fast-Lane vs Mentor Grill-Me Mode)

Most ChemSmith users are synthetic or carbohydrate chemists with zero coding background. Whenever you draw figures for a user:
- **Speak plain language**: Use clear chemistry terminology (`4C1` chair, `1,2`-orthoester, `[C···Br···C]‡`, SMILES), and **never** dump raw YAML/JSON configs or Python stack traces unless the user explicitly asks.
- **Accept all 4 molecular input styles** seamlessly: (1) ChemDraw `Edit -> Copy As -> SMILES`, (2) paper screenshot / hand-drawn sketch photo, (3) existing `.cdxml` file via `chem_read`, or (4) plain-language description + standard protecting-group abbreviations.
- **Route between Fast-Lane and Mentor Grill-Me Mode**:
  - **Fast-Lane (Explicit Specs / Power Users -> 0 Extra Turns)**: When the user already provides specific structures/SMILES, reaction equations, `.cdxml`, or explicit layout choices (or asks to render directly), call `chem_draw` immediately without pausing to ask questions.
  - **Mentor Grill-Me Mode (Vague 1-Line Requests -> Consult `playbooks` First)**: When the user gives a high-level 1-line request (e.g., *"help me draw a catalytic cycle / control experiment / optimization table / substrate scope / lab notebook entry"*), call `chem_catalog(section="playbooks", genre=...)` (`mechanism`, `control_experiments`, `condition_screening`, `substrate_scope`, `lab_notebook`), ask **2–3 short plain-language chemical framing questions** (narrative tension, spectator abstraction `RO`/`PG`/`R` & `[TS]‡`, key evidence/comparison panels, or experiment ID/scale — **never** ask low-level color hex codes or pixel margins!), confirm stoichiometry/atom conservation, and render with restrained *JACS* `fg` black aesthetics and single-spot atom highlights (`highlight_peach`).
- **Follow the 4-step interactive loop**:
  1. **Confirm chemistry first**: Summarize the intended substrate/product, key stereocenters (`alpha`/`beta`, `R`/`S`, `E`/`Z`), migration bond-forming/breaking pairs (e.g., `1,4-Br` or `Smiles [C...N...C]`), and style preset (`standard_acs` / `rsc` / `angew`) before or right alongside drafting so misunderstandings are caught early.
  2. **Reference gold templates & self-verify**: Inspect the closest matching working example in `examples/` before composing complex scenes, call `chem_draw` (or `chemsmith render` CLI fallback), and check `result["ok"] == True`. Resolve any Gate 1 / Gate 2 errors yourself before showing output.
  3. **Deliver visually with exact paths**: Show/inspect the `.png` preview and give exact file paths to both `.png` (for PPT/Word) and `.cdxml` (editable in ChemDraw); offer to copy files to the Desktop or open the output folder if helpful.
  4. **Offer quick tweaks + stereo check**: Suggest 2–3 relevant next tweaks (switch `standard_acs`/`rsc`/`angew`, expand/fold abbreviations, adjust cards/yields/arrows) and remind the user to double-check stereochemistry and arrow connectivity in ChemDraw before presentations or publication.

### Gold Example Template Index (`examples/`)
- `examples/01_glucopyranose_chair.yml`: Single `4C1` carbohydrate chair
- `examples/02_lewis_x_trisaccharide.yml`: Multi-residue branched oligosaccharide
- `examples/03_bicyclic_330_orbital.yml`: `[3.3.0]` bicyclic envelope + `orbital_2p` + `attack_arrow`
- `examples/04_orthoester_oxocarbenium_eq.yml`: Dual colored cards + `equilibrium` (`⇌`) arrows
- `examples/05_three_line_scope_balls.yml`: `three_line_scope` table + SNFG `Man` balls
- `examples/06_catalytic_cycle.yml`: `catalytic_cycle` with tangential I/O arrows, restrained `section_navy`/`fg` palette & anomeric spot halo
- `examples/07_condition_table.yml`: `condition_optimization` reaction + highlighted table
- `examples/08_markush_pon_divergent.yml`: `divergent` route + Markush `(PO)n` bracket
- `examples/09_halogen_migration.yml`: Halogen migration (`1,4-Br` partial-bond TS)
- `examples/10_amino_migration_smiles.yml`: Amino migration / Smiles rearrangement (`[C...N...C]` TS)
- `examples/11_fe_cl_migration_cycle.yml`: Visible-light Fe-catalyzed 1,2-Cl migration / diazidation cycle (`align_common_core` + isolated `Fe(III)–N3` box + spot `Cl` halo)

## 1. Converged MCP Tools (DSH / Claude / Cursor / Antigravity)

> **Onboarding a coding/CLI beginner?** Follow [`AI_SETUP.md`](AI_SETUP.md) step-by-step and point the user to [`docs/BEGINNER_GUIDE_ZH.md`](docs/BEGINNER_GUIDE_ZH.md).

1. `chem_catalog(section="all", genre="all")`:
   Discover available style presets (`standard_acs`, `rsc`, `angew`, `thesis_clean`, `thesis_minimal`, `presentation`), `RingTemplate` projections (`chair_4C1`, `chair_1C4`, `60°`-sidewall `half_chair_4H5`/`5H4` *endo*-glycal and `oxo_half_chair_4H3`/`3H4`, `furanose_oxo_E3`/`3E`, `envelope_330` / `bicyclic_330`, `furanose_haworth`, plus all 6 oxocarbenium conformer families — `29` templates), superatom abbreviations (`74` built-in: `OBn`, `OBz`, `OAc`, `OTf`, `Bpin`, `UDP`, ...), scene layouts, and top-journal / lab-record `playbooks` (`section="playbooks"`, `genre="mechanism"|"control_experiments"|"condition_screening"|"substrate_scope"|"lab_notebook"`).
2. `chem_draw(...)`:
   Pass either a declarative `recipe` (path, YAML/JSON string, or dict), OR `smiles` / `sugar_spec` / `items` + `out_cdxml`, OR choice+fill-in-the-blank flat parameters (`title`, `subtitle`, `kind`, `style_pack`, `reactants`, `products`, `reagent`, `condition`, `yield`).
   - Unknown parameters are rejected with close-match typo hints and the allowed parameter list (`chem_draw`, `chem_verify`, `chem_catalog`, `chem_stoich`).
   - Top-level `kind` (`row`, `col`, `grid`, etc.) and `style_pack` (`standard_acs`, `rsc`, `angew`, `thesis_clean`, `thesis_minimal`, `presentation`, `acs_1996`, `angewandte_compact`, `ppt_16_9`) work without wrapping into nested `intent.scene`; `row` / `col` / `grid` automatically arrange `items` even when `children` / `blocks` are omitted.
   - Runs **Gate 1** (independent disk re-read verifying formula, connectivity, and R/S + E/Z CIP stereo parity) and **Gate 2** (bond lengths, non-bonded clearances, label collisions, crossing-bond Z-order, `ring_double_bond_outside` ring double-bond inside lock, `text_overflows_page` page-boundary guard, zero raw Unicode Greek, zero non-DTD `GenericName`), then exports `.cdxml`, `.svg`, and `.png`.
3. `chem_verify(...)`:
   Validate SMILES / `sugar_spec` before drawing, or verify an existing `.cdxml` file with Gate 2 + optional Gate 1.
4. `chem_read(cdxml_path)`:
   Re-read an existing `.cdxml` file back into verified structures, SMILES, formulas, InChIKeys, and superatom/fragment annotations.
5. `chem_stoich(entries, scale_mmol=None)`:
   Compute deterministic RDKit molecular formulas, MW, exact mass, equivalents, `mol%`, mmol, purity-corrected mass (mg), solvent/reagent volume (mL / uL from density or molarity), theoretical yield, actual yield %, and a Markdown stoichiometry table (CLI fallback: `chemsmith stoich --input ...` or `--json-input ...`). Never calculate MW or yield mentally when digitizing lab notes—always run `chem_stoich` first.
6. `normalize_cdxml(input_path, output_path=None, ...)`:
   One-step cleanup for externally authored desktop ChemDraw `.cdx` (via built-in pure-Python `VjCD0100` binary codec) or `.cdxml` files: strips decorative outer slide frames/header bars (preserving small interior legend/catalyst boxes), unifies caption/text colors to pure black (`monochrome_text` / `monochrome_all`), unifies Latin fonts to `Arial` while preserving `Symbol` Greek and CJK fonts, proportionally rescales to `target_bond_length` (e.g., `14.4 → 25.2 pt`), tight-crops margins, and optionally emits `.cdx`, `.svg`, and `.png` (CLI: `chemsmith normalize`, Python API: `chemsmith.normalize_external_cdxml`).

### Dual-Channel Lab-Notebook Photo-to-Archive Workflow (`genre="lab_notebook"`)
- **Channel A (Mobile `ShellMind` -> `dsh-exoskeleton` `/preview`)**: Snap a bench/notebook photo in `ShellMind` -> `dsh-exoskeleton` `/preview` `mobile.artifact` -> `worker.chem` calls `chem_stoich` + `chem_draw(style_pack="thesis_clean")` + `chem_verify` -> `wb_chem_notebook_archive` writes `lab_notebook/<YYYY-MM-DD>_<EXP_ID>/` (`<EXP_ID>.cdxml`, optional `.cdx`, `.png`, `.svg`, `stoichiometry.json`, `record.md`) and mounts a `/preview` card.
- **Channel B (Standalone Desktop Drag-and-Drop)**: Drag a bench/notebook photo directly into DSH/Cursor/Claude chat -> parse components & amounts -> run `chem_stoich` + `chem_draw(style_pack="thesis_clean")` -> write the exact same `lab_notebook/<YYYY-MM-DD>_<EXP_ID>/` archive folder.

## 2. Declarative YAML Recipe Format (3 Minimal Copy-Paste Recipes)

### Recipe 1: Single Molecule + Chinese Title (Aspirin)
```yaml
output: aspirin.cdxml
style_pack: standard_acs   # standard_acs | rsc | angew
items:
  - smiles: "CC(=O)Oc1ccccc1C(=O)O"
scene:
  kind: single
  titles: ["阿司匹林 (Aspirin)"]
```

### Recipe 2: Reaction + Reagent/Condition Arrow + Yield in `scene.subtitles`
```yaml
output: esterification.cdxml
style_pack: standard_acs
items:
  - smiles: "OC(=O)c1ccccc1"
  - smiles: "COC(=O)c1ccccc1"
scene:
  kind: reaction
  arrows:
    - reagent: "MeOH, H2SO4 (cat.)"
      condition: "reflux, 4 h"
  titles: ["Benzoic acid", "Methyl benzoate"]
  subtitles: ["", "92% yield"]
```

### Recipe 3: Multi-Molecule `row` Comparison (Easy Title & Style Iteration)
```yaml
output: anomers_row.cdxml
style_pack: angew          # switch between standard_acs | rsc | angew
items:
  - sugar_spec: { sugar: alpha-D-Glcp, subs: { C1: OMe } }
  - sugar_spec: { sugar: beta-D-Glcp, subs: { C1: OMe } }
scene:
  kind: row                # single | reaction | row | col | grid | scope_grid | divergent | composite | three_line_scope | condition_optimization | catalytic_cycle | panel_grid | text_card | substituent_legend | generic_haworth
  gap_bl: 2.2
  titles: ["α-D-Glcp-OMe", "β-D-Glcp-OMe"]
  subtitles: ["axial C1-OMe", "equatorial C1-OMe"]
```

### Carbohydrate `sugar_spec` Quick Reference
- Single residue: `{"sugar": "alpha-D-Glcp", "conformer": "4C1", "subs": {"C1": "OMe", "C2": "OBn", ...}, "acetals": [{"sites": ["C4", "C6"], "kind": "benzylidene"}]}`
- Multi-residue / glycosidic linkage:
  ```yaml
  sugar_spec:
    residues:
      a: { sugar: beta-D-Galp }
      b: { sugar: alpha-D-Glcp, subs: { C1: OMe } }
    linkages:
      - { from: a.C1, to: b.C4 }
  ```

### Key `DisplayIntent` Presentation Knobs
- `orientations.<match_id>` (supports sequential cross-molecule `fur_1`/`fur_2`/`pyr_1`, molecule-prefixed keys `mol_0.fur_1`, and `composite` subblock-level `orientations`):
  - `view`: `"default"` | `"x_flip"` | `"left_anomer"` | `"envelope_330"` | `"bicyclic_330"` | `"haworth"`
  - `conformer`: `"auto"` (auto-resolves `D`-pyranoses to stretched `H=0.985 BL` `4C1`, `L`-sugars such as `L-Rhap`/`L-Fucp` to `1C4`, substituted pyranosyl oxocarbeniums to `Chair-Direct`, bare pyranosyl oxocarbeniums to `4H3_generic`, and furanosyl oxocarbeniums to `E3` or compact `[3.3.0]`) | `"4C1"` | `"1C4"` | `"5C2"` | `"2C5"` | `"4H5"` | `"5H4"` | `"4H3"` | `"3H4"` | `"E3"` | `"3E"` | `"envelope_330"` | `"bicyclic_330"` | `"flat_pentagon"` | `"haworth"`
  - `oxocarbenium_conformer` (top-level `DisplayIntent`, `items[]`, or `orientations.<id>`): explicitly choose among all **6 literature oxocarbenium conformer families** (`29` registered ring templates total): `"chair"` (`chair_4C1`/`chair_1C4`, default on substituted `D-Glcp+`/`L-Rhap+`), `"4E"` (envelope), `"4H3_generic"` / `"3H4_generic"` (default on bare/schematic rings), `"4H3_sideon"` / `"3H4_sideon"` (horizontal `C2–C1=O5+–C5` stereoelectronic side-on half-chair), `"B25"` / `"B2,5"` (boat, including 4,6-O-benzylidene), plus `"generic_haworth"` truncated frames and `[3.3.0]` / `3E` / `E3` furanose envelopes.
  - `anomeric_bond_style`: `"auto"` | `"stereo"` | `"plain"` | `"wavy"` (wavy bonds trim cleanly to a `1.5–2.5 pt` ink gap before heteroatom/superatom labels such as `OAd` or `OABz`)
  - `anomeric_h`: `true` attaches an explicit axial/equatorial `C1-H` onto locked pyranoses/furanoses prior to stitching & energy relaxation (keeping `2-O-diazoacetate` and other `C2` branches strictly clear of `C1-H`).
  - `rotate_deg`: in-plane rotation angle in degrees (works on both scaffolds and generic molecules)
- **Automatic Canonical Scaffolds & Native Geometry**:
  - `adamantane` (`AdamantanePlugin`): auto-projects canonical ChemDraw pointed-apex 3-chair diamond adamantane cages with uniform edges, automatic interior `CrossingBonds` depth break, and automatic stripping of redundant `@`/`@@` bridgehead stereo tags (`1-adamantanol`, `1-adamantyl` radicals, `1-adamantyl` glycosides).
  - `steroid` (`SteroidPlugin`): auto-projects `6-6-6-5` IUPAC A-B-C-D tetracycles with vertical `C10`/`C13` angular methyls and explicit `0.88 BL` `C8`/`C9`/`C14` bridgehead H atoms (`cholesterol`, `estradiol`, `testosterone`, cholesteryl glycosides).
  - **Symmetric Anhydride Curved Parentheses & Ring Double-Bond Inside Lock**: bulky symmetric acyclic carboxylic anhydrides (`|R| >= 4` heavy atoms, e.g. `MNBA`, `Bz2O`, `Boc2O`) automatically emit textbook `(R-C(=O))2O` curved parentheses (`BracketType="Round"` pair in CDXML, quadratic Bezier in SVG/PNG) with true `120°` trigonal carbonyl geometry, upright regular benzene rings, `1.20 BL` `C(=O)–O` bridge clearance outside `)`, and full-anhydride Gate 1 verification (`abbreviate.collapse_symmetric_anhydrides: false` expands on demand). All 5- and 6-membered ring double bonds (`MNBA`, naphthalene, isocoumarin, oxocarbeniums) match desktop ChemDraw's `DoublePosition` sign convention (`Left` = `(-uy, +ux)`, `Right` = `(+uy, -ux)`) and stay strictly inside their containing ring (enforced by Gate 2 `ring_double_bond_outside`).
  - **Carbohydrate & Functional-Group Polish**: stretched `H = 0.985 BL` `4C1`/`1C4` chairs (`D-Manp` `C2` axial-UP `1.44 BL` clearance above `O5`), automatic left-side formula reversal (`CF3→F3C`, `AuPPh3→Ph3PAu`, `NO2→O2N`, `CO2Me→MeO2C`, `PPh3→Ph3P`, `OBn→BnO`, guarded by Gate 2 `wrong_side_group_label`) with proper formula subscripts (`N2` -> `face="32"`), strictly vertical `C1` axial shafts (`dx = 0`, never tilting on bulky `C-Naphthyl` ketosides, `TCAI`, or `ABz`), universal `C2` equatorial down-left lock (`118°`, `BnO` left across `exo-glycal`, `(Z)-CF3-exo-glycal`, `3°` radicals, `4H3`, `4°` hemiketals, and `2-O-diazoacetate` with `anomeric_h=true`), all **6 oxocarbenium conformer families** (`29` registered ring templates) + compact zero-crossing `[3.3.0]` `3E` furanose (`5,6-O-isopropylidene` height `<= 3.20 BL` above `C4`), automatic `Wavy` bond (`Display="Wavy"`) with glyph-aware heteroatom trimming (`1.5–2.5 pt` gap on `C1 ~~~ OAd` / `OABz`), `3°` anomeric radicals following the kinetic anomeric effect, squat compact `1,2:3,4-diacetonide-α-D-Galp` dioxolanes, `Kdo` / `Neu5Ac` glycerol sidechains, uniform `[1.00, 1.05] BL` disaccharide glycosidic bonds (e.g. lactose `1.00 / 1.00 BL`), zero-crossing upright `0°` `(1→6)` `Manf–Galp` & `(S)-CHF` disaccharides, outward right sp3 zigzag preference for exocyclic `-CH2-X` chains, symmetric `Ph2P(O)H`, and exact `180°` collinear internal alkynes.
- `substituent_spheres` & `substituent_legend` (and `generic_haworth`):
  - `substituent_spheres`: Attach native borderless ChemDraw `GraphicType="Orbital" OvalType="Circle Shaded" OrbitalType="sShaded"` spheres onto wildcard `[*]` or labeled terminal atoms (`label`, `fill` default `#F5E3E3`, `radius_bl` default `0.60`, `bond_color` e.g. `#6A6199`, `bond_style: "Bold"`, strict `Z` order `bond < sphere < bold label`); automatically flips `C5–C6–OR` up-right (`-28°`) on `4C1` chairs with a `C4`-equatorial sphere.
  - `substituent_legend`: Standalone (`scene.kind: "substituent_legend"`) or attached (`scene.substituent_legend` on `grid`/`scope_grid`) rounded frame (`border_color: "#C7ABB9"`, `corner_radius: 600`) depicting `[sShaded Sphere] ≡ [Donor Motif + Bold Colored Stub + Perpendicular Wavy Cut]`.
  - `generic_haworth`: Truncated generic 5/6-ring Haworth primitive (`variant: "donor"|"product"|"oxocarbenium"`, `pg_label: "PGO"`, `anomeric_group`, `anomeric_bond: "wavy"|"alpha"|"beta"`, `circled_charge`, `counterion`) usable top-level, inside `items[]`, or as `scene.kind: "generic_haworth"`.
- `style_role` & `color` (on `DisplayIntent`, `items[]`, `per_molecule_intents[]`, or composite `blocks[]`/`children[]`): set `style_role: "failed_target"` to tint unsuccessful target structures in muted `#808080` gray while keeping result captions such as `"N.D."` crisp black (or set explicit `color` / nested `intent` / `display_intent`).
- `face_toward`: `[{"from": "<atom_or_role>", "to": "<atom_or_role>"}]` pre-organizes flexible substituents toward a target site cleanly at `1.000 BL` without collisions.
- `balls`: Replace an intact sugar/substituent subgraph with a shaded sphere (`label`, `color: "ball_pink"|"ball_blue"`, `cut_style: "R"|"wavy"`, `legend_symbol: "="|"≡"`, `legend_box: true|false`).
- `highlights`: Highlight bonds or semantic atom sites (`semantic: "anomeric_h" | "quaternary_branch" | "group:<label>"`, or `style: "halo"`).
- `annotations`: `orbital_2p`, `noesy` (negative `curvature < 0` automatically places correlation labels on the convex outside of the arc), `curved_arrow`, `steric_shield`, `attack_arrow`, `bracket` / `pair_bracket`, `pi_coord`, `electron_push`, `ring_circle`, `circled_charge` (`O5` `CirclePlus`/`CircleMinus`), `markush_pg` (`(OR)n—` across `C4-C3` with `CrossingBonds`).
- `scene.arrows[].style`: `"solid"` | `"equilibrium"` (`⇌` dual opposing half-barbs) | `"dashed"` | `"retrosynthetic"` (alias `"retro"`) | `"hollow"` | `"no_go"` (double-slashed failed/disfavored arrow; or `failed: true` / `cross: true` emitting `NoGo="Cross"`) | `"continuum"`.
- `scene.align` (`kind: reaction` / `divergent`): `"bbox_center"` (default, or `"ring_center"` default on ringed molecules under `thesis_clean`, using combined multi-ring centroids for disaccharides/oligosaccharides) | `"ring_center"`; `scene.center_last_row` (`kind: grid`, default `true`, centers partial final rows while aligning sugar rings by row `y` & col `x` and unifying row title/subtitle baselines); vertical `composite` layouts with panel labels (`panel_label`/`label`/`title`, `(a)`, `(b)`) default to `align: "left"`; `scene.align_common_core: true` (auto-aligns shared cyclic MCS across `reaction` & `catalytic_cycle`); `scene.equal_width` / `scene.equal_height` (uniform `row`/`col` card dimensions); `scene.branch_style` (`kind: divergent`): `"fork"` | `"y_fork"` (symmetric orthogonal bus) | `"bracket"`; `scene.slide_frame`: `"ppt_16_9"` (`1281 x 715.5 pt` Shadow frame) or dict with `slide_frame.title`.
- **High-Legibility Slide Preset (`style_pack: "presentation"`)**: `bond_length: 25.2 pt`, `label_size: 14.0 pt`, `caption_size: 14.0 pt`, `tight_canvas: true` for crisp group-meeting and talk slides.
- **Minimalist Pure-Chemistry Thesis Mode (`style_pack: "thesis_minimal"`)**:
  - Zero decorative slide banners or outer cards (`suppress_decorations: true`), crisp `a)` / `b)` panel labels (`panel_label_style: "letter_paren"`), open unboxed catalytic cycles (`cycle_box_nodes: false`, `cycle_show_center_title: false`, monochrome black arrows — opt back in with per-node `box: true` or `show_center_title: true`), and monochrome 3-line `condition_optimization` & `scope_grid` tables.
- **Academic Word / Thesis Suite (`style_pack: "thesis_clean"`, aliases `"academic_thesis"` / `"manuscript_clean"`)**:
  - Tight Word-width canvas (`tight_canvas: true`, `canvas_pad_pt`, `max_width_pt`, zero `540x720` poster floor), pure Arial `<fonttable>`, `ChainAngle="120"`, `LabelFace="96"`, `CaptionSize="12.0"`, and `suppress_spot_halos: true` (override per scene with `allow_halos: true`).
  - `kind: condition_optimization` 3-line screening table: `table_style: "three_line"` (default under `thesis_clean`), all columns (headers & cells) centered by default (`col_align` / `column_aligns` override), automatic table width alignment with wide top reaction schemes (`>= 0.96 * reaction_w`), `columns`/`headers`, `rows`/`entries`, `highlight_yield_rows` (1-based indices or entry strings), `yield_col`, `best_yield_color: "thesis_yield_navy"` (`#004080` bold on optimal yield cell only), `show_title`, `table_width_pt`, and auto-wrapped left-aligned `footnote`.
  - Wrapped & convergent `kind: reaction` synthesis routes: `steps` list, `wrap_after`, `max_width_pt` (defaults to `520.0` under `thesis_clean`), `continuation_arrow: true` (starts wrapped rows with a leading arrow), `failed: true` / `arrow_style: "no_go"` (`NoGo="Cross"`), and `convergent_branch` / `convergent_branches` (on `scene` keyed by `step`/`arrow_index` or nested on `scene.arrows[k]`, accepting `reactants`, `products`, `reagent`, `condition`, `reactant_labels`, `product_labels`, `stem_x_frac`, `stem_head_type`) to drop a vertical T-branch arrow cleanly onto any main reaction arrow without text overlap.
  - Minimalist `kind: scope_grid` (`scope_style: "minimal_rule"`, default under `thesis_clean`): `top_reaction` / `header_reaction`, `show_divider`, `divider_label`, borderless `per_row` (default `3`), automatic `col_span=2` detection for wide substrates (`scene.col_spans` override), inline rounded `legend` / `legend_box` (`{"label": "G =", "smiles": "[*]..."}` with intact superatoms, preserved `WedgeBegin`/`WedgedHashBegin` on stereogenic `[*]` carbons while keeping `O-[*]` plain, and flush-tip `0.75 * BL` wavy scission bar), `unsuccessful_items` with dashed separator, `show_bottom_rule`, and auto-wrapped left-aligned `footnote`.
  - Circular `kind: catalytic_cycle` (`cycle_style: "clean_arc"`, default under `thesis_clean`): near-circular cycle aspect ratio (`>= 0.85`, optional `rx_bl`/`ry_bl`/`elliptical` overrides), auto-wrapped boxed catalyst nodes (`max_box_width_bl`, default `6.2`), boundary-anchored `in_mol`/`out_mol` branch arrows (`<= 16 pt` gap to placed molecule visual bbox) with literature-grade headless `in` merge arcs, forward tangential `out` arcs, and single kissing-arcs for paired `in`+`out` steps, guaranteed `>= 8.8 pt` caption clearance, analytical SVG `<path d="... A ...">`, and tangent-trimmed arrowheads.
  - Reaction rows, `row`, and `grid` scenes align monosaccharide & multi-ring disaccharide centerlines and lock shared horizontal title/subtitle baselines across each row.
- Rich text & CDXML: `{sym:->}` / `{sym:<-}` / `{sym:<->}` emit clean Symbol arrows in `.cdxml`; `style_pack` override `emit_radical_electron_graphics: false` avoids duplicate electron dots in desktop ChemDraw; `BondIR(..., display="wavy"|"wedge"|"hash"|"plain"|"bold")` and `BondIR(..., double_position="Center"|"Left"|"Right")` control bond display and non-ring double-bond alignment.

## 3. Practical Chemical Rules
- Always keep real stereocenters `@`/`@@` and explicit alkene/imine `E`/`Z` bonds (`/` `\`) in input SMILES whenever true chiral/geometric purity is intended (unassigned `C1` `α/β` pyranose anomers automatically emit a `Wavy` bond; `anomeric_bond_style="wavy"` can also force wavy explicitly).
- Use `BondIR(..., kind="partial")` or `kind="hbond"` in `ChemIR` for cyclic transition-state dashed bonds (`[C···Br···C]‡`, `[C···NR2···C]‡`, HAT `[C···H···N]‡`).
- `74` built-in organic/ligand/sugar protecting-group abbreviations fold automatically across multi-hop branches cleanly (incl. `Ac`, `Bz`, `Bn`, `TBS`, `TIPS`, `TES`, `OTIPS`, `OTES`, `PMB`, `Boc`, `Fmoc`, `Tf`, `NHTs`, `NHNs`, `NHMs`, `NHCbz`, `NPhth`, `NHBoc`, `OTs`, `OMs`, `OTf`, `PPh3`, `CCl3`, `N2`, `NO2`, `CF3`, `OCF3`, `SCF3`, `SF5`, `Bpin`, `OBn`, `OBz`, `OAc`, ...).
- Never hand-write raw Unicode Greek (`α`, `β`, `Δ`) inside `.cdxml`; ChemSmith automatically encodes Greek as Symbol `font="7"` ASCII in `.cdxml` while rendering crisp Unicode Greek inside `.svg` and `.png`.
- Use `chemsmith render recipe.yml` or `chem_draw` and check `result["ok"] == True` before delivering figures.
- Before rendering plain-language requests, summarize the molecular formula and key stereocenters for user confirmation, and show the final `.png` for visual verification.
