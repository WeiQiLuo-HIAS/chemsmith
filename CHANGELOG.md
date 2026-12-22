# Changelog

All notable changes to **ChemSmith** are documented in this file.

## [Unreleased]

## [0.9.2] - 2026-12-22

### Added
- **Standalone Native Qt6 Desktop Live Canvas & Human–AI Shared Workspace (`desktop_app.py`, `studio.py`, `desktop_ipc.py`, `copresence.py`, `visual_diff.py`)**:
  - Full standalone vector chemistry workstation with real-time AI step playback, red-pen region revision notes, object locking, undo/redo checkpoints, ChemDraw-compatible hotkeys & clipboard, and two-way `.cdx` / `.cdxml` / `.csmith.json` editing.
  - ChemDraw-native mouse wheel and oversized multi-page canvas support: plain wheel scrolls vertically, `Shift + wheel` scrolls horizontally, `Ctrl + wheel` zooms around the mouse pointer (`10%–800%`), plus `1×2` / `1×3` / `1×5` / `2×2` / custom `cols × rows` multi-page poster grids with dashed page-break guides.
- **Standalone Core + Open Thin-Shell Architecture (`shell_hub.py`, `host_integrate.py`, `shells/ADAPTER_KIT.md`, `cli.py`)**:
  - Auto-connect dialog and `cs integrate` for common desktop AI hosts (DSH, Cursor, Claude, Antigravity, Codex), plus `cs adapter-kit` and open Core+Shell protocol export so any custom agent or harness can connect or generate its own thin shell.
  - Reference thin shells in `shells/antigravity/` and `shells/dsh/` alongside 10 converged MCP tools with explicit 4-boolean `ToolAnnotations`.
- **Local X-MOL / Excel Lab Reagent Inventory (`inventory.py`, MCP `chem_inventory`, CLI `cs inventory`, Desktop Dialog)**:
  - Zero-dependency pure-Python OLE2/BIFF8 (`.xls`), OOXML (`.xlsx`), HTML-`.xls`, and `.csv`/`.tsv` importer building a fast local SQLite index (`~/.chemsmith/inventory/reagents.sqlite3`) so agents query CAS numbers, stock counts, and cabinet locations in ~100–350 tokens instead of pasting multi-thousand-row spreadsheets into chat context.
  - Built-in 100+ common organic reagent/catalyst/ligand/solvent abbreviation-to-CAS map, multi-bottle CAS aggregation, depleted/out-of-stock detection, shifted cabinet-code recovery, and one-click live canvas reaction stock checking.
- **True Multi-Page Searchable Vector PDF & Publication Suite (`publishing.py`, `pages_and_layers.py`, `book.py`, `container_bridge.py`, `chem_name.py`, `chem_intel.py`, `chem_polish.py`)**:
  - Replaced raster multi-page PDF export with true vector searchable multi-page PDF 1.4 (`QPdfWriter` with device font metrics for full CJK/Latin embedded TrueType text + pure-Python multi-page vector fallback).
  - Multi-page document manager, semantic visibility/locking layers, custom lab abbreviation dictionary, offline name-to-structure / IUPAC lookup, reaction mass balance & atom economy audit, editable OLE `.pptx`/`.docx` export, and edge-safe white-background cutout.

### Fixed & Hardened
- **Strict Stoichiometry & Unresolved-Abbreviation Safety (`publishing.py`, `surgical.py`, `workbench/mol.py`, `workbench/canvas.py`)**:
  - Eliminated silent default `1.2 equiv` substitution: reactants now support editable bound `stoich` attributes (`equiv`, `mmol`, `density`, `purity`, `cas`, `location`, `show_equiv_label`); unbound reactants leave mass blank (`status="needs_equiv"`) and emit clear warnings instead of returning silent fake weights.
  - Unified abbreviation auditing across `Mol.analyze()`, `compute_elemental_analysis()`, and `generate_reaction_stoich_table()`: unregistered labels (e.g. `CF2CONHPh`) are never silently skipped as `*` dummy atoms; MW, theoretical mass, and dependent yields are withheld with exact molecule and label diagnostics.
- **Plain-Text Mode & Inventory-Code Subscript Immunity (`core/label_truth.py`, `core/rich_text.py`, `workbench/canvas.py`)**:
  - Added explicit `plain_text=True` support and automatic subscript immunity for catalog/inventory/lot/CAS identifiers (e.g. `C7B-0017`, `EXP-2025-01`, `CAS 68-12-2`) while preserving chemical formula subscripts (`Pd(PPh3)4`, `K2CO3`, `C4F9I`).
- **Carbohydrate Sidechain Collision, Curve Junctions, QtSvg Typography & Edit Attribution (`layout/mol_assembler.py`, `render/svg_renderer.py`, `workbench/journal.py`, `workbench/mol.py`)**:
  - Generalized stereochemistry-preserving rotatable branch dihedral reflection with reflex-sector geminal leaf splay and outward scaffold guard, resolving bulky C1 furanose amide/malonate crowding against C1-OH while preserving outward zigzag geometry.
  - Fixed QtSvg comma-fallback font list drift and swallowed spaces (`xml:space="preserve"`), fixed `Display="Wavy"` regression via graph-theoretic cycle checks, isolated AI writes from human micro-edit detection, and hid noisy yellow conflict boxes behind an opt-in status-bar toggle.

## [0.6.0] - 2026-12-16

### Added
- **Top-Journal Typography, Media & Structural Primitives (`workbench/rich.py`, `workbench/mol.py`, `workbench/canvas.py`, `io/cdxml_writer.py`, `scaffolds/steroid_tetracycle.py`, `scaffolds/furanose_haworth.py`)**:
  - Full CJK / mixed CJK-Latin typography with automatic `GB2312` font registration in CDXML and fallback rendering in PNG/SVG.
  - Steroid C17 120° zigzag side-chain layout, six protected carbohydrate presets (including cis-2,3-acetonide L-rhamnose `rha_23_acetonide_stol`), `Mol.tint_skeleton`, `Mol.attach(..., bond_color=..., preserve_sub_colors=True)`, and full `1.00 * BL` explicit `C4-H` / `C5-H` stereobonds on diacetone furanose templates.
  - Text-interrupted `Canvas.divider(..., label=..., pill=...)`, wavy photon / double-slash / triple-step `Canvas.arrow` styles, and external raster `Canvas.image` embedding (`VImage`) across CDXML, PNG, SVG, and `.csmith.json`.
- **Visual Highlights, Catalytic Cycles, Rich Tables & Compositing (`workbench/mol.py`, `workbench/canvas.py`, `render/png_renderer.py`, `canvas/vector_doc.py`)**:
  - `Mol.highlight` (halo, hollow ring, bond capsule, ring polygon fill), `Mol.cap` (3D sphere, resin bead, capsule, geometric shapes flush to bond boundary), and `Mol.repeat_bracket` (multi-bond and single-bond round/square polymer brackets).
  - Path-mounted step badges on `Canvas.arrow` and `Canvas.arc_arrow`, `Canvas.cycle` and `Canvas.dual_cycle` (shared-node figure-8 and tangent SET/HAT bridged cycles with automatic visual-bbox clearance), rich `Canvas.table` (embedded `Mol` cells, heatmap fills, full-width section headers), and upgraded `Canvas.box` (`header_bar`, `fill_gradient`, `fill_opacity`, `shape="oval"`).
  - True RGBA `alpha_composite` blending in `png_renderer.py` and explicit `bg`/`mid`/`foreground`/`arrow`/`badge` z-layering across rectangles, ovals, lines, and curves.
- **Non-Covalent Arcs, 3D Rigid/Organometallic Scaffolds, Scientific Diagrams & Bio-Cartoons (`workbench/diagrams.py`, `workbench/packs_3d.py`, `workbench/canvas.py`, `workbench/ops.py`)**:
  - `Mol.set_bond(..., style="dative")`, `Mol.bridge_gap` (native `CrossingBonds`, explicit or automatic), and `Mol.pi_bond` (`eta2`/`eta3`/`eta5`/`eta6`).
  - `Canvas.noncovalent` (`hbond`, `halogen`, `ts`, `steric`, `noe`/`noesy`/`roesy`/`hmbc`/`cosy`) and `Canvas.noe_arc` emitting smooth cubic-Bezier shafts with secant-aligned solid swallowtail arrowheads from 14 pt tight chords to long arcs.
  - Reaction tree layouts `Canvas.fork`, `Canvas.converge`, and `Canvas.radial` (with automatic radial clearance keeping spoke shafts >= 46 pt), 15 pure-vector scientific icons (`Canvas.icon`), multi-path DFT energy profile diagrams (`Canvas.energy_profile` with `ΔΔG‡` callouts), and 1D graduated/gradient axes (`Canvas.scale_axis`).
  - 12 built-in 3D rigid cage, polyoxometalate, and organometallic catalyst scaffolds (`bcp_111`, `propellane_111`, `bcb_110`, `bch_311`, `cubane`, `ir_ppy2_bpy`, `ir_ppy3`, `ru_bpy3`, `rh2_paddlewheel`, `metalloporphyrin`, `cp2ticl2`, `w10o32`), plus NCBI SNFG branched glycan cartoons (`Canvas.snfg_chain`) and disulfide/side-chain peptide bead chains (`Canvas.peptide_beads`).
  - Registered all new Workbench ops and catalog entries (`rigid_3d_templates`, `scientific_icons`) in `workbench/ops.py` as single source of truth.
- **Native ChemDraw Binary `.cdx` Curve & Protocol Fidelity (`io/normalizer.py`, `workbench/canvas.py`, `canvas/vector_doc.py`)**:
  - Aligned binary `.cdx` encoding and decoding with native ChemDraw object/property tags: `<curve>` (`0x8008`), `CurvePoints` (`0x0A23`) in native `3*N` node-triplet format `(in_handle, anchor, out_handle)`, `CurveType` bitmask (`0x0A08`), `FillType` (`0x0A37`), `NoGo` (`0x0A38`), `Closed` (`0x0A39`), `RotationAngle` (`0x0205`), `FadePercent` (`0x0303`), and implicit-document `.cds`/`.cdx` streams.

## [0.5.11] - 2026-12-15

### Added
- **On-Demand Workbench Catalog (`workbench/ops.py`, `mcp_server.py`)**:
  - Exported single-source-of-truth `WORKBENCH_OPS`, `WORKBENCH_OP_GROUPS`, and `get_workbench_catalog()` from `workbench/ops.py` (including previously missing `set_bond`, `arc_arrow`, `branch_at`, `protect_oh`, `swap_group`, `set_label_just`, `flip_chair`, `truncate`, `box`, `sphere`, `fragment_badge` in the MCP tool schema).
  - Added `chem_catalog(section="workbench")` returning grouped Workbench ops, composable Python `Canvas`/`Mol` primitive signatures, canvas presets, and an executable minimal example.

### Changed & Fixed
- **Progressive Disclosure & Agent Surface Slimming (`SKILL.md`, `AI_SETUP.md`, `mcp_server.py`, `dsh-bundle/README.md`)**:
  - Slimmed `SKILL.md` from a dense parameter dump down to a concise navigation guide (~30-line body, <400 words) delegating template/style/abbreviation/op lookups to `chem_catalog`, with an executable Python `Canvas` + `Mol` starter example.
  - Trimmed bloated MCP tool descriptions (`chem_draw`, `draw_workbench`, `chem_verify`, `chem_catalog`) and the 600-word trailing summary paragraph in `AI_SETUP.md`.
  - Wired `mcp_server._MCP_WORKBENCH_OP_ENUM` directly from `WORKBENCH_OPS` so the MCP schema can never drift behind implemented Workbench operations.
- **Scoped Anti-Bypass Rule & Zero Redundant Verification Ritual (`dsh-bundle/rules/chemsmith-anti-bypass.md`, `dsh-bundle/chemsmith-exoskeleton.mjs`)**:
  - Clarified that the anti-bypass discipline applies specifically to chemical structures, reaction schemes, mechanisms, and CDX/CDXML drawings while leaving ordinary experimental data charts (line/bar/spectra plots) unrestricted.
  - Removed redundant post-draw `chem_verify` calls from `SKILL.md`, `chemsmith-anti-bypass.md`, and `worker.chem` in `chemsmith-exoskeleton.mjs`: `chem_draw` and `draw_workbench` already execute Gate 1 + Gate 2 internally, so `ok: true` proceeds directly to visual PNG inspection (`chem_verify` / `wb_chem_verify` remain available for external `.cdxml` checks, pre-draw validation, QA audits, or mounting `/preview`).

## [0.5.10] - 2026-12-15

### Added
- **Unified Terminal Carbon Policy & Optical Bond-Length Compensation (`core/ir.py`, `layout/mol_assembler.py`, `layout/energy.py`, `recipe.py`, `workbench/mol.py`)**:
  - Unified `terminal_carbons="skeletal" | "hetero_me" | "all_me" | "alkene_ch2" | "all"` (with aliases `explicit_methyl=True` -> `"all_me"` and `explicit_heteroatom_me=True` -> `"hetero_me"`) across `Mol.stamp`, `render_recipe`, `style_overrides`, and layout collision detection—supporting explicit `Me` labels on isolated methyls (6-deoxy sugars, acetonides, steroids, heteroatom methyls) and subscripted `CH₂` on terminal exo-glycal alkenes.
  - Added `label_bond_compensation` (`bool` or `0.0..0.25` BL; `True` defaults to `0.12` BL) to extend degree-1 labeled terminal single bonds along their exact bond vector (`0.00°` angle drift) to compensate for glyph-box halo trimming at large label sizes.
- **Universal Site Bond Styling & Generic Hydroxyl Protection (`workbench/mol.py`, `workbench/ops.py`, `core/ir.py`, `recipe.py`)**:
  - Added `Mol.set_bond(site_or_pair, style="wavy"|"wedge"|"hash"|"bold"|"dashed"|"solid")`, JSON op `set_bond`, and declarative `bond_styles` / `wavy_anomeric=True` across both Workbench and `render_recipe`.
  - Added `ir_apply_protect_oh(ir, pg)` and `protect` support on `render_recipe` items and bare-SMILES `Mol.stamp` so generic or concrete protection (`protect="R"|"PG"|"TES"|"Ac"`) folds directly via native reversible `O-[*]` fragments with full layout collision awareness on monomers and oligosaccharides.
- **Unified Abbreviation Exclusion & Sulfone Context Guard (`superatom/fragment_engine.py`, `layout/mol_assembler.py`)**:
  - Added `abbreviate_exclude` (e.g. `["SO2Me"]`, `["SO2Ph"]`) with chemical formula alias expansion across `Mol.stamp`, `DisplayIntent`, and `render_recipe`.
  - Restricted `Ms` superatom folding to heteroatom parents (`N`/`O`/`S`) so carbon-attached methyl sulfones (e.g. Julia reagent `BT-SO2Me`) remain expanded while `OMs`/`NMs` continue folding normally.

### Changed & Fixed
- **100x+ Single-Molecule & Disaccharide Speedup (`scaffolds/pyranose_chair.py`, `layout/mol_assembler.py`, `layout/scene_layout.py`, `superatom/fragment_engine.py`)**:
  - Replaced full-molecule RDKit 3D ETKDG embedding in ring face detection with an `O(1)` deterministic topological tetrahedral parity solver (falling back only to a bounded `<=14`-atom ring crop for unspecified stereocenters), cutting bulky silyl disaccharides (e.g. hepta-TES lactose) from `~22s` to `<0.1s` cold and `~0.01s` cached.
  - Added canonical in-process LRU caching in `assemble_molecule` and `default_abbreviation_registry`, and eliminated redundant `match_all` scans when `orientations` is empty.
- **Strict Zero-Tilt Carbohydrate Disaccharides & Discrete Vertical Label Flips (`layout/mol_assembler.py`, `layout/energy.py`, `gates/geometry_gate.py`)**:
  - Removed non-zero carbohydrate ring rotations (`±15°/±25°`) from normal multi-scaffold assembly, defaulted right-acceptor `C6–OPG` on `1→4`/`1→3` disaccharides to flip cleanly outward (`-30.0°` over `O5`), locked all axial scaffold shafts strictly vertical (`±90.0°`), and skipped blind continuous angle sweeping when zero collision hotspots exist.
  - Synchronized vertical 2-state label flipping (`OTES ↔ TESO`, `OAc ↔ AcO`, `OH ↔ HO`) across `energy.py`, `mol_assembler.py` (using real font metrics), and `geometry_gate.py` (`LabelJustification` on `Element` nodes), and allowed downward wavy anomeric bonds in Gate 2 without angle warnings.

## [0.5.9] - 2026-12-15

### Added
- **Perpendicular Wavy Truncation Primitive (`Mol.truncate`, `ops.py`)**:
  - Added `Mol.truncate(site, dir="auto", replace=None, keep_atom=False, ...)` and JSON op `truncate` to emit standard ChemDraw perpendicular `LineType="Wavy"` scission cut bars (`-⌇`) at any ring or terminal site.
  - Replacing a terminal placeholder (`replace="OH"|"OMe"|...`) preserves original wedge/hash stereochemistry; extending with `keep_atom=True` automatically reduces protic terminal valence (`OH -> O`, `SH -> S`, `NH2 -> NH`) at a natural 120° angle; truncation endpoints are automatically exempted from `show_terminal_me()` and survive transforms and `.csmith.json` round-trips.
- **Native 3D Shaded Spheres & Fragment Legend Badges (`Canvas.sphere`, `Canvas.fragment_badge`, `ops.py`)**:
  - Added `Canvas.sphere(at=..., label=..., radius=..., color="#F5E3E3", orbital_type="sShaded")` (and JSON op `sphere`) emitting native ChemDraw `OrbitalType="sShaded"` 3D radial-gradient spheres with full `Center3D`/`MajorAxisEnd3D`/`MinorAxisEnd3D` geometry and `.csmith.json` round-trip.
  - Added `Canvas.fragment_badge(label, mol, symbol="≡", sphere=False, box=True, truncate_site=..., ...)` (and JSON op `fragment_badge`) for one-line publication-grade legend cards such as `Man ≡ [structure + wavy cut]` or `[3D sphere] ≡ [structure + wavy cut]`.

### Fixed
- **Horizontal Flat-Pentagon Furanose–Pyranose Disaccharide Layout (`scaffolds/furanose_haworth.py`, `layout/mol_assembler.py`, `layout/energy.py`)**:
  - Added strict SO(3) `R_y(180°)` `left_anomer` support to `_layout_flat_pentagon` (keeping `O4` upright at the top, crisp regular pentagon geometry, and exact Gate 1 chirality invariance).
  - Updated multi-scaffold disaccharide assembly to expand sterically bulky `flat_pentagon` furanose donors horizontally (e.g. `α-D-Manf-(1→6)-α-D-Galp` diacetonides and axial `α-D-Manf-(1→2)-α-D-Manp`) while keeping both carbohydrate scaffolds strictly upright (`0.0°`) before ever considering `±25°` ring tilts or bicyclic `[3.3.0]` envelope fallbacks.
- **White-Filled Background Boxes & `sShaded` Orbital Fallback (`workbench/canvas.py`, `workbench/mol.py`, `canvas/vector_doc.py`)**:
  - Enforced strictly monotonic layered `Z` ordering across `page_bg < page_mid (including inner <fragment> children) < page_fg` and guarded `vector_doc.py`'s white-pill overlay heuristic so multiple `Canvas.box(..., fill="#FFFFFF", layer="background")` cards never obscure their borders or enclosed molecules.
  - Emitted full `MinorAxisEnd3D` / `OvalType` attributes for `sShaded` orbital decorations in `Mol.to_xml()` and added a circular `ry = rx` fallback in `vector_doc.py` when `MinorAxisEnd3D` is omitted.
- **Smooth Cubic-Bezier Round Parentheses & Symmetric Anhydride Bracket Clearance (`render/png_renderer.py`, `render/svg_renderer.py`, `layout/mol_assembler.py`, `gates/geometry_gate.py`)**:
  - Upgraded `VBracket` `Round` parentheses to smooth cubic Bezier curves with height-adaptive lip curvature, expanded symmetric anhydride bridge clearance so right parentheses clear ortho substituents cleanly, and corrected the built-in `mnba` template SMILES to 2-methyl-6-nitrobenzoic anhydride (defaulting to a symmetric expanded butterfly pose).

## [0.5.8] - 2026-12-15

### Added
- **Analytic Catalytic-Cycle Arc Arrows & 0.00 pt Coincident Branching (`workbench/canvas.py`, `workbench/ops.py`)**:
  - Added `Canvas.arc_arrow(src, dst, sagitta|bulge, cw, label=...)` and `Canvas.branch_at(arc, t, to|from_pt, ...)` (alias `branch_from`), plus JSON ops `arc_arrow` / `branch_at` / `branch_from` and `[arc_name, t]` anchor notation.
  - Every arc handle exposes `.point(t)`, `.tangent(t)`, `.normal(t)`, and `.offset_point(t, dist)` so exiting/entering catalytic-cycle branches meet the parent arc with exact 0.00 pt coincidence, automatic tangent-aligned curvature, optional headless smooth merge (`arrowhead="None"`), dashed arc support, and lossless `.csmith.json` round-trip.
- **New First-Class Generic Templates & Double-Bond Shorthand (`workbench/mol.py`, `workbench/gallery.py`)**:
  - Added one-line `generic_lactone` (`C1=O`), `generic_spiroketal` (strictly vertical 90.0° axial `C1-O`), `generic_singlet_carbene` (vertical empty p-lobes + horizontal shaded sp2 cloud + centered `LonePair`), and `generic_radical_orbital` (upper empty p-lobe + axial shaded lower lobe + centered `Electron`), refreshed in both built-in Visual Template Gallery PNG sheets.
  - `Mol.attach()` and `Mol.stamp(..., c1="=O"|"=CH2")` now recognize leading `=` / `#` prefixes as genuine double/triple bonds rather than single-bond text strings.

### Fixed
- **Automatic Glycerol Sidechain Collision Avoidance on Axial-Substituted Ketoses (`scaffolds/pyranose_chair.py`)**:
  - Added rigid subtree rotation search around C7 (with exact RDKit 2D wedge/hash stereo recomputation) whenever a glycerol sidechain (e.g. `5C2` D-Kdo C7–OAc) would collide with an axial-UP ring substituent such as `C3–SMe`/`C3–STol`, keeping both Gate 1 stereochemical identity and Gate 2 zero-error/zero-warning clearance intact.
- **Strictly Vertical Axial `C1–O` on `[4.5]`-Spiroketals (`layout/mol_assembler.py`)**:
  - Anchored spiro rigid-body alignment to any strictly vertical axial lock vector (`±90.0°`) when joining 5/6/7-membered spiro rings, eliminating the ~1.67° inward tilt caused by splitting pentagon-vs-chair angle differences onto vertical bonds.
- **Tighter Carbene/Radical Orbital Electron Centering & Bold Table Column Widths (`workbench/mol.py`, `workbench/rich.py`)**:
  - Refined carbene `LonePair` placement to the orbital lobe visual belly (`0.62 * orb_len`) with snug interior dot spacing, and increased bold span width compensation (`1.06 -> 1.12`) so highlighted bold rows in `Canvas.table` keep comfortable column breathing room under default padding.

## [0.5.7] - 2026-12-15

### Added
- **Built-in Visual Template Gallery (`workbench/gallery.py`, `assets/gallery/*.png`, `cli.py`, `mcp_server.py`)**:
  - Shipped two pre-rendered high-resolution grid galleries (`gallery_sugar_intermediates.png` and `gallery_templates_and_decorations.png`) where every card renders the real engine output directly above its exact one-line copy-paste `Mol.stamp(...)` / `Mol.decorate(...)` call.
  - Surfaced `visual_gallery` absolute PNG paths directly in MCP `chem_catalog(section="gallery" | "templates")` and added `chemsmith gallery [--out-dir DIR] [--rebuild] [--cdxml]` CLI + `generate_template_gallery()` / `get_builtin_gallery_paths()` Python API so multimodal agents can inspect native templates visually before drawing.
- **First-Class One-Line Generic `(OPG)n` Skeletons & Reactive Intermediates (`workbench/mol.py`, `workbench/ops.py`)**:
  - Added direct `Mol.stamp(...)` / `draw_workbench` templates with natural `pg` (alias for `protect`), `c1`, `c1_dir` (`auto`/`wavy`/`alpha`/`beta`/`eq`/`ax`), and `counterion` arguments: `generic_pyranose_4c1`, `generic_pyranose_1c4`, `generic_exo_glycal`, `generic_endo_glycal`, `generic_4h3_oxo`, `generic_3h4_oxo`, `generic_4h3_sideon_oxo`, `generic_oxo_chair_4c1`, `generic_furanose_oxo`, `generic_c1_radical`, `generic_c1_carbene`, `generic_haworth_donor`, and `generic_haworth_oxo`.
  - Concrete protecting groups on named templates (e.g. `Mol.stamp("oxo_4h3", pg="Bn"|"Ac")`) now preserve full ring substituents instead of triggering Markush stripping.
- **Verbatim Literal Text Mode (`workbench/rich.py`, `workbench/canvas.py`, `workbench/ops.py`)**:
  - Added `literal=True` to `parse_workbench_text()` and `Canvas.text()` so code snippets, filenames, and IDs containing underscores (such as `generic_4h3_oxo`) render verbatim without chemical subscript parsing.

### Fixed
- **Explicit Conformer Override on Bare 5/6-Ring Oxocarbeniums (`scaffolds/pyranose_chair.py`, `scaffolds/furanose_haworth.py`, `scaffolds/base.py`)**:
  - Expanded explicit conformer allow-lists so bare/unhydroxylated pyranosyl and furanosyl oxocarbenium rings (e.g. `CC1=[O+]CCCC1` with `conformer="4H3"`, or `CC1=[O+]CCC1` with `conformer="3E"`) strictly honor the requested half-chair/envelope conformer instead of falling back to flat polygons.
- **`generic_haworth` Oxocarbenium `anomeric_group` Attachment (`layout/scene_primitives.py`)**:
  - Allowed `variant="oxocarbenium"` / `"oxo"` to attach explicit C1 `anomeric_group` labels (such as `CH2E` on ketosyl oxocarbeniums) via a clean plain sp2 bond while shifting any `counterion` right to prevent collisions.
- **Lossless Page-Level Decoration Extraction & Markush Crossing Halos (`workbench/mol.py`, `gates/geometry_gate.py`)**:
  - `Mol.stamp()` now preserves page-level `Symbol` (`CirclePlus`, `Electron`, `LonePair`), `Orbital`, and `Line` (e.g. `generic_haworth` left wavy scission line) graphics with full transform/bbox/CDXML/`.csmith.json` round-trip fidelity.
  - `Mol.markush()` now registers mutual `CrossingBonds` halos with the crossed ring edge and avoids crossing ring-centered `C4-C3` on side-on `4H3_sideon`/`3H4_sideon` conformers (choosing the clean outer `C4-C5` edge instead), achieving zero Gate 2 errors across all generic templates.

## [0.5.6] - 2026-12-15

### Added
- **Native Electronic Symbol & Orbital Decoration Primitives (`workbench/mol.py`, `workbench/ops.py`)**:
  - Upgraded `Mol.decorate()` so `lone_pair`, `radical`, `circled_plus`, and `circled_minus` emit native ChemDraw `<graphic GraphicType="Symbol" SymbolType="..."/>` elements positioned along the atom's widest open exterior angular bisector (instead of floating punctuation text), with full translation/flip/rotation/bbox and byte-exact `.csmith.json` round-trip support.
  - Added one-word reactive-intermediate primitives: `carbene` / `carbene_shaded` (shaded orbital cloud + native `LonePair` inside), `orbital` / `lobe_shaded` / `lobe` / `lobe_filled`, and double-lobe `p_orbital` / `p_shaded` / `p` / `p_filled`.
- **Anti-Shortcut Electronic Symbol Lint (`gates/geometry_gate.py`)**:
  - Added a soft `text_pseudo_electronic_symbol` warning when standalone `":"`, `"•"`, or `"·"` text sits directly adjacent to a molecule atom, nudging agents toward native `LonePair`/`Electron` symbols.

### Fixed
- **Proportional `BondLength`/`LineWidth` Scaling for `LonePair` and `Electron` Symbols (`canvas/vector_doc.py`)**:
  - Replaced hardcoded `dot_radius=1.1` / `r=2.0` constants with proportional document scaling (`max(0.082 * bond_len, 1.28 * line_width)`), making lone pairs and radical electrons crisp and well-balanced at both compact ACS (`14.4 pt`) and large thesis (`25.2 pt`) scales while respecting explicit tangent spacing.
- **ChemDraw-Authentic Shaded, Filled, Empty & Double-Lobe `Orbital` Rendering (`canvas/vector_doc.py`, `render/png_renderer.py`, `render/svg_renderer.py`)**:
  - Added soft translucent radial-gradient cloud shading for `lobeShaded` / `pShaded` / `sp3Shaded` (in both SVG `<radialGradient>` and PNG), true symmetric two-lobe rendering for `p` / `pShaded` / `pFilled`, transparent empty-outline rendering (`fill="none"`) for `lobe` / `p`, and background-aware layering (`z=12.0`) so orbital clouds sit gently behind bonds and electron dots without obscuring sugar rings.

## [0.5.5] - 2026-12-15

### Added
- **Unified `sugar_truth` & General Organic Template Bar + Structural Inspection (`workbench/mol.py`, `layout/models.py`, `pipeline.py`, `mcp_server.py`)**:
  - Wired all 21 PubChem-verified `sugar_truth` monosaccharides (`alpha-D-Neu5Ac`, `beta-D-Glcp`, `alpha-L-Rhap`, `beta-D-Ribf`, etc.) and common organic scaffolds/reagents (`estrane`/`steroid`, `piperidine`, `indole`, `norbornane`, `adamantane`, `pph3`, `dmap`, `tempo`, `mnba`, `selectfluor`) directly into `Mol.stamp()` and `draw_workbench` (`template` / `sugar_spec` / `subs` / `protect`), eliminating manual `@`/`@@` SMILES typos.
  - Added `Mol.inspect()`, `molecules_summary` in `run_workbench_ops`, and `structure_summary` in `draw_from_ir` reporting matched conformers (`4C1`, `1C4` / `2C5`, `haworth`, `flat_hexagon`) and per-carbon substituent `(up/down, eq/ax)` orientations.
  - Surfaced both `workbench_templates` and `sugar_truth_templates` in `chem_catalog(section="templates")`.
- **Unified Canvas Protocol, Observation Loop & `Canvas.from_cdxml` Bridge (`workbench/canvas.py`, `workbench/ops.py`, `canvas/vector_doc.py`, `mcp_server.py`)**:
  - Unified positioning (`at=[x, y]`, `at="handle"`, `at=[handle, site]`, or `x`/`y`), endpoints (`from`/`to` and `src`/`dst`), and target selectors (`target`/`targets`/`around`/`items`/`members`) across all Workbench ops, with `Did you mean` suggestions on misspelled templates, handles, or ops.
  - Added native `Canvas.box(..., layer="background" | "foreground" | "mask")` with automatic top-header clearance, strict monotonic page-level `Z` ordering (`page_bg < page_mid < page_fg`), lossless `.csmith.json` round-trip, and `vector_doc` respect for explicit `Z > max_arrow_z` masking/foreground layers.
  - Added `layout_map` (per-handle page `bbox`, `cx`, `cy`) and automatic lightweight `gate2` geometry verification to `Canvas.save()` / `draw_workbench`.
  - Added `Canvas.from_cdxml(...)` and `load_cdxml` in `run_workbench_ops` / MCP `draw_workbench` so `chem_draw` outputs or external `.cdxml` files import directly into Workbench for live editing.
- **Direct Chemical Editing Primitives (`workbench/mol.py`, `workbench/ops.py`)**:
  - Added `Mol.flip_chair(conformer=None)` (in-place `4C1 <-> 1C4` / `5C2 <-> 2C5` / `4H3 <-> 3H4` ring flip preserving canvas center & edit history), `Mol.set_label_just(target, justification)` (left/right/center label orientation without distorting bond angles), `Mol.swap_group(old, new, sites=None)` (geometry-preserving substituent swap with automatic left/right flipping), and exposed `flip_chair`, `set_label_just`, `swap_group`, and `protect_oh` as Workbench ops.
- **High-Frequency Superatom Abbreviations & Custom `O-[* label=X]` Folding (`assets/standard/abbreviations.json`, `superatom/fragment_engine.py`, `core/rich_text.py`, `io/cdxml_writer.py`, `gates/identity_gate.py`)**:
  - Added `NAc2` (`Ac2N`), `NBoc2` (`Boc2N`), `SO2Ph` (`PhO2S`), `OSO2Ph` (`PhO2SO`), `NHSO2Ph` (`PhO2SHN`), `OBoc`, and `OPh` with idempotent left-facing reversal rules.
  - Added universal lossless folding for 2-atom custom protecting-group stubs (`O-[* label=Ppg]` -> `OPpg` / `PpgO`, `S-[* label=R]` -> `SR` / `RS`) preserving inner `GenericNickname` nodes for Gate 1 isomorphism and ChemDraw Expand Label.
- **Glyph-Aware Clearance for Di-Heteroatom 3-Membered Spiro Rings (`scaffolds/pyranose_chair.py`, `gates/geometry_gate.py`, `layout/mol_assembler.py`)**:
  - Dynamically scales 3-membered spiro ring edge length from `label_size / bond_len` whenever both ring vertices bear explicit heteroatom labels (e.g. diaziridine `NH-NH`, diazirine `N=N`, dioxirane `O-O`) so connecting bonds remain crisp across both `thesis_clean` and compact `standard_acs` styles with zero Gate 2 warnings.

### Fixed
- **Prevented Concrete `protect="Bn"` Misclassification as Markush Pattern (`workbench/mol.py`)**:
  - Tightened `_is_markush_protect_pattern()` so concrete protecting groups ending in `"n"` (such as `"Bn"`) no longer trigger Markush substituent stripping.

## [0.5.4] - 2026-12-15

### Fixed
- **Strict `±90.0°` Vertical Haworth Furanose & Pyranose Axial Bonds via Semantic Label Justification (`scaffolds/furanose_haworth.py`, `scaffolds/pyranose_chair.py`, `layout/mol_assembler.py`, `io/cdxml_writer.py`, `canvas/vector_doc.py`)**:
  - Removed all artificial `1.5°–4.0°` bond tilts previously used on Haworth furanose `C2`/`C3` vertical bonds (`94°`/`86°`, `92.5°`, `-91.5°`/`-88.5°`, `3E` `-92°`/`-88°`) and pyranosyl oxocarbenium `4H3`/`3H4`/`4E` axial shafts (`-94.0°`), locking all vertical/axial shafts to exact `±90.000°` (`dx == 0.0`).
  - Controlled left/right substituent text orientation (`BnO`/`HO` on `C3` facing left; `OBn`/`OH` on `C2` facing right, or left away from `C1-DOWN` on Remdesivir) cleanly through explicit semantic `label_just_hints` (`LabelJustification`) across superatom `Fragment`s and plain heteroatom `Element`s in both CDXML export and SVG/PNG rendering.
- **Preserved `CrossingBonds` Front/Rear Z-Order in Workbench `Mol` Export (`workbench/mol.py`)**:
  - Emitted `<b Z="..."/>` elements sorted by original bond `z` in `Mol.to_xml_elements()` so crossed bonds (such as `4H3` oxocarbenium `C2-OBn` crossing rear `O5-C5`) always retain exact front/rear layering in Workbench canvases.
- **Tinted `RoundEdge` Background Cards Stay Behind Arrows (`canvas/vector_doc.py`)**:
  - Restricted elevated `z = 62.0` layering on `RoundEdge Filled` rectangles strictly to pure white (`#FFFFFF`) arc-masking pills; tinted rounded background cards (e.g. `#E0E7EF`) now render at `z = 2.0` cleanly behind arrows (`z = 50.0`) and molecules.

## [0.5.3] - 2026-12-15

### Added
- **Symmetric Anhydride Shorthand in Workbench (`workbench/mol.py`)**:
  - Added `anhydride_shorthand="bracket2" | "square"` (alias `symmetric_anhydride_shorthand`) to `Mol.stamp(...)` and Workbench `stamp` ops, preserving native ChemDraw curved parentheses (`(ArCO)₂O`) or square brackets (`[ArCO]₂O`) + subscript `2` + bridging `O` as live molecule decorations that translate, flip, rotate, recolor, measure ink bounds, and round-trip byte-for-byte in `.csmith.json`, while keeping full expanded anhydrides as the default.
- **Flat Regular Hexagon Twist-Boat Projection for `1,2:3,4`-Diacetal Pyranoses (`scaffolds/pyranose_chair.py`, `core/ir.py`, `workbench/mol.py`, `mcp_server.py`)**:
  - Added `conformer="flat_hexagon"` (`flat` / `hexagon`) and selective `conformer="diacetonide_flat"` (`twist_boat_flat` / `diacetonide_gal_flat`) plus named Workbench template `Mol.stamp("diacetonide_gal_flat")` (`diacetonide_gal`) for `1,2:3,4-di-O-isopropylidene-α-D-Galp` (CAS 4064-06-6) and other bis-acetal pyranoses.
  - Renders the literature-standard flat-top regular hexagon with plain solid ring bonds, exact regular-pentagon fused 1,2- and 3,4-dioxolanes, explicit stereochemical wedges/hashes on all five chiral centers (`Gate 1 = True`), full 3D `flip_h`/`flip_v` support, and selective multi-sugar disaccharide stitching (keeping normal pyranose donors in `⁴C₁` chairs while rendering the diacetonide galactose acceptor as a flat hexagon).
- **Native ChemDraw Vector Screening Table Primitive (`workbench/canvas.py`, `workbench/ops.py`, `mcp_server.py`)**:
  - Added `Canvas.table(...)` and Workbench/MCP `table` op generating pure editable ChemDraw vector reaction/condition screening tables (`three_line`, `shaded_header`, `plain`) directly beneath centered reaction schemes: automatic rich-text column sizing (native `<s face="32">` / `<s face="64">` subscripts/superscripts & Symbol Greek), smart chemistry column alignment, automatic side-by-side two-column splitting with a vertical dashed center divider when `len(rows) > split_after` (default `10`), bold/tinted optimal row highlighting, width-wrapped bottom footnotes, and byte-for-byte `.csmith.json` round-trip.

### Fixed
- **Byte-for-Byte `.csmith.json` Round-Trip on Folded Superatom Inner Fragments (`workbench/mol.py`)**:
  - Normalized `inner_fragment.tail = None` during XML serialization so rehydrated `.csmith.json` canvases emit byte-for-byte identical `.cdxml` even when folded superatoms (`NO₂`, `CF₃`, `OBn`) carry pretty-printed source XML tails.

## [0.5.2] - 2026-12-14

### Fixed
- **Full Symmetric Anhydrides in Workbench (`Mol.stamp`) & Rotatable-Branch Superatom Clearance (`workbench/mol.py`, `layout/mol_assembler.py`)**:
  - Defaulted `Mol.stamp()` to `collapse_symmetric_anhydrides=False` so symmetric anhydrides such as MNBA (`2-methyl-6-nitrobenzoic anhydride`) render as complete 21-node (25-heavy-atom) symmetric structures rather than being truncated when page-level curved parentheses are stripped.
  - Added general `_resolve_rotatable_branch_label_collisions(...)` in `mol_assembler.py`: when folded superatom labels collide or crowd (`< 3.0 pt`), achiral rotatable single-bond branches (such as ortho-substituted aryl rings across `C(aryl)–C(=O)`) perform exact 180° dihedral reflections (preferring symmetric paired flips when bilateral symmetry is preserved), cleanly orienting both ortho `NO2` groups outward with zero collisions.
- **β-C-Glycoside `C1`/`C5` Disambiguation (`scaffolds/pyranose_chair.py`)**:
  - Fixed `_is_sugar_het_or_generic` and `_score_as_c1` when both `C1` and `C5` carry `-CH2-[*]` branches (e.g., `C1–CH2–R` vs `C5–CH2–OBn`/`BnO`), preventing `C1`/`C5` swaps that inverted D-pyranoses into upside-down `¹C₄` chairs.
- **Rich Unicode Subscripts/Superscripts, `blocked` Arrow Alias, Concrete `protect=` on Disaccharides & Windows Console Encoding (`workbench/rich.py`, `core/rich_text.py`, `workbench/canvas.py`, `workbench/mol.py`, `cli.py`)**:
  - Normalized Unicode subscript (`₀–₉`, `ₐ–ₓ`, etc.) and superscript (`⁰–⁹`, `ᵃ–ᶻ`, `⁺`, `⁻`) characters in captions and arrow conditions into native CDXML `<s face="32">` / `<s face="64">` runs (e.g., `Cp₂TiMe₂`, `Ph₃PAuNTf₂`, `49%ᵃ`) so they render natively in ChemDraw without missing-glyph tofu boxes.
  - Added `"blocked"`, `"no_reaction"`, and `"nr"` as crossed-out (`×`) arrow style aliases alongside `"no_go"` in `Canvas.arrow()` / `Canvas.step()`.
  - Added `Mol.protect_oh()` and concrete protecting-group support in `Mol.stamp(..., protect="TES" | "TBS" | "Bn" | ...)` so free `-OH` groups on disaccharides and sugar lactones are capped in place (`OTES` / `TESO`) with crowd-aware vertical justification instead of stripping rings.
  - Added safe `stdout`/`stderr` `errors="replace"` reconfiguration in `cli.py` to prevent `UnicodeEncodeError` on Windows GBK consoles when outputting Greek/symbol characters.
- **`[3.3.0]` Bicyclic Furanosyl Oxocarbenium Conformer Support Across All Diastereomers (`scaffolds/furanose_haworth.py`)**:
  - Honored explicit `oxocarbenium_conformer="bicyclic_330"` (`furanose_oxo_bicyclic_330` / `3E` / `E3`) in `FuranoseHaworthPlugin`, auto-routed both `cis-UP` and `cis-DOWN` 2,3-acetonide furanosyl oxocarbeniums to `_layout_envelope_330`, and routed C4-DOWN 5,6-acetonides rightward-down (`+76°` / `+16°`) to eliminate overlap with lower-left `cis-DOWN` 2,3-acetonides across all four diastereomers.

## [0.5.1] - 2026-12-14

### Added
- **Reversible Live Canvas Document (`.csmith.json`) & In-Place Live Editing (`workbench/canvas.py`, `workbench/mol.py`, `workbench/ops.py`)**:
  - Added lossless `Canvas.to_doc()` / `Canvas.from_doc()` / `Canvas.save_doc()` / `Canvas.load_doc()` and `Mol.to_doc()` / `Mol.from_doc()` (`schema_version: "0.5.1"`), preserving stable semantic object IDs, `semantic_role` tags (`reactant`, `product`, `failed_product`, `intermediate`, `reaction_arrow`, `footnote`, `citation`, `title`, `subtitle`, `section_header`), tags, groups, presets, frames, rich spans, folded superatom inner fragments, and exact coordinates for bit-for-bit identical `.cdxml` round-trips.
  - Added optional `emit_doc=True` sidecar export to `Canvas.save(...)`, `run_workbench_ops(...)`, CLI `chemsmith workbench --emit-doc`, and MCP `draw_workbench`, plus `load_doc` reloading and in-place canvas edit methods/ops (`recolor`, `dim`, `set_text`, `set_style`, `set_role`, `remove`, and `ItemHandle.mol`).
  - Added chemical motif introspection on `Mol` (`dominant_color`, `is_dimmed`, `has_explicit_terminal_me`, `detect_motifs` detecting `diacetonide_furanose`, `acetonide`, `exo_glycal`, `pyranose`, `furanose`, `oxocarbenium`, `aromatic`).
- **Semantic Edit Diff & Rationale-Annotated Corpus Journal (`workbench/journal.py`, CLI `chemsmith feedback`)**:
  - Added `diff_docs(before_doc, after_doc)` emitting clean semantic deltas (`dim`, `recolor`, `show_terminal_me`, `set_style`, `set_text`, `move`, `resize_arrow`, `set_role`, `flip_h`/`flip_v`/`rotate`, `set_frame`, `add`, `remove`) enriched with proximity-computed `nearby_labels`, detected chemical `motifs`, and `is_long_text` context.
  - Added `record_edit_feedback(...)`, `load_journal(...)`, and opt-in `export_anonymized_corpus(...)` appending structured 4-tuple records (`context`, `delta`, `rationale: {categories, note}`, `scope: "this_figure_only" | "local_lab_preference" | "universal_chemistry_rule"`) to strictly local `~/.chemsmith/corpus/edit_journal.jsonl` (or `$CHEMSMITH_HOME/corpus/`) with optional aligned `(intent, before_doc, events, after_doc)` trajectory archiving.
- **Local Learned Preference Pack & Cold-Start Feedback Loop (`workbench/prefs.py`, `workbench/paths.py`, CLI `chemsmith prefs`, MCP `chem_catalog` & `draw_workbench`)**:
  - Added `promote_preferences_from_journal(...)`, `pin_preference_rule(...)`, `load_preferences(...)`, `apply_preferences_to_canvas(...)`, and `format_preference_brief(...)`, distilling recurring or pinned `local_lab_preference` / `universal_chemistry_rule` rationales (while strictly excluding `this_figure_only` edits) into `~/.chemsmith/packs/learned/preferences.json`.
  - Cold-start `Canvas` / `run_workbench_ops` / `draw_workbench` sessions automatically apply matching deterministic local rules (such as dimming `failed_product` molecules to `#808080`, labeling explicit `Me`/`=CH2` on acetonide furanoses, and applying lab slide font sizes) without clobbering explicit user overrides (opt-out via `use_local_prefs=False`), while `Canvas.from_doc()` defaults `use_local_prefs=False` to preserve saved documents identically.
  - Added CLI subcommands `chemsmith feedback` and `chemsmith prefs (list | brief | promote | journal | export)`, added `section="preferences"` to MCP `chem_catalog`, and added `load_doc`, `emit_doc`, `use_local_prefs`, and `feedback` hooks to MCP `draw_workbench` while preserving the converged 7-tool MCP surface.
  - Persisted architectural specification in `docs/DESIGN_V051_HUMAN_IN_THE_LOOP.md`.

### Fixed
- **Vertical Arrow Label Clearance & Default Footnote Left-Alignment (`workbench/canvas.py`)**:
  - Offset vertical reaction arrow `above`/`below` labels cleanly to the right/left sides of vertical shafts instead of colliding directly across the arrow line.
  - Defaulted `Canvas.text(..., at=(x, y), semantic_role="footnote" | "citation" | "long_note" | "section_header")` to `just="Left"` when `just` is omitted, preventing long left-margin notes from extending past `x = 0` and shifting locked 16:9 slides rightward.

## [0.5.0] - 2026-12-14

### Added
- **Agent-Native ChemDraw Workbench (`chemsmith.workbench`, MCP `draw_workbench`, CLI `chemsmith workbench`)**:
  - Added live editable `Mol` + `Canvas` primitives (`Canvas`, `Mol`, `run_workbench_ops` exported top-level from `chemsmith`) mirroring ChemDraw's orthogonal workflows with zero raw XML authoring: `stamp`, `clone`, `markush`, `clear_site`, `clear_charge`, `attach`, `set_label`, `recolor`, `dim`, `show_terminal_me` (with `include_alkene_ch2`), true 3D `flip_h`/`flip_v`, `rotate`, `place`, `step` (auto-measuring condition text width and aligning `ring_cy`), `bracket`, `arrow` (including `parallel_2`, `dashed`, `no_go`, `eq`, `retro`), `curved_arrow`, `text`, `divider`, `align`, `distribute`, `group`, and `Canvas.for_slide`.
  - Added the 7th converged MCP tool `draw_workbench` (with `"auto"` / `"custom"`-first preset schema) and `chemsmith workbench` CLI subcommand, exporting DTD-valid `.cdxml`, pure-Python binary `.cdx`, `.png`, and `.svg`.
- **Fixed-Width Invisible White Locking Frame & Canvas Presets (`workbench/canvas.py`, `workbench/ops.py`, `recipe.py`, `mcp_server.py`)**:
  - Added fixed-width pure-white unfilled locking frames (`frame_width_pt` / `canvas_frame_width_pt`, `white_frame=True`) and `Canvas` presets (`paper`, `thesis_a4` at `1300.0 pt`, `slide_16_9` at `1056 × 594 pt`) across both `Canvas` and `render_recipe`.
  - Locks identical printed bond-length scale (`< 1%` variance) between narrow single molecules and wide multi-step reactions in Word/PowerPoint, prevents ChemDraw OLE size jumps after double-click editing, preserves exact width across binary `.cdx` round-trips, and reports `frame_overflow_warning` when content exceeds the locked frame width.
- **Correctness-by-Construction Single-Molecule & Chemistry Upgrades (`scaffolds/bicyclic_and_metallocene.py`, `scaffolds/pyranose_chair.py`, `core/label_truth.py`, `core/ir.py`, `layout/pose_seed.py`, `layout/mol_assembler.py`, `layout/scene_layout.py`, `layout/scene_primitives.py`, `gates/identity_gate.py`, `stoich.py`)**:
  - Added true 3D `y_flip` (`transform: "rotate_180_h"` / `Mol.flip_h`) preserving absolute stereochemistry on pyranose chairs with front-bottom `Bold` `O5–C5`.
  - Added `norbornane` (`exo`/`endo`-norborneol) and `bicyclo[2.2.2]octane` (`DABCO`) scaffolds (`37` registered `RING_TEMPLATES` total) with plain-solid 3D cage projections (zero spurious cage wedges) and exact `lift_3d` verification, plus plain-solid equatorial `C7–Ph` `lift_3d` verification on `4,6-O-benzylidene` acetals.
  - Added cyclic α-oxy `[C+]–O` ↔ `C=[O+]` resonance canonicalization in `core/ir.py` and `gates/identity_gate.py` (eliminating `AtomValenceException` and recognizing resonance equivalence cleanly in Gate 1).
  - Added `PoseSeed` forward-only reaction-chain pose inheritance (`inherit_pose: true` default + explicit `clone` + local `edits`) keeping `0°` core orientation drift across `donor → oxocarbenium → product` chains.
  - Added Layer 0 single canvas truth (`core/label_truth.py` `resolve_chem_label` + `VisualFrame`), compact `AuPPh3` (`Ph3PAu`) superatom folding, compact horizontal axial `O–CH2–CF3` and downward-right `C1–CH2–C(=O)–Ph` sidechain refinement, strict vertical `C4` axial locking (`dx == 0`), `explicit_heteroatom_me=True` terminal heteroatom-methyl labeling, `fishhook` single-electron curved arrow standoff (`HalfLeft`/`HalfRight`), and 4-decimal `hrms` adduct ions (`[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M-H]-`, `[M+Cl]-`) alongside `exact_mass` in `chem_stoich`.
- **Universal Chemistry Extensibility & Anti-Bypass Discipline (`mcp_server.py`, `docs/CUSTOM_PACKS.md`, `docs/ARCHITECTURE_V05.md`, `dsh-bundle/rules/chemsmith-anti-bypass.md`)**:
  - Updated MCP dropdown schemas to lead with `"auto"` and include `"custom"` so agents across every chemistry domain are never boxed into rigid presets.
  - Added zero-code custom pack documentation (`docs/CUSTOM_PACKS.md`), v0.5 architecture specification (`docs/ARCHITECTURE_V05.md`), and anti-bypass agent discipline rule (`dsh-bundle/rules/chemsmith-anti-bypass.md`).

## [0.4.6] - 2026-12-14

### Fixed
- **Haworth Furanose Quaternary Anomeric `C1` Strict Verticality (`scaffolds/furanose_haworth.py`, `scaffolds/base.py`, `layout/energy.py`, `layout/mol_assembler.py`)**:
  - Locked quaternary chiral anomeric `C1` substituents on Haworth furanoses (such as Remdesivir hemiketal `C1-OH` and `C1'-CN` nucleosides, and 1-*C*-aryl hemiketals) strictly vertical at `-90.0°` (β-UP, `dx == 0.0`) and `+90.0°` (α-DOWN, `dx == 0.0`) with `ExocyclicSite.lock_angle=True` so peripheral relaxation never splays them outward into a slanted V.
  - When `C1` and `C2` both carry DOWN substituents, tilted `C2`-DOWN subtly inward (`2.5°`) so `C2-OBn` right-justifies cleanly LEFT (`BnO`) into the open bay beneath `C3–C2` with zero collision against `C1-OH` / `C1-CN`, while fused nucleobases orient cleanly into the upper-right open space and pass Gate 1 (`lift_3d`) and Gate 2 with zero errors or warnings.
- **Bare THP / Sugar δ-Lactone `4C1` Chair Recognition Under `markush_protect` or Explicit Chair `conformer` (`scaffolds/pyranose_chair.py`, `scaffolds/base.py`, `layout/models.py`, `layout/mol_assembler.py`, `layout/scene_layout.py`, `layout/scene_primitives.py`)**:
  - Added intent-gated bare pyranose matching: when `intent.markush_protect` is set OR `intent.conformer` explicitly requests a pyranose chair (`chair`, `chair_4c1`, `4c1`, `chair_1c4`, `1c4`), any 6-membered endocyclic-`O` ring (including δ-valerolactone `O=C1CCCCO1`, wildcard hemiketals `O[C@@]1([*])CCCCO1`, and `C1`-trifluoroethyl hemiketals) renders as a crisp `4C1`/`1C4` chair with `C1` on the right, `O5` at upper-right, and `(OR)n` crossing `C3–C4` on the left (zero `O` vs `(OR)n` collisions), while plain THP solvents and unsubstituted lactones without those flags remain untouched.
- **Horizontal `composite(layout="row")` `panel_header` X-Offset & Multi-Character Tag Bolding (`layout/scene_layout.py`)**:
  - Fixed outer vertical `composite(layout="col")` left-flush alignment so it only adjusts direct `col` panel labels and never overwrites nested `row`/`grid` children's horizontal `panel_header` `x` coordinates; also reserved header text width in `_layout_unframed_row` and extended tag bolding to multi-character Roman/numeric markers (`ii)`, `iii)`, `iv)`).
- **Explicit `composite(show_divider=True)` Under `thesis_minimal` (`layout/scene_layout.py`, `core/ir.py`)**:
  - Honored explicit `show_divider: true` on `composite` / `col` / `row` / `grid` scenes even under `thesis_minimal` (`suppress_decorations=True`), emitting thin pure-black (`#000000`, `0.9 pt`) horizontal (in `col`) or vertical (in `row`) divider lines cleanly centered between children in both CDXML and SVG/PNG while emitting zero dividers when omitted or `false`.
- **General Post-Folding Vertical Superatom Label Collision Relief (`layout/mol_assembler.py`)**:
  - Added `_resolve_vertical_label_collisions` after superatom folding to automatically flip near-vertical flippable superatom labels (`OBn` ↔ `BnO`) when doing so eliminates label-vs-label or label-vs-bond clashes (such as `C3-OBn` vs `C1-HO` on acyclic poly-OBn diols), passing Gate 1 and Gate 2 with zero errors and zero warnings.

## [0.4.5] - 2026-12-14

### Added
- **Multi-Row Literature Review Column Alignment, Citations & Regular Yield Notes (`core/ir.py`, `recipe.py`, `layout/scene_layout.py`)**:
  - Added `align_columns: true` on vertical `composite` scenes: runs a two-pass alignment lock across single-step reaction rows (`+` connector `x`, arrow `x0`/`x1`, and donor/acceptor/product slots align at `0.0 pt` drift), flushes multi-step cascade rows cleanly to column 1, and aligns right-hand `citation` captions onto one shared left `x` axis across every row.
  - Added first-class `yield_note` (alias `product_note`, plus list form `yield_notes`) rendering centered regular-weight (`face="0"`) product yield/selectivity notes beneath products alongside optional bold compound titles.
- **First-Class `markush_protect` Shorthand & Reaction-Grid Row Arrow Alignment (`core/ir.py`, `recipe.py`, `layout/scene_primitives.py`, `layout/scene_layout.py`)**:
  - Added first-class `markush_protect` (string shorthand such as `"(OR)n"` or dict with `label`/`side`/`bond`/`length_bl`/`color`/`dy_bl`) across `DisplayIntent`, `items[]`, and subblocks, automatically pre-attached before reaction spacing so reaction arrowheads maintain `>= 16.0 pt` true ink-to-ink clearance from protruding `(OR)n` labels.
  - Added `align_row_arrows` (default `true` on `grid` layouts) snapping primary reaction arrows across peer panels in the same row to exact collinearity (`|dy| == 0.0 pt`), plus explicit `panel_header` (e.g. `"a) Activation Strategy"` or `{tag, title}`) rendering a bold tag followed by a regular-weight title that is preserved cleanly even under `thesis_minimal`.

### Fixed
- **Native External CDXML `<b CrossingBonds>`, Explicit `<t p>` GenericNicknames & Universal Formula `face="96"` Subscripts (`canvas/vector_doc.py`)**:
  - Upgraded `cdxml_to_vector_doc` to resolve intra- and cross-fragment `<b CrossingBonds="..."/>` with localized `~5.5–6.0 pt` background knockout halos strictly layered `z(under) < z(halo) < z(over)` without splitting intact bonds.
  - Centered external `GenericNickname` labels (`BnO`, `OABz`, etc.) carrying explicit `<t p>` coordinates vertically onto their bond midline (`<= 1.0 pt`) with directional `~2.0 pt` ink-to-ink bond trimming (zero glyph piercing).
  - Implemented universal ChemDraw Formula mode (`(face & 96) == 96`) expansion across standalone `<t>` captions, `<n><t>` atom labels, and rich-text runs (`NH2`, `CH2Cl2`, `BF3·OEt2`, `(OR)2`, `BF4-`, `NH3+`, `Cu2+`), preserving bold/italic bits (`face & 1`, `face & 2`) while clearing the `96` flag so SVG and PNG never misread it as both sub and super.
- **Carbon-Ketone Acyl Guard for `Bz` / `Ac` Folding (`superatom/fragment_engine.py`, `layout/mol_assembler.py`)**:
  - Restricted automatic `Bz` and `Ac` superatom folding strictly to heteroatom parents (`N`, `O`, `S`) so carbon ketones such as phenacyl *C*-glycosides (`-CH2-C(=O)Ph`) and acetophenone remain expanded while `OBz`, `NHBz`, and `NHAc` continue to fold cleanly.
- **Haworth Pentofuranose Clearance & Automatic `CrossingBonds` (`scaffolds/furanose_haworth.py`)**:
  - Refined `D-xylofuranose`, `D-ribofuranose`, and `D-arabinofuranose` (`projection="haworth"`) exocyclic `C3-UP` / `C2-UP` / `C1-UP` clearance and automatic `CrossingBonds` over the rear `O4–C4` / `O4–C1` edges, passing Gate 1 and Gate 2 with zero errors.

## [0.4.4] - 2026-12-14

### Added
- **Four Strong-Model Escape Hatches (`core/ir.py`, `layout/mol_assembler.py`, `layout/scene_layout.py`, `layout/scene_primitives.py`, `recipe.py`, `mcp_server.py`)**:
  - **`style_overrides`**: Inline per-figure and per-item overrides for `bond_length`, `label_size`, `caption_size`, `line_width`, `bold_width`, `label_font_name`, `caption_font_name`, `tight_canvas`, `colors`, `minimal_thesis`, `panel_label_style`, `cycle_box_nodes`, `cycle_show_center_title`, and `suppress_decorations`.
  - **`scaffolds` Bypass, Explicit `AtomIR(x, y)` Coordinates & `alkyne_dir`**: Set `scaffolds: false` (or `"none"` / `"coordgen_only"`) to render flat RDKit CoordGen 2D layouts without automatic chair/Haworth/anhydride rewriting; pass optional explicit `x`/`y` coordinates on `AtomIR` (preserved cleanly through `ir_from_dict` and `_assemble_core`); choose `alkyne_dir: "up" | "down" | "auto"` to orient unfolded ortho-alkynylbenzoate (`ABz`) esters cleanly upward or downward.
  - **Freeform `scene.kind: "canvas"`**: Place inline molecules, sub-scenes, or text blocks at exact `(x_bl, y_bl)` coordinates (`anchor: "center" | "top_left"`), connect them via block-index or explicit BL-coordinate `arrows` (straight or curved), and layer `annotations` with automatic tight canvas bounds.
  - **Generic Primitive `annotations`**: Added general-purpose `text`, `line`, `box`, and `arrow` annotations in `apply_annotations` alongside chemistry-specific overlays (`orbital_2p`, `noesy`, `curved_arrow`, `bracket`, `markush_pg`, etc.).

### Changed
- **Single-Source Schema Truth, Unified Controls & Slimmed `SKILL.md` (`core/ir.py`, `mcp_server.py`, `recipe.py`, `layout/scene_layout.py`, `layout/scene_primitives.py`, `SKILL.md`)**:
  - Consolidated `SCENE_CATALOG` (`16` scene kinds including `canvas`, `generic_haworth`, and `substituent_legend`), `SCENE_KINDS`, `ZERO_MOLECULE_SCENE_KINDS`, `STYLE_PACK_ENUM` (including `thesis_minimal`), and `INTENT_KEYS` as a single source of truth in `core/ir.py`; removed legacy compatibility shims and advertised `generic_haworth`, `style_overrides`, `scaffolds`, `alkyne_dir`, and `target_scale_mmol` directly in `mcp_server.py`.
  - Dynamically validated `conformer` against all `29` canonical `RING_TEMPLATES` keys plus shorthand aliases, with automatic `oxocarbenium_conformer` → `conformer` normalization across `DisplayIntent`, `orientations`, and recipe items.
  - Unified `scene.legend` (`kind: "sphere_def" | "text_def"`, with `legend_box` and `substituent_legend` retained as aliases) and expanded `substituent_spheres` targeting (`site`, `position`, `role`, `attach_atom`, `target`, `style: "sshaded" | "oval"`).
  - Slimmed `SKILL.md` to ~1,000 words for faster agent context loading while preserving the complete coaching protocol, 6 MCP tools, 29 ring templates, 74 abbreviations, and 4 escape hatches.
- **Gate 2 False-Positive Calibration & Peer Typography Check (`gates/geometry_gate.py`)**:
  - Extended `_fit_chair_canonical` to recognize all 6 oxocarbenium conformer families (`4C1`, `1C4`, `4E`, `4H3`, `3H4`, `4H3_sideon`, `3H4_sideon`, `B25`).
  - Widened dashed/partial TS & non-covalent bond length bounds to `0.50–2.25 BL`; scoped `glycosidic_bridge_linear` strictly to sugar-like rings so diaryl ethers (`Ph–O–Ph`) never trigger false positives; scoped `exocyclic_inside_ring` hard errors to sugar rings (soft `WARNING` for organometallic/chelate rings); calibrated borderline `wrong_side_group_label` (`-0.58 <= dx/L < -0.45`) and `upside_down_pyranose_chair` to soft `WARNING`; and added soft `WARNING` `inconsistent_peer_text_style` for parallel peer captions while remaining silent on vertically stacked title + subtitle pairs.

### Fixed
- **Directional Glyph-Box Bond Trimming & Explicit Heteroatom Anchoring (`canvas/vector_doc.py`)**:
  - Replaced coarse fixed-radius bond trimming with directional ray-vs-glyph-box trimming (`~2.0 pt` visual ink-to-ink gap), added fallback centering for explicit `<n Element="8"><t><s>O</s></t></n>` nodes lacking `<t p="...">`, and centered vertical parenthesized labels such as `P=(O)` so vertical double bonds never pierce glyph ink.
- **Folded Pseudo-Ring Terminal `C=C` Double-Bond Bias (`canvas/vector_doc.py`)**:
  - Updated `_compute_double_side_hint` to inspect 2–4 hop chain geometry on folded terminal alkenes (e.g. n-pentenyl pseudo-rings) so the parallel double-bond stroke biases cleanly toward the concave interior.
- **Anti-Collinear `1,2`-Orthoester Geometry & `ABz` Alkyne Direction (`scaffolds/pyranose_chair.py`, `layout/mol_assembler.py`)**:
  - Upgraded `1,2-orthoester` dioxolane placement on `4C1` pyranose chairs to a regular-pentagon ring with narrow-V ketal substituents (`>= 22°` clear of upper `O–Ck` ring-bond extensions).
  - Added `_orient_abz_alkyne_dir` to cleanly orient unfolded ortho-alkynylbenzoate (`ABz`) esters upward or downward when `alkyne_dir` is specified.

## [0.4.3] - 2026-12-13

### Added
- **Minimalist Pure-Chemistry `thesis_minimal` Style Preset (`assets/standard/styles.json`, `core/ir.py`, `recipe.py`, `layout/scene_layout.py`, `layout/scene_primitives.py`)**:
  - Added `thesis_minimal` for minimalist academic/thesis figures with pure Arial typography, crisp `a)` / `b)` panel labels (`panel_label_style: "letter_paren"` stripping verbose slide banners/cards), unboxed catalytic cycles (`cycle_box_nodes: false`) with open interiors (`cycle_show_center_title: false`) and monochrome black arrows, and monochrome 3-line `condition_optimization` & `scope_grid` tables.
  - Added per-scene and per-node opt-in overrides (`box: true`, `boxed_nodes`, `cycle_box_nodes`, `show_center_title: true`, `panel_label_style`, `suppress_decorations`) plus top-level recipe shorthand `style`.
- **External ChemDraw `.cdx` / `.cdxml` Normalizer & Pure-Python Binary CDX Codec (`io/normalizer.py`, `io/__init__.py`, `__init__.py`, `cli.py`, `mcp_server.py`)**:
  - Added `normalize_external_cdxml` (exported top-level from `chemsmith`), CLI subcommand `chemsmith normalize`, and 6th MCP tool `normalize_cdxml` (`chem_draw`, `chem_verify`, `chem_read`, `chem_catalog`, `chem_stoich`, `normalize_cdxml`).
  - Built a clean-room pure-Python binary `.cdx` (`VjCD0100`) ↔ `.cdxml` codec (`cdx_bytes_to_cdxml_text`, `cdxml_text_to_cdx_bytes`, `cdx_to_cdxml`, `cdxml_to_cdx`) alongside one-step external file normalization: decorative outer slide frame/header bar stripping (preserving small interior legend/catalyst boxes), monochrome caption/full-document normalization, Latin font unification (preserving Symbol Greek & CJK fonts), proportional bond-length rescaling (e.g., `14.4 → 25.2 pt`), tight margin cropping, and optional `.cdx` / `.svg` / `.png` emission.

### Fixed
- **Superatom & External CDXML Chemical Formula Numeric Subscripts (`core/rich_text.py`, `io/cdxml_writer.py`, `canvas/vector_doc.py`)**:
  - Extended `_auto_chem_subscripts` to handle branched alkyl prefixes (`CO2tBu`, `CO2iPr`, `PCy3`, `PiPr3`) alongside `CCl3`, `CF3`, `CO2Me`, `NO2` on both right- and left-facing `<n NodeType="Fragment"><t>` superatoms (`face="32"`).
  - Updated `_render_cdxml_page_into` so externally authored desktop ChemDraw `<n>` atom/superatom `<t>` labels (plain `<s>CCl3</s>`, `<s>CF3</s>`, or ChemDraw Formula `face="96"`) automatically render crisp chemical subscripts in SVG/PNG while preserving left-side group flipping.
- **Headless `<arrow ArrowheadHead="None">` Line Rendering (`canvas/vector_doc.py`, `render/svg_renderer.py`, `render/png_renderer.py`)**:
  - Fixed `<arrow>` parsing and vector rendering so explicit `ArrowheadHead="None"` (case-insensitive), `ArrowheadType="None"`, and `ArrowheadTail="None"` emit zero unwanted arrowheads (rendering clean headless lines or tail-only arrows when `ArrowheadTail` is set) while preserving normal arrowheads.
- **Outward Anti (`E`) Conformation for Unspecified `PTFAI` Imidate Donors (`core/sugar_truth.py`, `layout/mol_assembler.py`)**:
  - Stopped `compile_sugar_spec` from inventing spurious `Z` double-bond stereo on unspecified substituent double bonds (such as `[*]OC(=Nc1ccccc1)C(F)(F)F`) during 3D stereo perception.
  - Added `_orient_unspecified_imines_outward()` in `mol_assembler.py` so unspecified acyclic exocyclic imines (such as α- and β-pyranose `PTFAI` `-OC(=NPh)CF3` donors, folded or expanded) prefer the clean outward anti (`E`) conformation away from the sugar ring while preserving explicit `E`/`Z` double bonds and passing Gate 1 + Gate 2.

## [0.4.2] - 2026-12-13

### Added
- **Native ChemDraw `sShaded` Substituent Spheres & Rounded `substituent_legend` Frames (`layout/models.py`, `layout/scene_primitives.py`, `layout/scene_layout.py`, `io/cdxml_writer.py`, `canvas/vector_doc.py`, `render/svg_renderer.py`, `render/png_renderer.py`)**:
  - Added first-class `substituent_spheres` rendering borderless native ChemDraw `GraphicType="Orbital" OvalType="Circle Shaded" OrbitalType="sShaded"` spheres (default `#F5E3E3` soft rose, `r = 0.60 BL`, strict `Z`-order `bond < sphere < bold label`, optional bold colored glycosidic link such as `#6A6199`), with dynamic custom `#RRGGBB` colortable registration and smooth radial-gradient SVG/PNG parity.
  - Added automatic compact `C5–C6–OR` up-right rotamer flipping (`-28°` over `O5`) when a `4C1` pyranose chair carries a `C4`-equatorial substituent sphere.
  - Added `substituent_legend` (usable both as a standalone `scene.kind: "substituent_legend"` and attached to `scope_grid` / `grid` scenes via `scene.substituent_legend`), drawing a rounded frame (`#C7ABB9`, `CornerRadius="600"`) with `[sShaded Sphere] ≡ [Full Donor Motif + Bold Colored Stub + Perpendicular Wavy Scission Cut]`.
- **Six Literature Oxocarbenium Conformer Families & `generic_haworth` Primitive (`scaffolds/templates.py`, `scaffolds/pyranose_chair.py`, `layout/scene_primitives.py`, `core/ir.py`, `recipe.py`)**:
  - Expanded `RING_TEMPLATES` from `19` to `29` registered templates, covering all 6 literature oxocarbenium conformer families selectable via `oxocarbenium_conformer`:
    1. `chair` (`chair_4C1` / `chair_1C4`, now default on substituted pyranosyl oxocarbeniums such as `D-Glcp⁺` and `L-Rhap⁺`),
    2. `4E` envelope (`pyranose_oxo_4E_envelope`),
    3. `4H3_generic` / `3H4_generic` (default on bare/schematic pyranosyl oxocarbeniums),
    4. `4H3_sideon` / `3H4_sideon` stereoelectronic side-on half-chairs (`C2–C1=O5⁺–C5` horizontal front band, rear `C3–C4` behind),
    5. `B25` (`B2,5`) boat (including clean `4,6-O`-benzylidene trans/cis-fused acetals), and
    6. `generic_haworth` truncated 5/6-ring donor/product and oxocarbenium frames (`generic_haworth` recipe/item/scene primitive with left wavy scission line, `PGO` crossing stem, optional circled `⊕`, and counterion) alongside `[3.3.0]` / `³E` / `E₃` furanosyl oxocarbeniums.
- **Universal Left-Side Chemical Formula Reversal & Gate 2 Guard (`core/rich_text.py`, `io/cdxml_writer.py`, `gates/geometry_gate.py`)**:
  - Added `flip_left_chem_label()` (`CF3→F3C`, `AuPPh3→Ph3PAu`, `NO2→O2N`, `CO2Me→MeO2C`, `PPh3→Ph3P`, `OBn→BnO`, `CH2CF3→F3CCH2`, `NHBoc→BocHN`, etc.) applied cleanly inside CDXML `<t>` and SVG/PNG with proper formula subscripts (`N₂` with `face="32"`).
  - Added Gate 2 error `wrong_side_group_label` to catch unflipped right-facing substituent labels placed on left-attached terminal bonds.

### Changed
- **Stretched `⁴C₁`/`¹C₄` Chairs, Compact `[3.3.0]` `³E`, `D-Manp` `C2-ax` & `MNBA` Clearance (`scaffolds/templates.py`, `scaffolds/pyranose_chair.py`, `scaffolds/furanose_haworth.py`, `layout/mol_assembler.py`)**:
  - Refined `chair_4C1` and `chair_1C4` proportions to `H = 0.9850 BL`, giving `C4–OH` and `C3–OH` crisp un-compressed `1.00 BL` bonds.
  - Compacted `[3.3.0]` `³E` `5,6-O`-isopropylidene proportions (`height <= 3.20 BL` above `C4`, `0` crossings), extended `D-Manp` `4C1` `C2` axial-UP clearance to `1.44 BL`, and extended collapsed symmetric-anhydride (`MNBA`) `C(=O)–O` bridge length to `1.20 BL` for crisp right-parenthesis clearance.
- **Wavy Bond Heteroatom Trimming, Catalytic Cycle Symmetry & Disaccharide Bond Uniformity (`canvas/vector_doc.py`, `layout/scene_primitives.py`, `layout/mol_assembler.py`)**:
  - Added glyph-aware wavy bond endpoint trimming (`1.5–2.5 pt` ink gap on `C1 ~~~ OAd`, `C1 ~~~ OABz`, etc.) with exact integer half-wave fitting.
  - Added a left-right vertical height symmetry pass (`|dy| <= 1.0 pt`) for paired opposite-side external `in_mol`/`out_mol` molecules in `catalytic_cycle`.
  - Prioritized uniform `[1.00, 1.05] BL` glycosidic `C–O` bond lengths on disaccharides (e.g. lactose `1.00 / 1.00 BL`) with moving-scaffold `C6`-rotamer search while preserving full flexibility on branched 3+ sugar oligosaccharides.

## [0.4.1] - 2026-12-13

### Changed
- **Zero-Crossing Literature `[3.3.0]` Bicyclic & Monocyclic `³E` Furanosyl Oxocarbenium Envelopes (`scaffolds/templates.py`, `scaffolds/furanose_haworth.py`)**:
  - Rebuilt `furanose_oxo_bicyclic_330` (`envelope_330` / `bicyclic_330`), `furanose_oxo_3E`, and `furanose_oxo_3E_left` to the authentic zero-crossing `³E` envelope perspective (`C4–O4⁺` horizontal back edge, `C2–C1` horizontal front `Bold` edge, `C3→C2` steep `WedgeBegin` flap, `C1=O4⁺` up-right inner double bond, `C1` substituent at `+30°` down-right).
  - Placed fused cis-`2,3-O-isopropylidene` / dioxolane rings cleanly on the upper-left exterior of `C3–C2` (`C3→O3` straight up, `C2→O2` up-left, `C_ketal` upper-left) and `C4–C5` / `5,6-O-isopropylidene` standing cleanly above `C4` with zero ring-bond crossings.
  - Extended `FuranoseHaworthPlugin.lift_3d` to verify 3D stereochemistry identically for both classic Haworth/`E₃` (`Bold` `C3–C2`) and `³E`/`[3.3.0]` (`Bold` `C2–C1`) envelopes across right- and left-anomer views.
- **Flat `2,3-O-Isopropylidene` Furanoside Preservation in Disaccharides (`layout/mol_assembler.py`)**:
  - Prioritized collision-free flat-pentagon relief poses over `envelope_330` fallbacks for saturated `2,3-O-isopropylidene` furanosides inside disaccharides (such as `(1→6)` `Manf–Galp` diacetonides built from either SMILES or `compile_sugar_spec`), keeping the `2,3-O-isopropylidene` folded cleanly downward below `C3–C2` with zero ring crossings.

## [0.4.0] - 2026-12-13

### Added
- **High-Legibility `presentation` Style Preset (`assets/standard/styles.json`, `core/ir.py`, `mcp_server.py`, `cli.py`)**:
  - Added the `presentation` style preset (`bond_length: 25.2 pt`, `label_size: 14.0 pt`, `caption_size: 14.0 pt`, `tight_canvas: true`) tailored for group-meeting slides and talk graphics alongside `standard_acs`, `rsc`, `angew`, and `thesis_clean`.
- **Semantic `style_role: "failed_target"` Gray Tinting (`core/ir.py`, `recipe.py`, `layout/mol_assembler.py`, `layout/scene_layout.py`)**:
  - Added first-class `style_role` (with `"failed_target"` -> `#808080` gray tinting), molecule-level `color`, and per-item `intent`/`display_intent` across `DisplayIntent`, `render_recipe` items, and composite subblocks; unsuccessful target structures render in muted `#808080` while keeping result annotations such as `"N.D."` crisp black.
- **Gate 2 Structural & Canvas-Boundary Guards (`gates/geometry_gate.py`)**:
  - Added hard error `ring_double_bond_outside` verifying that every 5- and 6-membered ring double bond places its parallel stroke strictly inside its containing ring (including fused aromatics and heterocycles).
  - Added hard error `text_overflows_page` checking every atom label and caption bounding box against page bounds (`1.0 pt` tolerance).

### Changed
- **Desktop ChemDraw `DoublePosition` Sign Parity & Ring Double-Bond Inside Lock (`canvas/vector_doc.py`, `layout/models.py`, `io/cdxml_writer.py`)**:
  - Aligned `DoublePosition="Left"`/`"Right"` sign conventions identically with desktop ChemDraw in y-down screen coordinates (`Left` = `(-uy, +ux)`, `Right` = `(+uy, -ux)`) and locked all 5-/6-membered ring double bonds strictly inside their rings (`MNBA`, naphthalene, isocoumarin, oxocarbeniums), immune to bulky exocyclic substituents.
- **True `120°` Carbonyl & Upright Regular Benzene for Symmetric Anhydrides (`layout/mol_assembler.py`)**:
  - Upgraded collapsed `(R–C(=O))₂O` symmetric anhydrides (`MNBA`, `Bz₂O`, `Boc₂O`) to exact `120°` trigonal carbonyl geometry with upright regular benzene rings and clean right-parenthesis/subscript `2` clearance.
- **Authentic `60°`-Sidewall `4H3`/`3H4`/`4H5`/`5H4` Half-Chairs & Flush Bold-Miter `WedgeEnd` (`scaffolds/templates.py`, `scaffolds/pyranose_chair.py`, `canvas/vector_doc.py`)**:
  - Upgraded 6-membered half-chair templates (`oxo_half_chair_4H3`, `oxo_half_chair_3H4`, `half_chair_4H5`, `half_chair_5H4`) to authentic `60°`-sidewall geometry (`W = 2.429 BL` matching `4C1` chairs, all 6 edges `= 1.000 BL`, `C5` eq-UP `-118°`, `C2` eq-DOWN left-locked `115°`).
  - Restored textbook `C2→C1` `WedgeEnd` on `4H3`/`3H4` pyranosyl oxocarbeniums with flush `0.5 * bold_width` mitering against the front `Bold` `C3–C2` bond (zero stair-step notch).
- **Row/Grid Baselines, Sugar-Ring Grid Alignment, Centered Last Row, Left-Aligned Panels & Disaccharide Centroids (`layout/scene_layout.py`, `core/ir.py`)**:
  - Unified horizontal title and subtitle baselines across `row` and `grid` scenes, aligned card-less `grid` sugar rings by row `y` and column `x`, and added `center_last_row` (default `true`) to center partial final rows cleanly.
  - Defaulted vertical `composite` layouts carrying panel labels (`(a)`, `(b)`, `panel_label`, `label`, `title`) to `align="left"`, and upgraded reaction-row alignment to use the combined multi-ring centroid across disaccharides and oligosaccharides.
- **Circular Catalytic Cycles, Wrapped Catalyst Boxes & Boundary-Anchored I/O Arrows (`layout/scene_primitives.py`, `core/ir.py`)**:
  - Enforced near-circular catalytic cycles (`aspect >= 0.85`, with optional `rx_bl`, `ry_bl`, `elliptical` overrides), wrapped long boxed catalyst labels via `max_box_width_bl` (default `6.2`), and anchored `in_mol`/`out_mol` branch arrows directly to molecule visual boundaries (`<= 16 pt` gap).
- **Auto-Wrapped Table Footnotes, Small-Font Multi-Line Metrics & NOESY Outside Labels (`layout/scene_primitives.py`, `layout/scene_layout.py`, `core/rich_text.py`)**:
  - Auto-wrapped long footnotes across optimization and scope tables (`wrap_rich_text`, CJK- and rich-text-aware), fixed `estimate_spans_width_height` to measure multi-line height from actual span font sizes, and fixed `noesy` / `curved_arrow` (`curvature < 0`) labels to always sit cleanly on the convex outside of the arc.

## [0.3.6] - 2026-12-13

### Added
- **Fixed 5-Membered Furanosyl Oxocarbenium Ring Templates (`scaffolds/templates.py`, `scaffolds/furanose_haworth.py`)**:
  - Registered 5 canonical 5-membered furanosyl oxocarbenium `RingTemplate` entries (`furanose_oxo_E3`, `furanose_oxo_E3_left`, `furanose_oxo_3E`, `furanose_oxo_3E_left`, and `furanose_oxo_bicyclic_330`; total 19 registered ring templates) with `get_furanose_template()` resolution.
  - Monocyclic furanosyl oxocarbeniums (`2°` & `3°` `C1=O4+`, e.g. `D-Ribf`, `D-Araf`) automatically render on the fixed `E3` envelope (or explicit `conformer: "3E"`), using crisp `C4→C3` `WedgeBegin`, `C3–C2` `Bold`, plain `C2–C1` (zero notch), outward `sp2` `C1` bisector, and `1.42 BL` upward crossing clearance over `O4–C1`/`O4–C4`; cis-2,3-acetal bicyclic furanosyl oxocarbeniums automatically route to the elevated `[3.3.0]` `furanose_oxo_bicyclic_330` template with plain `C2–C1`.

### Changed
- **Fixed 1.000-BL `15°`-Snap 6-Membered Pyranosyl Oxocarbenium Templates (`scaffolds/templates.py`, `scaffolds/pyranose_chair.py`, `layout/energy.py`, `gates/geometry_gate.py`)**:
  - Locked `oxo_half_chair_4H3` and L-series mirror `oxo_half_chair_3H4` to exact `1.000 BL` `15°`-snap half-chair geometry (`C4→C3` `WedgeBegin`, `C3–C2` `Bold`, plain `C2–C1` — permanently eliminating the `C2` `WedgeEnd` stair-step notch across bare and substituted `4H3`/`3H4` oxocarbeniums).
  - Locked exact `15°`-snap substituent directions on `4H3` (`C5=-105°`, `C4=+165°`, `C3=180°`, `C2=+105°` left-locked, `C2` axial-UP `-94°` at `1.80 BL` clearing `O5+`) and `3H4` (`C4=-165°`, `C5=180°`, `C2=-15°`, `C3=+105°`, `C3` axial-UP `-94°` at `1.32 BL`), extended Gate 2's crossing whitelist cleanly to both `4H3` `C2` and `3H4` `C3`, and capped cumulative Pass-2 axial polish drift at `<= 16.5°`.

## [0.3.5] - 2026-12-12

### Changed
- **Strictly Vertical `C1` Axial Shaft & Universal `C2` Down-Left (`118°`) Lock (`scaffolds/pyranose_chair.py`, `layout/energy.py`, `layout/mol_assembler.py`)**:
  - Locked pyranose axial `C1` bonds strictly vertical (`dx = 0`, `lock_angle=True` in peripheral energy relaxation, permitting vertical elongation only) across bulky `C-Naphthyl` ketosides, `TCAI`, `ABz`, and standard `α`-glycosides so `C1` never tilts sideways.
  - Locked `4C1` and `4H3` `C2` equatorial-DOWN substituents strictly onto the down-left lobe (`118°`, `strict_x_sign=-1`, auto-flipping `OBn` to `BnO` on the left) across `exo-glycal`, `(Z)-CF3-exo-glycal`, `3°` anomeric radicals, `4H3` oxocarbeniums, `4°` hemiketals, and `β`-glycosides, while directing anchored `-O-R` chains outward along the down-left bond clear of `C1` / `C1-H`.
- **True `^4H_3` / `^3H_4` Oxocarbenium Half-Chair Geometry & Explicit `anomeric_h` Option (`scaffolds/templates.py`, `scaffolds/pyranose_chair.py`, `layout/mol_assembler.py`)**:
  - Updated `_OXO_HALF_CHAIR_4H3_COORDS` / `_OXO_HALF_CHAIR_3H4_COORDS` and half-chair equatorial priors so `^4H_3` keeps `C3` strictly below `C2` (`y_C3 > y_C2`) with textbook `C3` equatorial UP (`-165°`), `C4` equatorial DOWN (`+165°`), `C2` pseudo-equatorial DOWN (`+118°`), and `C2` pseudo-axial UP (`-90°`).
  - Added `orientations.<match_id>.anomeric_h: true` (alongside `highlights` `semantic: "anomeric_h"`) to attach explicit `C1-H` onto locked pyranoses/furanoses prior to external stitching and energy relaxation so substituents such as `2-O-diazoacetate` relax cleanly clear of `C1-H`.
- **Reaction Row Sugar Centerline & Shared Title Baseline Alignment (`layout/scene_layout.py`)**:
  - Aligned ringed reaction schemes along the primary pyranose/furanose ring centerline (matching the reaction arrow shaft) and unified title/subtitle vertical baselines across multi-molecule reaction rows and scope grids.
- **Compact Elliptical Catalytic Cycles, Literature-Grade Branch Arrows & Guaranteed Caption Clearance (`layout/scene_primitives.py`, `canvas/vector_doc.py`, `io/cdxml_writer.py`, `render/svg_renderer.py`)**:
  - Upgraded `catalytic_cycle` to compact circular/elliptical rings (`VArc` `rx`/`ry` elliptical arc support in SVG & CDXML) with snug entering/leaving molecule placement.
  - Replaced generic stubs with literature-grade branch arrows: smooth **headless** concave entering arcs merging tangentially into the main cycle arc (`in` only), smooth forward-outward tangential departure arcs with 1 arrowhead (`out` only), and **one single shallow kissing-arc** with 1 arrowhead for simultaneous `in` + `out` steps.
  - Added geometric signed-distance placement (`_pick_clear_cycle_caption`) enforcing `>= 8.8 pt` clearance between every cycle/branch caption and all sampled cycle arcs, arrowheads, molecules, and sibling captions.

## [0.3.4] - 2026-12-12

### Changed
- **Automatic `Wavy` Anomeric Bonds & Unspecified `C=N` `E`/`Z` Gate 1 Tolerance (`scaffolds/pyranose_chair.py`, `gates/identity_gate.py`)**:
  - Automatically renders unassigned `C1` `α/β` pyranose stereocenters (both `3°` and `4°` anomeric centers) with a textbook `Wavy` bond (`Display="Wavy"`) along the `α/β` bisector when input SMILES omits `@`/`@@` at `C1`.
  - Upgraded Gate 1 (`identity_gate.py`) so 2D-drawn acyclic double bonds whose `E`/`Z` geometry was intentionally left unspecified in input SMILES (e.g., `C=NO` oximes/imines) verify cleanly without relaxing strict enforcement on any explicitly specified `E`/`Z` double bonds or tetrahedral chiral centers.
- **Upright `0°` `(1→6)` Disaccharide Bridge & Bulky Axial-`C1` Clearance (`layout/mol_assembler.py`, `layout/energy.py`, `scaffolds/pyranose_chair.py`)**:
  - Expanded exocyclic `C6-CH2` rotational lobes with `C5-C6-O6` sp3 linearity guards, non-incident atom-to-bridge clearance scoring, and upright-first (`0°`) relief evaluation so `(1→6)` diacetonide disaccharides (`Manf–Galp` `[C@]`/`[C@@]` epimers) clear bulky `3,4-O-isopropylidene` groups with zero bond crossings while keeping `D-Galp` strictly upright (`0°`).
  - Added proactive steric relief when a bulky axial `C1` aryl/ring substituent pairs with a same-face equatorial `C2` substituent (e.g., `C-Naphthyl` ketosides), gently deflecting the axial `C1` shaft right (`82°`) while opening `C2-OBn` onto its left-leaning lobe.
- **Elevated `[3.3.0]` `envelope_330` Canopy & General Outward `-CH2-X` Zigzag Preference (`scaffolds/furanose_haworth.py`, `gates/geometry_gate.py`, `layout/mol_assembler.py`)**:
  - Elevated the upward-folded `cis-2,3-O-isopropylidene` dioxolane canopy in `[3.3.0]` `envelope_330` furanosyl oxocarbeniums so `O2` and `O3` sit `0.80 BL` cleanly above `O4+` (with Gate 2 crossing-bond whitelisting for the rear `O4–C1`/`O4–C4` perspective breaks).
  - Added outward radial scoring in external-subgraph stitching (`_stitch_external_subgraphs`) and single-atom/multi-atom hinge rotamer relaxation (`_relax_stitched_rotamers`) so exocyclic `-CH2-X` chains (including `C1–CH2–P(=O)Ph2`, terminal-labeled `C1–CH2–P(O)Ph2`, `C1–CH2–CF3`, and `C1–CH2–CO2Me`) extend naturally outward right in an sp3 zigzag instead of hooking backward over `O4`.

## [0.3.3] - 2026-12-12

### Added
- **Native Symmetric Anhydride `(R-C(=O))2O` Curved Parentheses (`layout/mol_assembler.py`, `io/cdxml_writer.py`, `canvas/vector_doc.py`, `render/svg_renderer.py`, `render/png_renderer.py`, `gates/identity_gate.py`)**:
  - Automatically detects symmetric acyclic carboxylic anhydrides with bulky acyl groups (`|R| >= 4` heavy atoms, e.g. `MNBA`, `Bz2O`, `Boc2O`) and draws textbook curved parentheses `(R-C(=O))2O` (`BracketType="Round"` pair in CDXML, quadratic Bezier `Q` curves in SVG/PNG) with bridging `O` (`NumHydrogens="0"`) cleanly outside `)` and subscript `2`, while leaving small anhydrides (`Ac2O`) and cyclic anhydrides (phthalic/succinic) expanded.
  - Added full Gate 1 + standalone `verify_file()` roundtrip cloning via proper `180°` in-plane rotation around the bridging oxygen so stereochemistry and exact full-anhydride InChIKey identity verify losslessly; opt out anytime with `abbreviate.collapse_symmetric_anhydrides: false`.
- **Multi-Hop Superatom Folding & Expanded Built-In Abbreviations (`74` Total) (`abbreviations.json`, `superatom/fragment_engine.py`, `canvas/vector_doc.py`)**:
  - Added `CCl3` (left-flip `Cl3C`) and terminal diazo `N2` (`[*]=[N+]=[N-]`) to bring built-in standard abbreviations to **`74`**.
  - Upgraded `fold_superatoms()` to BFS outward across arbitrary hop depths so multi-hop functional groups fold automatically cleanly (`TCAI` `-OC(=NH)CCl3`, `PTFAI` `-OC(=NPh)CF3`, `N6-Boc-Adenine` `NHBoc`, `MNBA` `NO2`, and glycosyl diazoacetates `=N2`).
- **Gate 2 Hard Structural Guards (`gates/geometry_gate.py`)**:
  - Added hard `ERROR` checks for `exocyclic_inside_ring` (catching inward-pointing exocyclic double/single bonds on monocyclic/fused 5- and 6-membered rings) and `upside_down_pyranose_chair` (rejecting unintended `180°`-inverted chairs while exempting explicit `x_flip` and symmetric `C1-to-C1` head-to-head partner chairs).
  - Extended inter-ring glycosidic bridge recognition in Gate 2 to sp3 single-carbon C-glycosidic linkers (`-CHF-`, `-CF2-`, `-CH2-`) while excluding sp/sp2 internal alkynes (`C#C`).

### Changed
- **ChemDraw Pointed-Apex Adamantane & Redundant Bridgehead Stereo Guard (`scaffolds/adamantane_cage.py`, `core/ir.py`)**:
  - Upgraded `AdamantanePlugin` to the canonical pointed-apex 3-chair diamond projection with uniform bond lengths and clean interior depth crossing breaks.
  - Added `_strip_redundant_adamantane_bridgehead_stereo()` in `core/ir.py` so PubChem/ChemDraw SMILES carrying redundant `@`/`@@` tags on achiral adamantane bridgeheads embed and render in `< 2 s` without spurious chiral constraints.
- **Carbohydrate Conformers, Anomeric Radicals, Ulosonic Glycerol Chains & Upright Disaccharides (`scaffolds/pyranose_chair.py`, `scaffolds/furanose_haworth.py`, `layout/mol_assembler.py`, `canvas/vector_doc.py`, `layout/models.py`)**:
  - Refined `4H3` / `3H4` oxocarbenium half-chair equatorial priors so `C3-OBn` and `C4-OBn` point cleanly LEFT (never axial straight down) and `C2` axial-UP clears elevated `C5-O5`/`O5+`.
  - Applied the kinetic anomeric effect to mono-substituted `3°` anomeric radicals: the substituent occupies the equatorial β-face (`-CH2CF3` UP-RIGHT on `4C1`) while a single crisp `•` radical dot sits on the open axial α-face without an opaque `"C"` vertex label.
  - Compacted `1,2-O-isopropylidene` dioxolane geometry on `4C1` `D-Galp` (`Ck12` drop `<= 0.35 BL` below `O1`), added general `>= 2`-carbon glycerol sidechain stereochemical layout for `Kdo` / `Neu5Ac` (`Kdo-ABz`, `Neu5Ac-ABz`) and `C1`-acyl/carboxamide scoring (`C1-C(=O)N(Me)(2-BrPh)`), and excluded fluorinated `-CHF-` carbons from `C5-CH2OR` scoring so C-glycosidic `-CHF-` disaccharides identify `C1` vs `C5` accurately.
  - Enforced upright pyranose/furanose chair preservation across multi-scaffold disaccharide assembly (`(1->6)` `Manf-Galp` diacetonide and `(S)-CHF` linked disaccharides).
  - Fixed `Decoyinine` `C4=CH2` outward exterior-bisector placement, symmetric `±50°` quaternary `C1` Haworth hemiketals with cleanly spaced `C3-BnO`/`C2-OBn`, and widened `[3.3.0]` bicyclic `envelope_330` `O2`/`O3` canopy clearance above `O4+`.
- **Three-Line Optimization Tables & Failed-Reaction Arrow Clearance (`layout/scene_primitives.py`, `core/ir.py`, `canvas/vector_doc.py`)**:
  - Centered all columns (headers and data cells) by default in `thesis_clean` three-line `condition_optimization` tables, honoring `col_align` and its `column_aligns` alias on headers as well as body rows.
  - Added portable crossed `×` strokes with automatic upward/downward caption clearance (`ensure_failed_arrow_label_clearance`, `>= 9.0 pt` above `×`) so reagents such as `+ H2O` never collide with failed-reaction arrows.

## [0.3.2] - 2026-12-12

### Added
- **Canonical 3D Adamantane Cage & IUPAC Steroid Scaffolds (`scaffolds/adamantane_cage.py`, `scaffolds/steroid_tetracycle.py`, `scaffolds/__init__.py`)**:
  - Added `AdamantanePlugin` (`priority = 45`) projecting regular Td adamantane cages into crisp 3D chair perspective with uniform `[0.85, 1.10] BL` edges, automatic single interior `CrossingBonds` depth break (`+5/-5`), and RDKit 2D star-verified wedges for chiral cage substituents (`1-adamantanol`, `2-adamantanol`, `1-adamantyl` glycosides).
  - Added `SteroidPlugin` (`priority = 48`) laying out cyclopentanoperhydrophenanthrene `6-6-6-5` IUPAC A-B-C-D tetracycles at exact `1.000 BL` with strictly vertical `C10`/`C13` angular methyls (`-90°`), automatic `0.88 BL` explicit `C8`/`C9`/`C14` (and `C5`) bridgehead stereochemical H atoms, and star-verified `WedgeBegin`/`WedgedHashBegin` bonds (`cholesterol`, `estradiol`, `testosterone`, cholesteryl glycosides).
- **Convergent Vertical T-Branch Arrows on Reaction Schemes (`core/ir.py`, `layout/scene_layout.py`)**:
  - Added `convergent_branch` / `convergent_branches` support (both on `scene` keyed by `step`/`arrow_index` and inline on `scene.arrows[k]`) with strict schema validation (`step`, `arrow_index`, `reactants`, `products`, `reagent`, `condition`, `reactant_labels`, `product_labels`, `stem_x_frac`, `stem_head_type`, `stem_reagent`, `stem_condition`).
  - Automatically pre-assembles single-species or multi-step horizontal branches above the target reaction arrow, drops a clean vertical T-stem onto the main shaft, and offsets main-arrow reagent captions away from the vertical stem with zero text overlap.

### Changed
- **Explicit `-CH2-CF3` Zigzag, Quaternary `C1` Slot Ordering, `(4R, 5R)` Furanose `C5-H` & Stereogenic Legend Preservation (`abbreviations.json`, `superatom/fragment_engine.py`, `scaffolds/furanose_haworth.py`, `scaffolds/pyranose_chair.py`, `layout/scene_layout.py`)**:
  - Marked `CH2CF3` with `"default_collapse": false` (retaining all `72` built-in abbreviations) so `-CH2-CF3` draws as an explicit `-CH2-` carbon zigzag terminated by `-CF3` by default, while `abbreviate.force_abbreviate={"CH2CF3": true}` still collapses it on demand.
  - Standardized quaternary `C1` slot ordering (carbon branch UP / heteroatom branch DOWN) and emitted explicit `0.88 BL` `C5-H` (`WedgeBegin` for `(4R, 5R)` `2,3:5,6-di-O-isopropylidene-D-Manf`) so endocyclic `5,6`-ketal bonds remain plain while passing exact Gate 1 InChIKey/CIP checks.
  - Preserved `WedgeBegin`/`WedgedHashBegin` on stereogenic `[*]` wildcard attachment bonds in `scope_grid` `legend` boxes (e.g., `Man =` without glycosidic oxygen) while keeping non-stereogenic `O-[*]` stubs plain with flush-tip wavy caps.
- **Automatic `1C4` Chairs for L-Sugars, Compact Bis-Dioxolane Galactopyranoses & `2-CF3` Clearance (`scaffolds/pyranose_chair.py`)**:
  - Resolved `conformer="auto"` dynamically via `C6` orientation and added a 6-deoxy ring-walking tiebreaker so `L-Rhap` and `L-Fucp` automatically render in authentic `1C4` chair conformations.
  - Tightened fused 5-membered dioxolane ketal leg optimization (`leg_bl` in `[0.96, 1.06]`) for compact `1,2:3,4-di-O-isopropylidene-α-D-Galp` rings and widened reflected equatorial `C2` lobe angle to `118°` so `2-deoxy-2-CF3` substituents clear axial `C1-OMe`.
- **Symmetric `Ph2P(O)H` Orientation & Exact `180.00°` Internal Alkynes (`layout/mol_assembler.py`, `scaffolds/generic_coordgen.py`, `layout/energy.py`)**:
  - Oriented acyclic neutral `R2P(=O)H` centers symmetrically with `P=O` straight UP (`-90°`), explicit `P-H` straight DOWN (`+90°`), and mirror-symmetric achiral aryl rings.
  - Added `_enforce_sp_alkyne_collinearity` and sp-atom relaxation guards across single- and multi-scaffold assembly so internal alkynes (aryl, phosphine-oxide, and glycosyl alkynes) maintain exact `180.00°` linearity.

## [0.3.1] - 2026-12-11

### Added
- **Pure-Local RDKit Stoichiometry Engine (`src/chemsmith/stoich.py`, `chem_stoich` MCP Tool, `chemsmith stoich` CLI)**:
  - Added deterministic stoichiometry and yield calculation (`compute_stoichiometry`) computing molecular formulas, MW, exact mass, equivalents, `mol%`, mmol, purity-corrected mass (mg), solvent/reagent volume (mL / uL from density or molarity), theoretical yield, actual yield %, and clean Markdown stoichiometry tables directly from SMILES or explicit MW overrides.
  - Added the 5th MCP tool `chem_stoich` (with strict parameter & close-match typo validation and `mcp --selftest` `stoich_ok` + live JSON-RPC 5-tool handshake verification) and `chemsmith stoich --input / --json-input [--scale-mmol] [--json]` CLI subcommand.
- **Dual-Channel Lab-Notebook Photo-to-Archive Workflow (`src/chemsmith/playbooks.py`, `dsh-bundle/chemsmith-exoskeleton.mjs`)**:
  - Added `"lab_notebook"` genre to `PLAYBOOK_GENRES` / `chem_catalog(section="playbooks", genre="lab_notebook")` supporting both mobile-to-desktop capture (`ShellMind` -> `dsh-exoskeleton` `/preview` `mobile.artifact` -> `worker.chem` -> `wb_chem_notebook_archive`) and standalone desktop drag-and-drop photo digitization.
  - Added `wb_chem_notebook_archive` to `dsh-bundle/chemsmith-exoskeleton.mjs` (plus `mcp__chemsmith__chem_stoich` role grants for `worker`, `qa`, and `coordinator`) to archive `.cdxml` (plus optional `.cdx`), `.png`, `.svg`, `stoichiometry.json`, and `record.md` under `lab_notebook/<YYYY-MM-DD>_<EXP_ID>/` and mount a `/preview` card.

### Changed
- **`thesis_clean` v0.3.1 Visual & Layout Polish (`layout/balls.py`, `layout/scene_layout.py`, `layout/scene_primitives.py`, `scaffolds/pyranose_chair.py`, `core/ir.py`)**:
  - Fixed `scope_grid` `legend` wildcard vs. superatom handling so terminal `CF3` / superatom groups remain intact while `[*]` stubs receive a single `0.75 * BL` plain terminal bond with a flush-tip perpendicular wavy scission bar (`at_tip=True`, `w_half_bl=0.32`).
  - Improved `4C1` `D-Manp` `C2` axial-UP crossing substituent clearance (`ax_len = 1.27` BL) with clean `CrossingBonds` break gaps over `C5–O5`.
  - Aligned `condition_optimization` 3-line screening table width with wide top reaction schemes (`>= 0.96 * reaction_w` when `reaction_w > 0`).
  - Added automatic `col_span=2` detection (plus explicit `scene.col_spans` validation) and inline `legend` column packing in `scope_grid` to eliminate excessive row width around bulky steroid/macromolecular substrates.
- **Documentation & 3-Project Ecosystem Matrix**:
  - Synchronized `SKILL.md`, `AI_SETUP.md`, `dsh-bundle/README.md`, `docs/BEGINNER_GUIDE_ZH.md`, `README.md`, and `README_EN.md` for `v0.3.1`, including the decoupled 3-project Ecosystem Matrix (`ChemSmith` × `dsh-exoskeleton` × `ShellMind`).

## [0.3.0] - 2026-12-10

### Added
- **`thesis_clean` Academic Manuscript & Thesis Layout Suite (`styles.json`, `cdxml_writer.py`, `scene_layout.py`, `scene_primitives.py`)**:
  - Added the `thesis_clean` style preset (with `academic_thesis` and `manuscript_clean` aliases) featuring tight Word-width canvas cropping (`tight_canvas: true`, `DrawingSpace="pages"`, `max_content_width_pt: 520.0`, no `540x720` poster floor), pure Arial `<fonttable>` (zero `Times New Roman`), `ChainAngle="120"`, `LabelFace="96"`, `CaptionSize="12.0"`, and `suppress_spot_halos: true` (overridable per scene via `allow_halos: true`).
  - Added pure B&W 3-line `condition_optimization` tables (`table_style="three_line"`) with zero box/fill rectangles, three horizontal `fg` rules (`1.60` / `1.00` / `1.60`), `#004080` (`thesis_yield_navy`) bold highlight restricted to the optimal yield cell (`highlight_yield_rows`, `yield_col`, `best_yield_color`), and left-aligned footnotes.
  - Added multi-row wrapped `reaction` routes (`steps`, `wrap_after`, `max_width_pt`, `continuation_arrow`) with `ring_center` row alignment and `failed=True` / `arrow_style="no_go"` emitting DTD `NoGo="Cross"` directly on `<arrow>` (roundtripped to `VLine` cross strokes in `cdxml_to_vector_doc`).
  - Added minimalist `scope_grid` (`scope_style="minimal_rule"`) supporting `top_reaction` / `header_reaction`, `show_divider`, borderless `per_row` grids, rounded `legend` / `legend_box` with `[*]` wavy scission bar (safely skipped by closed-shell Gate 1), dashed separator + `unsuccessful_items`, and left-aligned `footnote`.
  - Added compact `catalytic_cycle` mode (`cycle_style="clean_arc"`) with analytical circular-arc SVG `<path d="... A ...">` emission, tangent-trimmed arrowheads (`compute_circular_arc_draw`), and Gate 2 `<arrow AngularSize=...>` `arc_radius_inconsistent` and `arc_label_overlap` verification checks.
- **Optional `dsh-exoskeleton` (`workbench-v2`) Drop-In Bridge (`dsh-bundle/chemsmith-exoskeleton.mjs`, `install.ps1`, `install.sh`, `uninstall.ps1`, `uninstall.sh`)**:
  - Added `dsh-bundle/chemsmith-exoskeleton.mjs` registering the `worker.chem` role, role tool grants, and `wb_chem_verify` (dual-gate CDXML verification, multimodal PNG inspection, and `/preview` lightbox registration).
  - Updated `install.ps1` / `install.sh` to conditionally mount `workbench-v2/parts/chemsmith.mjs` only when `~/.dsh/workbench-v2` already exists (without creating it otherwise), and updated `uninstall.ps1` / `uninstall.sh` to remove it cleanly.
- **Expanded Tests (`tests/test_thesis_clean_and_exoskeleton.py`, `tests/test_unified_architecture.py`)**:
  - Added unit tests covering `thesis_clean` tight canvas & halo suppression, 3-line screening tables, multi-row wrapped reactions + `NoGo="Cross"` roundtrip, minimalist `scope_grid` with `[*]` legend + unsuccessful row, `clean_arc` catalytic cycles + Gate 2 arc checks, and conditional `workbench-v2` install/uninstall.

## [0.2.0] - 2026-12-10

### Added
- **Literature Figure Design Playbooks & Dual-Mode Coaching (`src/chemsmith/playbooks.py`, `SKILL.md`)**:
  - Added structured top-journal (*JACS* / *Angew. Chem.* / *Nat. Chem.*) playbooks for `mechanism`, `control_experiments`, `condition_screening`, and `substrate_scope`, exposed via `chem_catalog(section="playbooks", genre=...)`.
  - Documented Fast-Lane (immediate zero-interception rendering for explicit specs) vs. Mentor Grill-Me coaching (2–3 plain-language chemical framing questions before drafting) in `SKILL.md`.
- **Flat Choice+Fill-in-the-Blank MCP API (`src/chemsmith/mcp_server.py`)**:
  - Added top-level `title`, `subtitle`, `kind`, `style_pack`, `reactants`, `products`, `reagent`, `condition`, and `yield` parameters to `chem_draw` so models can render molecules and reactions without nesting `intent.scene`.
  - Added automatic `row` / `col` / `grid` layout construction from top-level `items`, `titles`, and `subtitles` when `children` or `blocks` are omitted.
  - Added interactive line-by-line JSON-RPC stdio `initialize` + `tools/list` verification to `chemsmith mcp --selftest` (`mcp_ok: true`), avoiding Linux pipe EOF races.
- **Common-Core MCS Alignment & Publication Layout Primitives (`src/chemsmith/layout/core_align.py`, `scene_layout.py`, `scene_primitives.py`)**:
  - Added `align_common_core` rigid rotation/reflection alignment across `reaction` and `catalytic_cycle` scenes for shared cyclic MCS subgraphs (`>= 5` atoms and `>= 50%` heavy-atom overlap).
  - Added wide catalyst-box non-crossing cycle arcs, tangential I/O ramps, automatic top reaction scheme row in `condition_optimization`, dynamic multi-line row height in `scope_grid`, and 5-segment split-top border support for `slide_frame.title`.
  - Added `composite` flush nested cards, uniform `equal_width` / `equal_height` sizing (including `"dashed"` `layout_only` frames), and `"retro"` (`⇒`) / `"no_go"` (`↛` with multi-line X-slash clearance) reaction arrows.
- **Stereochemical Scaffolds, Ring-Piercing Markush Groups & Organophosphorus/Fluorinated Chemistry**:
  - Added pre-layout `affiliated_assemblies` slot reservation and `CrossingBonds` support for ring-piercing `markush_pg` (`(OR)n`) and encompassing `bracket` annotations.
  - Added exact `1.000 BL` `4H5` and `5H4` *endo*-glycal half-chair templates with inner `C1=C2` double bonds, `[3.3.0]` bicyclic/envelope furanose conformers (`envelope_330` / `bicyclic_330`), and quaternary furanose `anomeric_bond_style="plain"`.
  - Added `BondIR.display` (`wavy` / `wedge` / `hash` / `plain` / `bold`), 2-deoxy-2-`Rf` dual wavy geometry, and stoichiometric chemical subscripts (`Rf`, `CH2Rf`, `N3`).
  - Added open-sector explicit `P-H` rendering on `>=3`-coordinate `PH` centers (`Ph2P(O)H`) and acyclic hinge rotamer/achiral-slot relaxation (`_relax_stitched_rotamers`) for bulky `C1(OH)(CH2P(=O)Ph2)` substituents.
  - Added `examples/11_fe_cl_migration_cycle.*` showcasing a visible-light Fe-catalyzed 1,2-Cl migration / diazidation catalytic cycle with `align_common_core`, isolated `Fe(III)–N3` catalyst box, and single-spot `highlight_peach` halo.
- **Expanded Automated Test Suite**:
  - Added `tests/test_developer_bug_report_regressions.py`, `tests/test_fig1_9_and_playbooks.py`, `tests/test_step1_refinements.py`, `tests/test_audit_and_midterm_regressions.py`, and `tests/test_unified_architecture.py`.

### Changed
- **MCP Parameter Validation & Scene Catalog Parity (`src/chemsmith/mcp_server.py`)**:
  - Enforced strict unknown-parameter rejection with close-match typo hints across `chem_draw`, `chem_verify`, and `chem_catalog`, and synchronized `_SCENE_KIND_ENUM` and `_SCENE_CATALOG` across all 13 scene kinds (`single`, `reaction`, `divergent`, `scope_grid`, `three_line_scope`, `condition_optimization`, `catalytic_cycle`, `panel_grid`, `row`, `col`, `grid`, `composite`, `text_card`).
- **Expanded Superatom Abbreviations (`72` total)**:
  - Added `OTIPS` (priority `91`), `OTES` (priority `86`), `TIPS` (priority `79`), and `TES` (priority `73`) to `src/chemsmith/assets/standard/abbreviations.json`.
- **Subblock `orientations` & Sequential Scaffold Mapping (`src/chemsmith/core/ir.py`, `layout/scene_layout.py`, `layout/mol_assembler.py`)**:
  - Added `"orientations"` support and validation on `composite` / `divergent` subblocks, deterministic sequential `fur_1`/`fur_2`/`fur_3` & `pyr_1`/`pyr_2` and molecule-prefixed scaffold mapping, `anomeric_h` highlights, and non-scaffold `rotate_deg`.
- **Bis-cis-1,3-Dioxolane `4C1` Pyranose Retention (`src/chemsmith/core/sugar_truth.py`, `scaffolds/pyranose_chair.py`)**:
  - Retained `4C1` chairs with `C6`/gem-methyl clearance for `1,2:3,4-di-O-isopropylidene-α-D-Galp` and `α-D-Allp` while preserving Topiramate Mills fallback.
- **Installer v2 & Cross-Platform Portability (`install.ps1`, `install.sh`, `uninstall.ps1`, `scripts/dsh_install_helper.py`, `dsh-bundle/cordis.patch.yml`)**:
  - Added `1.5s` mirror latency probing (`tuna`, `aliyun`, `pypi`), `NO_PROXY="*"` / `no_proxy="*"` domestic mirror proxy bypass, `180s` per-mirror wall-clock timeout, `mcp>=1.0.0,<2.0.0` dependency pin, quoted path preservation in `dsh-bundle/cordis.patch.yml`, portable `pwsh` / POSIX `bin/python` venv path resolution, and installation of both `SKILL.md` and `AI_SETUP.md` into `~/.dsh/skills/chemsmith/`.
- **Refreshed Examples & Documentation**:
  - Refreshed `examples/05_three_line_scope_balls.*`, `examples/06_catalytic_cycle.*`, and `examples/07_condition_table.{cdxml,svg,png}` and synchronized `README.md`, `README_EN.md`, `AI_SETUP.md`, `SKILL.md`, `CONTRIBUTING.md`, and `dsh-bundle/package.json`.

### Fixed
- **Gate 1 & Gate 2 Verification & Label-Bond Clearance (`src/chemsmith/gates/`, `canvas/vector_doc.py`)**:
  - Strengthened Gate 2 collision checks for multi-character labels (`OH`/`HO`/`NH`/`PH`/superatoms) vs. non-incident bonds using angular-gap `h_on_left` placement and directional `_trim_seg` clearance.
  - Added Gate 1 bond-order and radical-spin tamper detection.
- **CDXML Roundtrip, VectorDoc & External Export (`src/chemsmith/io/`, `core/sugar_truth.py`, `render/external.py`)**:
  - Fixed explicit-H, H-bond dimer, and multipage `.cdxml` roundtrip and `VectorDoc` emission edge cases.
  - Fixed `_attach_smiles_branch_3d` stereochemistry, aromaticity, 180-degree proper rotation, and `O`-prefixed substituent lookup in `src/chemsmith/core/sugar_truth.py`.
  - Fixed `uninstall.ps1` to preserve `SKILL.md` on unregister failure and added missing-output detection for external `.cdx` rendering in `render/external.py`.

## [0.1.0] - 2026-12-09 (Initial Release)
- Clean-room MIT conversational chemistry drawing engine exporting strict DTD `.cdxml`, `.svg`, and 2x-supersampled `.png` from unified `VectorDoc`.
- Built-in carbohydrate templates (`4C1`, `1C4`, half-chairs, Haworth, `[3.3.0]` envelopes), 68 expandable abbreviations, cyclic partial-bond transition states, dual-gate verification (Gate 1 + Gate 2), and DSH Plugin Marketplace support.
