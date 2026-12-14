# ChemSmith v0.5 Architecture: An Agent-Native ChemDraw

## 1. Core Thesis & Design Philosophy

**ChemSmith is not a black-box SMILES-to-image converter — it is an Agent-Native ChemDraw.**

Human organic chemists do not draw reaction schemes, mechanisms, or substrate matrices by solving independent 2D coordinate systems from scratch for every molecule. Instead, they operate a canvas using **six discrete, snap-constrained atomic operations**:

1. **Stamp Template**: Drop canonical ring/motif templates (`chair_4C1`, `furanose_haworth`, `furanose_oxo_3E`, `benzene`, `steroid`, `adamantane`, `generic_haworth`) with exact bond lengths and standard stereochemical conventions.
2. **Snap Attach**: Attach substituents at named sites (`C1`, `C2`, `C4`, `ortho`, etc.) along discrete canonical angles (`±90°`, equatorial, `30°`/`60°`/`120°`), with automatic left/right formula reversal and chemical subscripts.
3. **Clone & Local Edit (`Ctrl+C / Ctrl+V`)**: Clone an already-placed molecule in the scene and mutate only the 1–2 bonds/groups that actually change across a reaction step or substrate series.
4. **Discrete Symmetry Transform**: Mirror (`flip_x`, `flip_y`), rotate on ChemDraw's exact `30°` discrete lattice (`D6` symmetry group), reorder crossing planes (`CrossingBonds`), or highlight a newly formed bond.
5. **Align & Distribute**: Align objects by ring centers, reaction arrows, or baselines, and distribute spacing cleanly by true rendered ink bounds.
6. **Arrow & Annotate**: Place reaction arrows, curved mechanistic/electron-push arrows, brackets, and labels snapped to real ink clearance margins.

### Core Principle: Correctness by Construction (Make Illegal States Unrepresentable)

Rather than granting unconstrained continuous degrees of freedom and then stacking post-hoc guardrails to catch crooked bonds or drifted stereocenters, **ChemSmith v0.5 restricts internal construction and relief strictly to finite sets of chemically legal discrete states**:

- **Weak models** continue using simple "multiple-choice + fill-in-the-blank" (`SMILES` / `sugar_spec` + style presets like `thesis_minimal`), which ChemSmith compiles internally into these atomic operations.
- **Strong models** can invoke the atomic operations directly (`clone` + local edits, `canvas` + `align`/`distribute`, `face_toward`, `hero_bond`, `fold_hint`, `style_overrides`, `AtomIR(x, y)`), saving tokens while never being boxed in.
- **Gate 1 (Chemical Identity & 3D Stereochemical Truth)** remains non-negotiable on all real molecules.

---

## 2. Four-Layer Architecture

### Layer 0: Single Canvas Truth (`src/chemsmith/core/label_truth.py`)

Eliminates discrepancies between CDXML export, vector/SVG/PNG rendering, layout spacing, and geometry checks.

- **One canonical label resolver**: `resolve_chem_label(raw_text, *, bond_dx, bond_dy, font_size, explicit_align=None, face=0) -> ResolvedLabel`
  - Produces exact `(display_runs, justification, ink_bbox)` handling chemical subscripts (`face="32"` / `face="96"`), charges, Markush repeats (`(OR)ₙ`, `(OPG)ₙ`), and left-attachment formula reversal (`CF3 → F3C`, `AuPPh3 → Ph3PAu`, `OBn → BnO`, `OPG → PGO`).
  - Shared directly by `cdxml_writer.py`, `vector_doc.py`, `scene_layout.py`, and `geometry_gate.py`.
- **One clean geometry contract per molecule (`VisualFrame`)**:
  - `core_anchor`: `(cx, cy)` from structural ring/scaffold geometry — used **exclusively** for alignment (ring centers, reaction arrow midlines, column ring-X alignment, NOESY/orbital anchors).
  - `ink_extents`: `(left, right, top, bottom)` exact rendered ink distances from `core_anchor` — used **exclusively** for inter-element spacing (arrow clearances, column widths, tight canvas bounds).
  - Because `core_anchor` and `ink_extents` never mix, arrows cannot hit protruding labels (`(OR)ₙ`, `BnO`), NOESY anchors cannot drift, and tight canvases are never double-padded.

### Layer 1: Discrete-Snap Molecular Operations

1. **Programmatic `Ctrl+C / Ctrl+V` (`PoseSeed` Inheritance & Explicit `clone`)**:
   - **Shared Assembly Decisions (`PoseSeed`)**: Instead of blindly copying raw `(x, y)` floats across molecules (which risks copying a reactant's stereochemistry onto an inverted product), a `PoseSeed` captures the *discrete construction choices* of an anchor molecule: scaffold template/orientation, `C6` rotamer state, `alkyne_dir`, superatom fold set, and glycosidic dihedral slot.
   - **Automatic Reaction-Chain Inheritance (`inherit_pose: true` default across `reaction` / `catalytic_cycle` / `align_columns`)**: Across a reaction arrow (`Donor → Oxocarbenium → Product`, or `Disaccharide A → Disaccharide B`), downstream molecules inherit the upstream `PoseSeed` via RDKit MCS matching on unchanged cores while constructing changed reaction sites from their own true 3D stereochemistry. Unrelated reactants on the same side of an arrow (`Donor + Acceptor`) never cross-inherit; intentional ring flips opt out via `inherit_pose: false`.
   - **Explicit `clone` + Local Edits (for Strong Models & Scope Matrices)**:
     ```yaml
     items:
       - id: donor
         sugar_spec: {sugar: D-Glc, anomer: alpha, pg: Bn, aglycon: OABz}
       - id: oxo
         clone: donor
         edits:
           - {remove_site: C1}
           - {set_bond: [O5, C1, 2]}
           - {set_charge: [O5, 1]}
       - id: prod
         clone: donor
         edits:
           - {replace_site: C1, group: "OR'", stereo: beta, hero_bond: "#6A6199"}
     ```
     Enables drawing a 12-donor substrate matrix or multi-step glycosylation cascade by building the core once and mutating 1 site per entry.

2. **Finite Discrete Legal Relief (Zero Continuous Angle Nudging)**:
   - Locked canonical bonds (`4C1 C1-axial`, `Haworth C1–C4`, ring bonds, `120°` carbonyls, `180°` alkynes) have **0 degrees of freedom**.
   - Relievable substituents exist strictly in finite legal state sets:
     - Vertical terminal superatoms (`C2-OBn`): `{right_OBn, left_BnO}` (2 states).
     - Chair `C6-OR`: `{left_180, upright_-28}` (2 states).
     - Acyclic `sp³` chains: discrete `120°` zigzag flips.
   - Collision relief selects the lowest-clash combination strictly inside this legal discrete set using Layer 0's exact `ink_bbox` — making crooked bonds mathematically unrepresentable.

3. **Three Lightweight Storytelling & ChemDraw Transform Operations (Discrete Lattice Only)**:
   - `rotate_180_h` / `rotate_180_v` (**ChemDraw 3D Pancake Flip — Preserves Absolute Stereochemistry!**): Flips any chiral molecule horizontally or vertically in 3D space by reflecting coordinates AND automatically inverting `WedgeBegin ↔ Hashed` (using canonical `xflip` on sugars), so any chiral acceptor/ligand can turn to face a reaction arrow **without inverting `(R)/(S)` enantiomer configuration** (distinct from explicit 2D mirror `mirror_h` / `mirror_v` for drawing enantiomers!).
   - `hero_bond`: Highlights a target/newly formed bond (e.g., `Bold` + `#6A6199` / `#C0392B`).
   - `face_toward` (`"right" | "left" | "up" | "down" | "arrow"`): Selects the best orientation strictly from the 24-state `D6` symmetry group `{k × 30° | k = 0..11} × {normal, rotate_180_h}` for aromatics/non-sugars (preventing crooked rings and preserving chirality!) and `{normal, xflip}` (2 states) for sugars (preventing upside-down/sideways sugars).
   - `fold_hint` (`"pseudo_ring_6" | "alkyne_up" | "alkyne_down" | "extended"`): Walks a strict `60°/120°` unit-bond-length hexagonal lattice so folded chains (`n-pentenyl`) stay publication-crisp.

4. **Remaining Core Sugar Building Blocks**:
   - Native generic protecting group `pg: "PG"` in `sugar_spec` (typed Markush dummy placeholder emitting left/right adaptive `PGO` / `OPG` while keeping full Gate 1 ring & C1–C5 stereochemical verification).
   - Monounsaturated `C2=C3` / `C3=C4` Ferrier pyranoses and 2,3-unsaturated δ-lactones mapped cleanly to half-chair templates with dedicated `lift_3d` support for chiral `(C1, C4, C5)`.

### Layer 2: ChemDraw Canvas `Align` & `Distribute` Primitives

Extend `canvas` and `composite` with declarative alignment and spacing constraints directly mirroring ChemDraw's exact `Object → Align` (all 6 modes) & `Object → Distribute` (both modes) toolbar:
- `align` (all 6 standard modes + 3 chemistry-native modes): `left`, `right`, `center_x` (`L/R Centers`), `top`, `bottom`, `center_y` (`T/B Centers`), plus `ring_center_y`, `arrow_y`, and `title_baseline`.
- `distribute` (both modes): `horizontal` / `vertical` spacing ordered block IDs with uniform gap measured strictly from `ink_extents` (keeping outer anchors fixed or applying explicit `gap_pt`).
- Allows complex irregular topologies (dual-loop catalytic cycles, proton-shuttle hubs, comparative mechanistic trees) without adding bespoke monolithic scene kinds.

### Layer 3: Lightweight Incremental Patching (`edits` / `patch`)

Allow an agent reviewing a rendered preview PNG to apply targeted discrete tweaks (e.g., flip a specific label, toggle `C6` state, rotate a non-sugar intermediate by `k × 30°`, adjust a specific arrow gap) without regenerating an entire multi-panel recipe. Keep the MCP surface converged at 6 tools and keep `SKILL.md` strictly `<= 1,150` words.

---

## 3. Three-Milestone Implementation Plan (`v0.5.0`)

| Milestone | Scope | Key Modules | Acceptance Criteria |
|---|---|---|---|
| **M1 — Single Canvas Truth & Sugar Completeness** | Unified `resolve_chem_label` + `VisualFrame(core_anchor, ink_extents)`; `sugar_spec` `pg: "PG"` (`PGO`/`OPG`); monounsaturated `C2=C3`/`C3=C4` Ferrier half-chair + `lift_3d` | `core/label_truth.py` (new), `core/sugar_truth.py`, `scaffolds/pyranose_chair.py`, `io/cdxml_writer.py`, `canvas/vector_doc.py`, `layout/scene_layout.py`, `gates/geometry_gate.py` | Zero divergence between exported CDXML, SVG/PNG render, layout spacing, and Gate 2; `pg="PG"` & Ferrier α/β lactone/glycoside pass Gate 1 + Gate 2; all 163+ existing tests pass |
| **M2 — `Clone`, `PoseSeed` Inheritance & Discrete Relief** | Automatic reaction-chain `PoseSeed` inheritance (`inherit_pose: true` default, `false` opt-out); explicit `clone: <id>` + local `edits`; discrete finite-state collision relief | `core/ir.py`, `recipe.py`, `layout/pose_seed.py` (new), `layout/mol_assembler.py`, `layout/scene_layout.py` | Donor → Oxocarbenium → Product & Lactose reaction retain 0° drift and identical glycosidic bond lengths; 12-donor matrix built via `clone` passes Gate 1 + Gate 2; 0 crooked angles |
| **M3 — Discrete Storytelling, `Align`/`Distribute` & `v0.5.0` Release** | `face_toward` (`D6` 24-state / sugar 2-state), `hero_bond`, `fold_hint` (`pseudo_ring_6` lattice); `canvas` `align` & `distribute` primitives; lightweight `edits` patch; slim docs & CI | `core/ir.py`, `layout/mol_assembler.py`, `layout/scene_layout.py`, `layout/scene_primitives.py`, `SKILL.md`, `README*.md`, `CHANGELOG.md` | Dual-loop cycle & `n-pentenyl` / `Isocoumarin-Au` `face_toward` pass Gate 1 + Gate 2; `SKILL.md <= 1,150` words; full local CI + GitHub Actions Python 3.11 & 3.12 100% GREEN |
