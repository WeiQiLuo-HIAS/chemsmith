# ChemSmith — Agent-Native Conversational Chemistry Drawing Engine

**Repository & One-Click Install**: [https://github.com/WeiQiLuo-HIAS/chemsmith](https://github.com/WeiQiLuo-HIAS/chemsmith)

[中文零基础主说明 (README.md)](README.md) · [AI Auto-Setup (AI_SETUP.md)](AI_SETUP.md) · [Beginner Guide ZH (docs/BEGINNER_GUIDE_ZH.md)](docs/BEGINNER_GUIDE_ZH.md) · [Custom Packs Guide (docs/CUSTOM_PACKS.md)](docs/CUSTOM_PACKS.md) · [v0.5 Architecture (docs/ARCHITECTURE_V05.md)](docs/ARCHITECTURE_V05.md) · [v0.5.1 Human-in-the-Loop Design (docs/DESIGN_V051_HUMAN_IN_THE_LOOP.md)](docs/DESIGN_V051_HUMAN_IN_THE_LOOP.md) · [Agent Skill (SKILL.md)](SKILL.md) · [Changelog (CHANGELOG.md)](CHANGELOG.md)

> [!IMPORTANT]
> **Desktop AI Plugin (Not a Mobile/Web Chat App):** ChemSmith runs **100% locally** on your computer inside desktop AI workbenches (**DeepSeek Harness / DSH**, **Claude Code**, **Cursor**, **Windsurf**, **Codex**, or **Antigravity**). Mobile chat apps and browser web chats cannot install plugins or write editable `.cdxml`/`.cdx` files to disk. Paste [https://github.com/WeiQiLuo-HIAS/chemsmith](https://github.com/WeiQiLuo-HIAS/chemsmith) into your desktop AI client to let your AI install and walk you through your first figure.

> 💡 **For Desktop AI Assistants (DSH / Cursor / Claude Code / Codex / Antigravity):** See [`AI_SETUP.md`](AI_SETUP.md) for setup, [`SKILL.md`](SKILL.md) for figure generation guidelines, and [`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md) for zero-code custom packs.

**ChemSmith** is a free, MIT-licensed, clean-room **Agent-Native ChemDraw** engine that runs **100% locally** on your machine (zero external drawing servers, no ChemDraw installation required for `.png`/`.svg`/`.cdx` export, and full native `.cdxml`/`.cdx` interoperability when opening in ChemDraw):
- **Agent-Native ChemDraw Workbench (v0.5.0)**: live editable molecule stamps and canvas pages supporting ChemDraw's orthogonal workflows with zero raw XML — stamp templates or SMILES, clone and mutate single sites, apply Markush abbreviations, perform true 3D horizontal/vertical flips (`flip_h`/`flip_v`) preserving absolute stereochemistry, auto-measure reaction arrows (`step`), draw parallel dual-pathway (`parallel_2`), dashed, equilibrium, retrosynthetic, and crossed (`no_go`) arrows, brackets, hairlines, alignment/distribution, and `16:9` slide layouts, exporting DTD-valid `.cdxml`, pure-Python binary `.cdx`, `.svg`, and `.png`.
- **Reversible Project Documents & Rationale-Annotated Local Preference Learning (v0.5.1)**: save any figure as a lossless editable `.csmith.json` project file, reload and tweak objects semantically, record **why** each tweak was made (`legibility`, `visual_hierarchy`, `chemical_convention`, `chemistry_fix`, `layout_balance`, `group_house_style` + scope), and automatically distill recurring lab habits into `~/.chemsmith/packs/learned/preferences.json` — so even fresh cold-start sessions on lightweight models immediately match your group's house style while keeping all feedback 100% local and private.
- **Field-Tested Chemistry & Typography Polish (v0.5.2)**: renders complete symmetric anhydrides (e.g. MNBA) with automatic 180° dihedral clearance for crowded ortho superatoms (`NO2`), converts Unicode subscripts/superscripts (`Cp₂TiMe₂`, `49%ᵃ`) into native ChemDraw script faces, supports in-place concrete `-OH` capping (`protect="TES"|"TBS"|"Bn"`) on disaccharides and lactones, adds `"blocked"`/`"no_reaction"` crossed-arrow aliases, disambiguates β-C-glycoside `C1`/`C5` branches into proper `⁴C₁` chairs, and renders all four `[3.3.0]` bicyclic furanosyl oxocarbenium diastereomers collision-free.
- **Fixed-Width Invisible White Locking Frame & Canvas Presets (v0.5.0)**: lock an exact canvas width (`thesis_a4` at `1300 pt`, `slide_16_9` at `1056×594 pt`, or custom width) with an unfilled pure-white bounding rectangle so narrow single molecules and wide multi-step reactions keep **identical printed bond-length scale (`< 1%` variance)** in Word/PowerPoint, never jump in size after double-clicking inside ChemDraw, preserve exact width across binary `.cdx` round-trips, and report overflow warnings when content exceeds the locked frame.
- **Correctness-by-Construction Single-Molecule Stereochemistry (`37` Ring Templates & `74` Abbreviations)**:
  - True 3D `y_flip` (`rotate_180_h`) on pyranose chairs with front-bottom bold `O5–C5` preserving absolute stereochemistry;
  - Plain-solid 3D **norbornane** (`exo`/`endo`-norborneol, zero spurious cage wedges) and **bicyclo[2.2.2]octane** (`DABCO`) scaffolds alongside 3D adamantane cages, IUPAC A-B-C-D steroids, stretched `⁴C₁`/`¹C₄` chairs, all 6 literature oxocarbenium conformer families, `⁴H₅`/`⁵H₄` glycals & Ferrier half-chairs, and Haworth/`E₃`/`³E`/`[3.3.0]` furanoses;
  - Plain-solid equatorial `C7–Ph` on `4,6-O-benzylidene` acetals with full 3D stereo lifting, cyclic α-oxy `[C+]–O` ↔ `C=[O+]` resonance canonicalization, forward-only reaction-chain pose inheritance (`0°` core drift across `donor → oxocarbenium → product`), compact `AuPPh3`/`Ph3PAu` superatom folding, compact horizontal axial `O–CH2–CF3` and downward-right `C1–CH2–C(=O)–Ph` sidechains, strictly vertical `C1` & `C4` axial shafts, optional explicit heteroatom methyls (`-Me`), single-electron `fishhook` arrow standoff, and `74` built-in auto-reversing abbreviations (with carbon-ketone guards).
- **Publication-Grade Layouts, External `.cdx`/`.cdxml` Normalizer & Deterministic Stoichiometry + 4-Decimal HRMS**:
  - `thesis_minimal` (zero-clutter pure-chemistry mode), `thesis_clean` (tight Word-width manuscript mode), `presentation`, `standard_acs`, `rsc`, `angew`, and `ppt_16_9` presets, plus zero-code user packs in `~/.chemsmith/packs/` ([`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md));
  - Multi-step routes with convergent T-branches, column-aligned multi-row literature reviews, row-collinear 2×2 grids, near-circular catalytic cycles with tangential branch arrows, centered 3-line optimization tables, native shaded substituent spheres & unified legend frames, and one-step external `.cdx`/`.cdxml` normalization;
  - Pure-local RDKit stoichiometry (`chem_stoich`) computing molecular formulas, MW, exact monoisotopic mass, **4-decimal HRMS adducts (`[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M-H]-`, `[M+Cl]-`)**, reagent masses/volumes, and isolated yields, plus dual-channel lab-notebook archiving.

---

## Gallery (All Rendered Directly by ChemSmith)

<table>
  <tr>
    <td align="center" width="50%">
      <img src="examples/01_glucopyranose_chair.png" alt="alpha-D-glucopyranose chair" width="100%"/><br/>
      <b>01 · α-D-Glucopyranose Chair</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/02_lewis_x_trisaccharide.png" alt="Lewis X trisaccharide" width="100%"/><br/>
      <b>02 · Lewis X Trisaccharide</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/03_bicyclic_330_orbital.png" alt="Bicyclic [3.3.0] orbital and curved arrows" width="100%"/><br/>
      <b>03 · Bicyclic [3.3.0] Orbital &amp; Attack Arrows</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/04_orthoester_oxocarbenium_eq.png" alt="1,2-orthoester oxocarbenium equilibrium" width="100%"/><br/>
      <b>04 · 1,2-Orthoester ⇌ Oxocarbenium Card</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/05_three_line_scope_balls.png" alt="Three-line scope with SNFG balls" width="100%"/><br/>
      <b>05 · 3-Line Scope with SNFG Monosaccharide Balls</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/06_catalytic_cycle.png" alt="Catalytic cycle" width="100%"/><br/>
      <b>06 · Catalytic Cycle</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/07_condition_table.png" alt="Condition optimization table" width="100%"/><br/>
      <b>07 · Condition Optimization Table</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/08_markush_pon_divergent.png" alt="Markush bracket and divergent scheme" width="100%"/><br/>
      <b>08 · Markush (PO)n Bracket &amp; Divergent Route</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/09_halogen_migration.png" alt="1,4-Br halogen migration" width="100%"/><br/>
      <b>09 · Halogen Migration (1,4-Br Partial-Bond TS)</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/10_amino_migration_smiles.png" alt="Amino migration Smiles rearrangement" width="100%"/><br/>
      <b>10 · Amino Migration (Smiles Rearrangement TS)</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/11_fe_cl_migration_cycle.png" alt="Visible-light Fe-catalyzed 1,2-Cl migration cycle" width="100%"/><br/>
      <b>11 · Fe-Catalyzed 1,2-Cl Migration / Diazidation Cycle</b>
    </td>
    <td align="center" width="50%">
      <sub>Built-in JACS / Angew. Chem. design playbooks (`mechanism`, `control_experiments`, `condition_screening`, `substrate_scope`, `lab_notebook`) plus zero-code custom packs (`docs/CUSTOM_PACKS.md`).</sub>
    </td>
  </tr>
</table>

---

## Zero-Coding Beginner & Desktop AI Guide

### Prerequisites & 100% Local Privacy

| Requirement | What You Need | Beginner Notes |
| :--- | :--- | :--- |
| **1. Desktop OS** | Windows, macOS, or Linux computer | Mobile phones / tablets cannot run local plugins or save `.cdxml`/`.cdx` files. |
| **2. Desktop AI Workbench** | **DeepSeek Harness (DSH) Desktop** (recommended)<br/>or Claude Code / Cursor / Windsurf / Codex / Antigravity | Browser web chats and mobile chat apps do **not** support local MCP plugins or file output. |
| **3. Python or ChemDraw?** | **Zero coding & zero ChemDraw required** | No Python skills needed; exports crisp `.png`, `.svg`, `.cdxml`, and binary `.cdx` directly without ChemDraw. If you have ChemDraw, double-click `.cdxml` or `.cdx` anytime for manual tweaks. |

> **Free & 100% Local Privacy**: ChemSmith is MIT-licensed and free. All molecular coordinate generation, layout, stoichiometry, and `.cdxml` / `.cdx` / `.svg` / `.png` rendering run **100% locally on your computer**—unpublished molecules and routes never touch any external drawing server.

### One-Sentence Desktop AI Install

Open your desktop AI client (such as **DSH Desktop**) and paste:

```text
Please install ChemSmith (https://github.com/WeiQiLuo-HIAS/chemsmith) following AI_SETUP.md: run install.ps1 (or install.sh on macOS/Linux) in the repo root, reuse DSH's bundled Python if available, run the self-tests, and then help me draw my first figure.
```

- **What to expect**: Confirm any prompt asking permission to run the local setup script. The installer probes mirror latency, bypasses VPN system proxies on domestic mirrors automatically, and installs all dependencies in 1–5 minutes.
- **Important**: Once self-tests pass, **completely close and reopen your desktop AI app** so the MCP tools load cleanly.

### 4 Effortless Ways to Provide Molecules

1. **ChemDraw `Copy As -> SMILES` (Most Accurate)**: Select your structure in ChemDraw -> `Edit -> Copy As -> SMILES` -> paste into chat.
2. **Literature Screenshot or Whiteboard Photo (Fastest)**: Drag in a paper figure, old slide image, or hand-drawn sketch and ask AI to redraw it cleanly in `ACS` / `RSC` / `Angew` / thesis style.
3. **Existing `.cdx` / `.cdxml` Reference**: Attach a legacy ChemDraw file to normalize fonts/bond lengths/frames in one step or extend existing structures.
4. **Plain Text / IUPAC + Standard Abbreviations**: Describe scaffolds and protecting groups directly (e.g., `4,6-O-benzylidene-alpha-D-Glcp-OMe`, `exo-norborneol`, or `1,4-Br migration via 5-membered [C...Br...C] transition state`).

> [!CAUTION]
> **Always Verify Stereochemistry Before Presenting or Submitting:**
> Always open the generated `.cdxml`/`.cdx` in ChemDraw or zoom in on the `.png` to verify stereocenters, arrow directions, stoichiometry, HRMS values, and conditions yourself before using figures in slides or manuscripts.

---

<details>
<summary><b>Developer &amp; CLI Quickstart (pip / DSH Plugin / 7 MCP Tools / Workbench API / Architecture)</b></summary>

### 1. One-Click Install via DSH Plugin Marketplace (Recommended)

In **DeepSeek Harness (DSH) → Settings → Plugin Marketplace**, search **`chemsmith`** and click **Install**. Confirm the one-time setup script ([`install.ps1`](install.ps1) on Windows, [`install.sh`](install.sh) on macOS/Linux), which creates an isolated venv at `~/.dsh/chemsmith/venv`, installs `chemsmith[all]` (`mcp>=1.0.0,<2.0.0`), deploys [`SKILL.md`](SKILL.md) and [`AI_SETUP.md`](AI_SETUP.md) to `~/.dsh/skills/chemsmith/`, registers the MCP server in `cordis.patch.yml`, and runs `packs` + `mcp --selftest` (all 7 tools + live stdio JSON-RPC handshake). Restart DSH once after installation. Uninstall cleanly via `~/.dsh/chemsmith/uninstall.ps1` or `uninstall.sh`.

### 2. Manual / Developer Install

Requires **Python 3.10+**. Installing `.[all]` pulls in `rdkit`, `PyYAML`, `Pillow`, and `mcp>=1.0.0,<2.0.0`.

```bash
git clone https://github.com/WeiQiLuo-HIAS/chemsmith.git
cd chemsmith
pip install -e ".[all]"
```

Verify installation:

```bash
python -X utf8 -m chemsmith packs
python -X utf8 -m chemsmith mcp --selftest
python -X utf8 -m unittest discover -s tests -p "test_*.py" -v
```

### 3. DeepSeek Harness (DSH) Plugin Bundle or Generic MCP

- **DSH Plugin Bundle** ([`dsh-bundle/README.md`](dsh-bundle/README.md)):
  ```bash
  dsh plugin add "github:WeiQiLuo-HIAS/chemsmith#path:dsh-bundle"
  # or from a local clone:
  dsh plugin add "./dsh-bundle"
  ```
  If installed in an isolated venv, set `CHEMSMITH_MCP_COMMAND` to the venv Python executable and `CHEMSMITH_MCP_ARGS="-X utf8 -m chemsmith mcp"` before starting DSH.
- **Generic MCP Client (`claude`, `cursor`, `codex`, `antigravity`)**:
  ```json
  {
    "mcpServers": {
      "chemsmith": {
        "command": "<VENV_PYTHON_PATH>",
        "args": ["-X", "utf8", "-m", "chemsmith", "mcp"],
        "env": {
          "PYTHONPATH": "/path/to/chemsmith/src"
        }
      }
    }
  }
  ```

### 4. CLI & Python API

`chemsmith render` writes `.cdxml`, `.svg`, and `.png` by default (pass `--no-svg` / `--no-png` to suppress either).

```bash
python -X utf8 -m chemsmith packs
python -X utf8 -m chemsmith render examples/09_halogen_migration.yml -o out/09.cdxml
python -X utf8 -m chemsmith workbench ops.json -o out/wb.cdxml --preset thesis_a4 --cdx --png
python -X utf8 -m chemsmith verify out/09.cdxml
python -X utf8 -m chemsmith preview out/09.cdxml --png out/09_preview.png
python -X utf8 -m chemsmith normalize legacy.cdx -o out/clean.cdxml --bond-length 25.2 --cdx --svg --png --json
python -X utf8 -m chemsmith stoich --json-input '[{"name":"PhBr","smiles":"Brc1ccccc1","role":"limiting","mmol":1.0}]' --json
python -X utf8 -m chemsmith mcp --selftest
```

```python
from chemsmith import Canvas, Mol, normalize_external_cdxml, render_recipe, run_workbench_ops

# Agent-Native ChemDraw Workbench with 1300 pt invisible white locking frame
cv = Canvas(preset="thesis_a4")
donor = Mol.stamp("pyranose_4c1").markush("(OBn)n", keep=("C1",)).attach("C1", "OTf", dir="ax")
prod = donor.clone().clear_site("C1").attach("C1", "OMe", dir="eq")
h1 = cv.place(donor, x=80, y=120)
cv.step(h1, prod, above="MeOH, 2,6-lutidine, CH2Cl2, rt")
res = cv.save("out/scheme.cdxml", emit_cdx=True, emit_png=True)
assert res["ok"]

# Declarative recipe with locked white frame
r2 = render_recipe(recipe_dict, out_cdxml="out/recipe.cdxml", canvas_frame_width_pt=1300.0)
assert r2["ok"]
```

### 5. MCP Tools (7 Converged Tools — `"auto"`/`"custom"`-First Schemas)

- `chem_draw`: Render recipes, SMILES, `sugar_spec`, `generic_haworth`, or flat shortcuts into `.cdxml`/`.cdx`/`.svg`/`.png` with `canvas_frame_width_pt` white-frame locking, `PoseSeed` reaction-chain pose inheritance (`inherit_pose`), `clone` + local `edits`, `rotate_180_h` true 3D flips, `explicit_heteroatom_me`, `style_overrides`, `scaffolds`, `alkyne_dir`, freeform `canvas`, and dual-gate verification.
- `draw_workbench`: Execute live Agent-ChemDraw `Mol` + `Canvas` ops (`stamp`, `clone`, `markush`, `clear_site`, `attach`, `set_label`, `recolor`, `dim`, `show_terminal_me`, `decorate`, `flip_h`/`flip_v`, `rotate`, `place`, `step`, `bracket`, `arrow` incl. `parallel_2`/`dashed`/`no_go`/`eq`/`retro`, `curved_arrow`, `text`, `divider`, `align`, `distribute`, `group`) on `paper`, `thesis_a4`, or `slide_16_9` presets with locked white frames and `.cdxml`/`.cdx`/`.png`/`.svg` export.
- `chem_verify`: Validate an existing `.cdxml` file against Gate 1 (3D identity + cyclic `[C+]–O` ↔ `C=[O+]` canonicalization + plain-solid 3D cage/benzylidene lifting) and Gate 2 (geometry/collision checks).
- `chem_read`: Parse an existing `.cdxml` file into verified `ChemIR`, SMILES, formula, and InChIKey.
- `chem_catalog`: List installed style presets (`standard_acs`, `rsc`, `angew`, `thesis_clean`, `thesis_minimal`, `presentation`, `ppt_16_9`, plus user packs), `37` ring templates, `16` scene kinds, `74` built-in abbreviations, `starters`, and `5` design `playbooks`.
- `chem_stoich`: Pure-local RDKit stoichiometry & yield calculator computing formula, MW, `exact_mass`, 4-decimal `hrms` adducts (`[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M-H]-`, `[M+Cl]-`), equivalents, `mol%`, mass/volume, theoretical/isolated yield %, and Markdown tables.
- `normalize_cdxml`: Pure-Python binary `.cdx` ↔ `.cdxml` codec and one-step cleanup normalizer for legacy desktop ChemDraw files.

### 6. Architecture & Custom Packs

See [`docs/ARCHITECTURE_V05.md`](docs/ARCHITECTURE_V05.md) and [`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md) for the Layer 0–3 Agent-Native ChemDraw architecture (`label_truth.py`, `VisualFrame`, `PoseSeed`, `workbench/`, `bicyclic_and_metallocene.py`) and zero-code custom packs under `~/.chemsmith/packs/`.

</details>

---

## Ecosystem Matrix

Three decoupled open-source projects—each 100% useful standalone—combine seamlessly into a **benchtop photo -> desktop workbench -> verified chemistry archive** workflow:

| Project | Role & Core Capabilities | Standalone / Integration Mode |
| :--- | :--- | :--- |
| **[`ChemSmith`](https://github.com/WeiQiLuo-HIAS/chemsmith)** | **Pure-local Agent-Native ChemDraw & RDKit stoichiometry/HRMS engine** (`.cdxml` / `.cdx` / `.svg` / `.png` + `draw_workbench` + `chem_stoich` + `lab_notebook` playbook) | Runs 100% standalone inside single-window **DSH**, Cursor, Claude Code, Codex, and Antigravity |
| **[`dsh-exoskeleton`](https://github.com/WeiQiLuo-HIAS/dsh-exoskeleton)** | **Desktop multi-agent workbench & shared `/preview` sandbox** (`workbench-v2`, [docs](https://weiqiluo-hias.github.io/dsh-exoskeleton/)) | When `~/.dsh/workbench-v2` exists, `install.ps1` / `install.sh` automatically mounts [`dsh-bundle/chemsmith-exoskeleton.mjs`](dsh-bundle/chemsmith-exoskeleton.mjs) to `workbench-v2/parts/chemsmith.mjs`, enabling **`worker.chem`**, **`wb_chem_verify`**, and **`wb_chem_notebook_archive`**; cleanly removed by `uninstall.ps1` / `uninstall.sh` |
| **[`ShellMind`](https://github.com/WeiQiLuo-HIAS/ShellMind)** | **Root-free Android mobile companion** (snap bench/notebook notes, fetch literature share links, and queue tasks back to desktop) | Benchtop draft photos snapped in `ShellMind` flow via `dsh-exoskeleton` `/preview` into `worker.chem` (or drag photos directly into desktop chat) to produce `chem_stoich` tables + HRMS values and `thesis_clean` B&W reaction archives |

---

## License & Disclaimer

- Released under the **MIT License** ([LICENSE](LICENSE)).
- ChemDraw® is a registered trademark of Revvity Signals Software, Inc. ChemSmith is an independent open-source project and is not affiliated with Revvity; it only reads and writes documented chemistry interchange formats.
