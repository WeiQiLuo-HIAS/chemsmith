# ChemSmith — Conversational Chemistry Drawing Assistant

[简体中文](README.md) · [1-Minute Install](#1-one-minute-install--how-to-start) · [Beginner Guide ZH](docs/BEGINNER_GUIDE_ZH.md) · [FAQ](#4-faq) · [Changelog](CHANGELOG.md)

ChemSmith is a free, MIT-licensed chemistry drawing and stoichiometry assistant that runs locally on your own computer. Installed inside desktop [DeepSeek Harness (DSH)](https://github.com/deepseek-ai/deepseek-harness) (or Cursor, Claude Code, Windsurf, Codex, or Antigravity), it lets you describe molecules, reaction conditions, or drop in a sketch in plain language to produce crisp `.png` / `.svg` figures and editable ChemDraw `.cdxml` / `.cdx` files, alongside local molecular weight, reagent stoichiometry, and 4-decimal HRMS calculations.

> First time on GitHub? Copy the sentence below into your desktop DeepSeek Harness (DSH) or desktop AI client—it will install ChemSmith and walk you through your first figure in about a minute.

```text
Please install ChemSmith (https://github.com/WeiQiLuo-HIAS/chemsmith) following AI_SETUP.md, run the self-tests, and then walk me through drawing my first chemistry figure in plain language.
```

You can also open **Settings → Plugin Marketplace** inside desktop DSH, search `chemsmith`, and click **Install**. Mobile chat apps and browser web chats cannot run local plugins or write `.cdxml`/`.cdx` files to disk.

---

## No Long Manual Needed — Just Ask the AI in Plain Words

You do not need Python, coding skills, or even a local ChemDraw installation to export high-DPI `.png` and `.svg` figures for slides and papers. After installing, if you ever wonder how to input a structure, adjust font sizes or colors, lock consistent bond lengths across a thesis, or save a copy to your Desktop, simply ask the AI in ordinary words.

All molecular coordinates, layout, stoichiometry, and file exports run locally on your machine—unpublished research never leaves your computer for any external drawing server.

---

## 1. One-Minute Install & How to Start

1. Open a desktop AI client on Windows, macOS, or Linux: DeepSeek Harness (DSH) Desktop, Cursor, Claude Code, Windsurf, Codex, or Antigravity.
2. Paste the one-sentence install prompt above (or click **Install** in the DSH Plugin Marketplace). First-time setup installs local chemistry libraries in 1–5 minutes; click allow if prompted to run the local setup script.
3. Once setup reports self-tests passed, completely close and reopen your desktop AI app so the tools load.
4. Provide molecules whichever way is easiest—no need to type SMILES by hand:
   - In ChemDraw, select your structure, choose `Edit -> Copy As -> SMILES`, and paste it into chat (most accurate).
   - Drag in a literature screenshot, an old group-meeting slide image, or a photo of a handwritten lab notebook sketch and ask the AI to redraw it cleanly.
   - Attach an existing `.cdx` or `.cdxml` file to unify fonts, bond lengths, and borders in one step, or build on top of it.
   - Describe common structures and protecting groups in plain English (for example, "alpha-D-glucopyranose with 2-OBz and 4,6-benzylidene" or "1,4-Br migration through a five-membered cyclic transition state").

If you only have a rough idea (such as "draw a catalytic cycle" or "make a condition screening table"), the AI will ask two or three short chemistry questions before generating the figure.

---

## 2. What It Helps You Draw and Calculate

1. Reaction schemes, mechanisms, and catalytic cycles
   Draws multi-step routes, convergent branches, parallel dual-pathway arrows, dashed transition states, single-electron fishhook arrows, crossed no-reaction arrows, retrosynthesis arrows, and near-circular catalytic cycles. Unchanged core rings keep a consistent orientation across steps.

2. Native editable ChemDraw vector screening tables
   Places a centered reaction scheme directly above a clean vector condition optimization table in the same ChemDraw file—academic three-line or light-gray shaded header styles, automatic two-column splitting with a vertical dashed center divider when there are more than 10 entries, bold/lightly highlighted optimal rows, and width-wrapped bottom footnotes. Every rule and text cell remains editable inside ChemDraw.

3. Consistent bond-length scale across an entire paper or slide deck
   Optional fixed-width invisible white locking frames keep narrow single-molecule graphics and wide multi-step reactions at the exact same printed bond length in Word and PowerPoint, and prevent ChemDraw resize jumps after double-click editing.

4. Stereochemical scaffolds, carbohydrates, and 81 built-in abbreviations
   Includes 37 standard ring templates and 81 built-in chemical group abbreviations covering pyranose chairs (with stereochemistry-preserving 3D horizontal flips), the classic flat regular hexagon projection for `1,2:3,4-di-O-isopropylidene-α-D-Galp` (CAS 4064-06-6) as monomers or disaccharide acceptors, six literature oxocarbenium conformer families, `[3.3.0]` bicyclic furanosyl oxocarbeniums, norbornane, bicyclo[2.2.2]octane, adamantane, steroids, oligosaccharides, and full or compact `(ArCO)₂O` bracket shorthand for bulky symmetric anhydrides. Left-facing groups reverse automatically (`BnO-`, `F₃C-`, `O₂N-`), and Unicode subscripts/superscripts and Greek letters map cleanly to native ChemDraw formatting. Labs can also add custom ligands, colors, or templates without coding via [`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md).

5. Learns your group's drawing habits locally
   Any figure can be saved as a reversible project file. When you tweak font sizes, dim failed products to gray, or toggle explicit methyl labels and note why you made the change, ChemSmith stores those preferences locally on your computer and reuses them automatically in fresh sessions—even with lightweight models.

6. Legacy ChemDraw cleanup, local stoichiometry, and 4-decimal HRMS
   Drop in older `.cdx` / `.cdxml` files to strip stray slide boxes and normalize fonts and bond lengths. Supply substrates and equivalents to calculate molecular formulas, molecular weights, reagent masses/volumes, yields, and 4-decimal HRMS adducts (`[M+H]⁺`, `[M+Na]⁺`, `[M+NH₄]⁺`, `[M-H]⁻`, `[M+Cl]⁻`) locally.

Not intended for: macromolecular protein crystal structures or electrostatic surfaces (use PyMOL / ChimeraX), irregular polynuclear metal clusters, or automated NMR/MS spectrum assignment.

---

## 3. Sample Gallery (Rendered Directly by ChemSmith)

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
      <img src="examples/05_three_line_scope_balls.png" alt="Three-line scope with monosaccharide spheres" width="100%"/><br/>
      <b>05 · 3-Line Scope with Monosaccharide Spheres</b>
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
      <sub>More practical examples and custom pack guides: <a href="docs/CUSTOM_PACKS.md">Custom Packs</a> · <a href="CHANGELOG.md">Changelog</a>.</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="src/chemsmith/assets/gallery/gallery_sugar_intermediates.png" alt="Built-in Visual Template Gallery 1: Generic (OPG)n skeletons and reactive intermediates" width="100%"/><br/>
      <b>Visual Template Gallery 1 · Generic `(OPG)n` Skeletons &amp; Reactive Intermediates</b>
    </td>
    <td align="center" width="50%">
      <img src="src/chemsmith/assets/gallery/gallery_templates_and_decorations.png" alt="Built-in Visual Template Gallery 2: Sugar truth, organic scaffolds, and native orbitals" width="100%"/><br/>
      <b>Visual Template Gallery 2 · Verified Sugars, Organic Scaffolds &amp; Orbitals</b>
    </td>
  </tr>
</table>

> Scientific accuracy reminder: always open the generated `.cdxml`/`.cdx` in ChemDraw or inspect the `.png` closely to verify stereocenters, arrows, stoichiometry, and HRMS values yourself before presenting or submitting.

---

## 4. FAQ

- **The AI said installation finished, but it only drew ASCII text instead of a real figure.**  
  Completely close and reopen your desktop AI app once after installation. If it still does not load, ask the AI to run ChemSmith's self-test and repair the plugin configuration.

- **Can I use ChemSmith without buying or installing ChemDraw?**  
  Yes. ChemSmith generates high-DPI `.png`, `.svg`, `.cdxml`, and binary `.cdx` files locally with zero ChemDraw dependency. Whenever you or a collaborator want to tweak a bond or label manually in ChemDraw, double-click the `.cdxml` or `.cdx` file.

- **Does it work standalone, or can it connect with other open-source tools?**  
  ChemSmith works completely standalone inside any desktop AI client. If you also use [dsh-exoskeleton](https://github.com/WeiQiLuo-HIAS/dsh-exoskeleton) on desktop, the installer automatically links its preview workbench; if you use [ShellMind](https://github.com/WeiQiLuo-HIAS/ShellMind) on Android to snap benchtop notebook sketches, you can send those photos back to your computer to convert into clean reaction figures and stoichiometry tables.

---

## 5. Guides & Developer Reference

- Setup & agent guides: [`AI_SETUP.md`](AI_SETUP.md) · [`SKILL.md`](SKILL.md) · [`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md)

*The section below is for developers, CLI users, and contributors.*

<details>
<summary>Developer Install, CLI, 7 MCP Tools, Python API, Architecture &amp; License (click to expand)</summary>

### 1. Manual Install (Python 3.10+)

Installing `.[all]` installs `rdkit`, `PyYAML`, `Pillow`, and `mcp>=1.0.0,<2.0.0`.

```bash
git clone https://github.com/WeiQiLuo-HIAS/chemsmith.git
cd chemsmith
pip install -e ".[all]"
```

Verify locally:

```bash
python -X utf8 -m chemsmith packs
python -X utf8 -m chemsmith mcp --selftest
python -X utf8 -m unittest discover -s tests -p "test_*.py" -v
```

### 2. DSH Plugin Bundle & Generic MCP Client Config

- DSH plugin bundle ([`dsh-bundle/README.md`](dsh-bundle/README.md)):
  ```bash
  dsh plugin add "github:WeiQiLuo-HIAS/chemsmith#path:dsh-bundle"
  # or from a local clone:
  dsh plugin add "./dsh-bundle"
  ```
  If installed in an isolated venv, set `CHEMSMITH_MCP_COMMAND` and `CHEMSMITH_MCP_ARGS="-X utf8 -m chemsmith mcp"` before launching DSH.
- Generic MCP client (`claude`, `cursor`, `codex`, `antigravity`):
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

### 3. CLI & Python API

`chemsmith render` writes `.cdxml`, `.svg`, and `.png` by default.

```bash
python -X utf8 -m chemsmith packs
python -X utf8 -m chemsmith render examples/09_halogen_migration.yml -o out/09.cdxml
python -X utf8 -m chemsmith workbench ops.json -o out/wb.cdxml --preset thesis_a4 --cdx --png --emit-doc
python -X utf8 -m chemsmith feedback before.csmith.json after.csmith.json --category visual_hierarchy --scope local_lab_preference --note "..." --promote
python -X utf8 -m chemsmith prefs brief --preset slide_16_9
python -X utf8 -m chemsmith verify out/09.cdxml
python -X utf8 -m chemsmith preview out/09.cdxml --png out/09_preview.png
python -X utf8 -m chemsmith normalize legacy.cdx -o out/clean.cdxml --bond-length 25.2 --cdx --svg --png --json
python -X utf8 -m chemsmith stoich --json-input '[{"name":"PhBr","smiles":"Brc1ccccc1","role":"limiting","mmol":1.0}]' --json
python -X utf8 -m chemsmith mcp --selftest
```

```python
from chemsmith import Canvas, Mol, normalize_external_cdxml, render_recipe, run_workbench_ops

cv = Canvas(preset="thesis_a4")
h1 = cv.place(Mol.stamp("diacetonide_gal_flat"), x=120, y=100)
h2 = cv.step(h1, Mol.stamp("pyranose_4c1").markush("(OBn)n").attach("C1", "OMe", dir="eq"), above="Ph₃PAuNTf₂ (5 mol%)", below="CH₂Cl₂, -20 °C")
rxn = cv.group([h1, h2])
cv.table(
    headers=["Entry", "Catalyst", "Conditions", "Yield"],
    rows=[["1", "Ph₃PAuNTf₂ (5 mol%)", "CH₂Cl₂, -20 °C", "92% (12:1)"]],
    below=rxn,
    style="shaded_header",
    highlight_rows=[0],
)
res = cv.save("out/scheme.cdxml", emit_cdx=True, emit_png=True, emit_doc=True)
assert res["ok"]
```

### 4. Seven Converged MCP Tools

- `chem_draw`: Render recipes, SMILES, `sugar_spec`, `generic_haworth`, or flat shortcuts into `.cdxml`/`.cdx`/`.svg`/`.png` with `canvas_frame_width_pt` white-frame locking, `PoseSeed` pose inheritance, `clone` + local `edits`, `rotate_180_h` true 3D flips, `explicit_heteroatom_me`, `style_overrides`, and dual-gate verification.
- `draw_workbench`: Execute live `Mol` + `Canvas` ops (`stamp` incl. `protect`, `anhydride_shorthand="bracket2"|"square"`, `conformer="flat_hexagon"|"diacetonide_flat"`, `oxocarbenium_conformer="bicyclic_330"`, `clone`, `markush`, `clear_site`, `attach`, `set_label`, `recolor`, `dim`, `show_terminal_me`, `decorate`, `flip_h`/`flip_v`, `rotate`, `place`, `move`, `set_text`, `set_style`, `set_role`, `remove`, `step`, `bracket`, `arrow` incl. `parallel_2`/`dashed`/`no_go`/`blocked`/`eq`/`retro`, `curved_arrow`, `text`, `divider`, `table`, `align`, `distribute`, `group`) on `paper`/`thesis_a4`/`slide_16_9` presets with `.csmith.json` round-trip and local preference learning.
- `chem_verify`: Gate 1 (3D identity + cyclic `[C+]–O` ↔ `C=[O+]` resonance canonicalization) and Gate 2 geometry checks.
- `chem_read`: Parse `.cdxml` back into verified `ChemIR`, SMILES, formula, and InChIKey.
- `chem_catalog`: List style presets (`standard_acs`, `rsc`, `angew`, `thesis_clean`, `thesis_minimal`, `presentation`, `ppt_16_9`, plus user packs), `37` ring templates, `16` scene kinds, `81` built-in abbreviations, `starters`, `playbooks`, and learned `preferences`.
- `chem_stoich`: Local RDKit stoichiometry, yields, exact mass, and 4-decimal HRMS adducts (`[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M-H]-`, `[M+Cl]-`).
- `normalize_cdxml`: Pure-Python `.cdx` ↔ `.cdxml` codec and legacy ChemDraw file cleanup.

### 5. Architecture, Integrations & License

- Architecture docs: [`docs/ARCHITECTURE_V05.md`](docs/ARCHITECTURE_V05.md) · [`docs/DESIGN_V051_HUMAN_IN_THE_LOOP.md`](docs/DESIGN_V051_HUMAN_IN_THE_LOOP.md) · [`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md)
- Desktop workbench bridge: when `~/.dsh/workbench-v2` (`dsh-exoskeleton`) is present, `install.ps1` / `install.sh` mounts [`dsh-bundle/chemsmith-exoskeleton.mjs`](dsh-bundle/chemsmith-exoskeleton.mjs) automatically and `uninstall.ps1` / `uninstall.sh` removes it cleanly.
- License & trademark: released under the MIT License ([LICENSE](LICENSE)). ChemDraw® is a registered trademark of Revvity Signals Software, Inc.; ChemSmith is an independent open-source project and is not affiliated with Revvity.

</details>
