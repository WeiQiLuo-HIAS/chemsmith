# ChemSmith — Clean-Room Conversational Chemistry Drawing Engine

[中文零基础主说明 (README.md)](README.md) · [AI Auto-Setup Instructions (AI_SETUP.md)](AI_SETUP.md) · [Beginner Guide ZH (docs/BEGINNER_GUIDE_ZH.md)](docs/BEGINNER_GUIDE_ZH.md) · [Agent Skill (SKILL.md)](SKILL.md) · [Changelog (CHANGELOG.md)](CHANGELOG.md)

> [!IMPORTANT]
> **Desktop AI Plugin (Not a Mobile/Web Chat App):** ChemSmith runs locally on your computer inside desktop AI workbenches (**DeepSeek Harness / DSH**, **Claude Code**, **Cursor**, **Windsurf**, **Codex**, or **Antigravity**). Mobile chat apps and browser web chats cannot install plugins or write editable `.cdxml` files to disk. Open [https://github.com/WeiQiLuo-HIAS/chemsmith](https://github.com/WeiQiLuo-HIAS/chemsmith) inside your desktop AI client and paste the link to let your AI install and walk you through everything.

> 💡 **For Desktop AI Assistants (DSH / Cursor / Claude Code / Codex / Antigravity):** See [`AI_SETUP.md`](AI_SETUP.md) for setup and [`SKILL.md`](SKILL.md) for figure generation guidelines. Mobile/web chat sessions without local shell/file access cannot install plugins directly.

**ChemSmith** is a free, MIT-licensed, clean-room chemistry diagramming engine that runs **100% locally** on your machine (no external drawing server, no ChemDraw installation required to export `.png`/`.svg`, and full native `.cdxml` export for optional manual editing in ChemDraw):
- **Native editable `.cdxml` files** that open cleanly in ChemDraw;
- **Crisp `.svg` vector graphics and 2x-supersampled `.png` previews** rendered from one unified `VectorDoc` intermediate representation using Python stdlib SVG + Pillow.

Designed around general organic synthesis and publication-ready figure workflows first, and specialized stereochemical scaffolds second:
- **General Organic Synthesis, Catalytic Cycles, Freeform Canvas & Publication Figures**: multi-step routes with **convergent vertical T-branch arrows** (auto-clearing main-arrow reagent captions) and **aligned monosaccharide & multi-ring disaccharide centerlines + unified row/grid title baselines**, retrosynthetic (`⇒`) and non-occurring (`↛`) arrows, **near-circular catalytic cycles with left-right height-symmetric external molecules, wrapped catalyst boxes, and boundary-anchored literature branch arrows** (smooth headless entering merge arcs, forward tangential exiting arcs, single grazing kissing-arcs for simultaneous enter/exit steps, guaranteed caption clearance, and automatic common-core alignment), **muted gray failed-target styling** (keeping `"N.D."` labels crisp black), left-aligned multi-panel `(a)/(b)` stacks, outer-arc NOESY correlation labels, dual-color mechanism/control-experiment cards, condition optimization tables with **auto-wrapped footnotes**, 3-line substrate scopes and centered-last-row grids with **native shaded substituent spheres & unified equivalence legend boxes**, **freeform canvas placement with custom text/line/box/arrow annotations** (plus inline bond-length/font overrides and flat 2D toggles when desired), `16:9` slide title frames, and the high-legibility **`presentation`** slide preset.
- **Academic Word / Thesis Tight Borderless & Minimalist Pure-Chemistry Modes (`thesis_clean` / `thesis_minimal`)**: pure Arial typography, tight content-cropped canvases (no excess poster margins), pure B&W centered 3-line screening tables (auto-aligned with wide top reaction schemes, auto-wrapped long footnotes), wrapped multi-row synthesis routes with leading continuation arrows, **column-aligned multi-row literature reviews** (locking `+` signs, single-step arrow start/end columns, flush-left multi-step cascades, shared right-hand citations, and regular-weight product yield notes), **reaction grids & horizontal sub-rows with row-collinear arrows, multi-char bold-tag + regular-title panel headers (`i)`/`ii)`/`iii)`), and opt-in thin pure-black dividers under `thesis_minimal`** (preserved cleanly without decorative clutter), minimalist scope grids (header reaction, automatic wide-substrate multi-column packing, inline rounded wavy-bond legend boxes, dashed unsuccessful row, auto-wrapped left-aligned footnote), and circular catalytic cycles. Choosing **`thesis_minimal`** strips all decorative outer cards and slide banners, simplifies multi-panel labels to crisp `a)`/`b)`, renders open unboxed monochrome catalytic cycles (with opt-in per-node boxes or center titles), and produces crisp 3-line B&W screening/scope figures.
- **One-Step External ChemDraw `.cdx` / `.cdxml` Normalizer (Pure-Python Binary `.cdx` Codec)**: drop in legacy desktop ChemDraw `.cdx` or `.cdxml` files (no ChemDraw installation needed) to strip decorative outer slide borders/header bars while preserving small interior legend boxes, unify multi-color captions to pure black, unify Latin fonts to Arial while keeping Symbol Greek and CJK fonts intact, proportionally rescale bond lengths (e.g., `14.4 → 25.2 pt`), tight-crop margins, **render native localized crossing-bond white knockout halos, vertically centered external group labels with clean bond-end gaps, and universal ChemDraw formula subscripts & ionic charges** (`NH₂`, `CH₂Cl₂`, `BF₃·OEt₂`, `(OR)₂`, `BF₄⁻`, `CCl₃`, `CF₃`, `NO₂`, `CO₂Me`), render headless lines cleanly, and export `.cdxml` / `.cdx` / `.svg` / `.png`.
- **Pure-Local RDKit Stoichiometry & Dual-Channel Lab-Notebook Archiving (`chem_stoich` + `lab_notebook`)**: **Handwritten / benchtop draft photos -> structured notebook archive & crisp B&W figures**—snap bench notes with mobile `ShellMind` or drag photos into desktop chat, compute deterministic MW, equivalents, `mol%`, mass/volume, and yield via `chem_stoich`, and archive `.cdxml` / optional `.cdx` / `.png` / `.svg`, `stoichiometry.json`, and `record.md` under `lab_notebook/<YYYY-MM-DD>_<EXP_ID>/`.
- **Inside-Locked Ring Double Bonds, True `120°` Symmetric Anhydrides, Migration TS & `180°` Alkynes**: exact desktop-ChemDraw double-bond inside locking across 5-/6-membered aromatic, fused (naphthalene, isocoumarin), and oxocarbenium rings; native curved-parenthesis `(R–C(=O))₂O` symmetric anhydrides (`MNBA`, `Bz₂O`, `Boc₂O`) with exact `120°` trigonal carbonyl geometry, upright regular benzene rings, and clean right-parenthesis bridge clearance; halogen migration (`[C···Br···C]‡` / `[C···Cl···C]‡`), amino migration / Smiles rearrangement (`[C···N···C]‡`), hydrogen atom transfer HAT (`[C···H···N]‡`), symmetric `Ph2P(O)H`, and exact `180°` collinear internal alkynes.
- **Canonical 3D/Polycyclic Scaffolds & Carbohydrate Stereochemistry**: automatic **3D adamantane chair cages** and **IUPAC A-B-C-D steroid tetracycles**; balanced stretched `⁴C₁` / automatic `¹C₄` chairs (`L-Rhap`, `L-Fucp`) and **all 6 literature oxocarbenium conformer families** (Chair-Direct default on substituted `D-Glcp⁺`/`L-Rhap⁺`, `⁴E` envelope, `⁴H₃`/`³H₄` generic half-chairs on bare rings, stereoelectronic side-on `⁴H₃`/`³H₄` half-chairs, `B₂,₅` boats with `4,6-O`-benzylidene acetals, and generic truncated 5/6-ring Haworth donors/oxocarbeniums alongside `⁴H₅`/`⁵H₄` *endo*-glycals and compact zero-crossing `E₃`/`³E`/`[3.3.0]` furanosyl oxocarbenium envelopes — **29 registered ring templates**); **strictly vertical axial `C1` bonds & universal down-left `C2` equatorial placement** (plus crisp `D-Manp` `C2` axial-UP clearance above `O5`, upward/downward `ABz` alkyne orientation, and anti-collinear `1,2`-orthoesters); **automatic wavy anomeric bonds & directional glyph-box heteroatom trimming** (`C1 ~~~ OAd`, `C1 ~~~ OABz`, explicit `O`, and vertical `P=(O)` with zero glyph piercing, plus inward-biased folded pseudo-ring terminal `C=C` bonds); **native borderless shaded substituent spheres & unified equivalence legend frames** (`[Sphere] ≡ [Donor + Bold Colored Stub + Wavy Cut]` with smart `C5–C6` up-right rotamer clearing); **uniform glycosidic bond lengths & zero-crossing upright `0°` disaccharides/oligosaccharides** (lactose, `(1→6)`, `(S)-CHF` mimics), **Haworth pentofuranoses (`D-xylofuranose`, `D-ribofuranose`, `D-arabinofuranose`, and strictly vertical quaternary-`C1` nucleosides/hemiketals like Remdesivir intermediates with left-justified `C2-BnO` clearance and automatic rear-bond crossing gaps)**, **one-step ring-crossing `(OR)n` Markush protecting groups (automatically lifting bare 6-membered `O`-rings / sugar δ-lactones into crisp `⁴C₁` chairs when `markush_protect` or an explicit chair conformer is set, with generous reaction-arrow clearance)**, and `1,2`-orthoester `⇌` oxocarbenium equilibrium cards.
- **74 Built-in Superatom Abbreviations & Native ChemDraw Interop**: 74 standard protecting groups and multi-hop reagents (`CCl3`, `=N2`, `NO2`, `NHBoc`, `CF3`, `Ac`, `Bz`, `Bn`, `TBS`, `TIPS`, `TES`, `OTES`, `OTIPS`, `PMB`, `Boc`, `Fmoc`, `Tf`, `OTf`, `NHTs`, `Bpin`, `OMe`, etc., **guarding carbon ketones like phenacyl *C*-glycosides and acetophenone from erroneous `Bz`/`Ac` folding** while folding `OBz`/`NHBz`/`NHAc` cleanly), strict DTD `.cdxml` export + built-in pure-Python `.cdx` binary interop with true Superatom molecular formulas, Symbol-font Greek mapping & proper formula subscripts (including external CDXML auto-subscripting), outward anti (`E`) `PTFAI` imidate donor conformations, **universal left-side & vertical collision-avoiding formula reversal** (`BnO-`, `F₃C-`, `O₂N-`, `MeO₂C-`, `Ph₃PAu-`, `Ph₃P-`, including acyclic poly-OBn diols) guarded against backwards labels, dual-gate geometry/collision/ring-bond/page-overflow verification, and `standard_acs` / `rsc` / `angew` / `thesis_clean` / `thesis_minimal` / `presentation` presets.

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
      <sub>Query `chem_catalog(section="playbooks")` for JACS / Angew. Chem. design playbooks across `mechanism`, `control_experiments`, `condition_screening`, and `substrate_scope`.</sub>
    </td>
  </tr>
</table>

---

## Zero-Coding Beginner & Desktop AI Guide

### Prerequisites & 100% Local Privacy

| Requirement | What You Need | Beginner Notes |
| :--- | :--- | :--- |
| **1. Desktop OS** | Windows, macOS, or Linux computer | Mobile phones / tablets cannot run local plugins or save `.cdxml` files. |
| **2. Desktop AI Workbench** | **DeepSeek Harness (DSH) Desktop** (recommended)<br/>or Claude Code / Cursor / Windsurf / Codex / Antigravity | Browser web chats and mobile chat apps do **not** support local MCP plugins or file output. |
| **3. Python or ChemDraw?** | **Zero coding & zero ChemDraw required** | No Python skills needed; exports crisp `.png` and `.svg` directly without ChemDraw. If you have ChemDraw, double-click the `.cdxml` anytime for manual tweaks. |

> **Free & 100% Local Privacy**: ChemSmith is MIT-licensed and free. All molecular coordinate generation, layout, and `.cdxml` / `.svg` / `.png` rendering run **100% locally on your computer**—unpublished molecules and routes never touch any external drawing server.

### What ChemSmith Excels At vs. When to Use 3D Tools

| Excels At (Publication & Presentation Ready) | Use Dedicated 3D / Spectral Tools Instead |
| :--- | :--- |
| • **General Organic Synthesis, Catalytic Cycles & Large Figures**: multi-step routes with convergent vertical T-branch arrows and aligned monosaccharide/disaccharide centerlines + unified row/grid title baselines, retrosynthetic (`⇒`) and failed-reaction (`↛`, auto-clearing reagents like `+ H₂O`) arrows, near-circular catalytic cycles with auto-wrapped catalyst boxes and boundary-anchored headless entering, tangential exiting, and single kissing-arc branch arrows plus automatic common-core alignment, muted gray failed-target styling (with crisp black `"N.D."` labels), left-aligned multi-panel `(a)/(b)` stacks, outer-arc NOESY labels, control-experiment cards, centered three-line condition optimization tables with auto-wrapped footnotes, substrate scopes and centered-last-row grids, `16:9` slide title frames, and uniform card grids<br/>• **Inside-Locked Ring Double Bonds, True `120°` Anhydrides, Migration TS & `180°` Alkynes**: exact desktop-ChemDraw inside double-bond locking across 5-/6-membered aromatic, fused, and oxocarbenium rings; native curved-parenthesis `(R–C(=O))₂O` symmetric anhydrides (`MNBA`, `Bz₂O`, `Boc₂O`) with exact `120°` carbonyl geometry and upright regular benzene; halogen migration (`[C···Br···C]‡` / `[C···Cl···C]‡`), amino migration / Smiles rearrangement (`[C···N···C]‡`), HAT (`[C···H···N]‡`), symmetric `Ph₂P(O)H`, and exact `180°` internal alkynes<br/>• **Canonical Scaffolds & Carbohydrates**: official pointed-apex 3D adamantane cages & IUPAC A-B-C-D steroids; `4C1` / auto-`1C4` (`L-Rhap`, `L-Fucp`) / **authentic `60°`-sidewall `⁴H₃`, `³H₄` oxocarbenium & `⁴H₅`, `⁵H₄` *endo*-glycal half-chairs** (with flush bold-mitered `C2→C1` wedges and **29 registered ring templates** covering all 6 literature oxocarbenium families — Chair-Direct, `⁴E`, `⁴H₃`/`³H₄` generic & side-on, `B₂,₅` boat, generic truncated Haworth, and compact 5-membered `E₃`, `³E`, `[3.3.0]` envelopes) / **strictly vertical axial `C1` & down-left `C2` equatorial placement** (for bulky `C1`-aryl ketosides, `TCAI`, `ABz`, *exo*-glycals, `3°` anomeric radicals, and explicit `C1-H` `2-O`-diazoacetates) / **automatic wavy bonds for unassigned `α/β` anomers** & unspecified `C=N` imines / compact bis-acetonide `4C1` chairs / `Neu5Ac` & `Kdo` glycerol chains / glycosyl carboxamides, **outward zigzag exocyclic `-CH2-X` chains** (`-CH2-P(O)Ph2`, `-CH2-CF3`, `-CH2-CO2Me`), `Decoyinine` & symmetric Haworth hemiketals, elevated `[3.3.0]` bicyclic oxocarbenium canopy + orbitals & curved arrows, `(OR)n` Markush brackets, SNFG monosaccharide balls, zero-crossing upright `0°` disaccharides & oligosaccharides (`(1→6)` and `(S)-CHF` mimics), and `1,2`-orthoester `⇌` oxocarbenium cards<br/>• **74 Superatom Abbreviations & Native ChemDraw Interop**: 74 standard multi-hop protecting groups & reagents (`CCl₃`, `=N₂`, `NO₂`, `NHBoc`, `CF₃`, `Ac`, `Bz`, `Bn`, `TBS`, `TIPS`, `TES`, `OTES`, `OTIPS`, `PMB`, `Boc`, `Fmoc`, `Tf`, `OTf`, `NHTs`, `Bpin`, `OMe`, etc.), true Superatom formulas, Symbol-font Greek letters, auto-flipped left-side groups, dual-gate collision/ring-bond/page-overflow checks, and `standard_acs` / `rsc` / `angew` / `thesis_clean` / `presentation` presets | • Protein macromolecule crystal structures & electrostatic potential surfaces (use PyMOL / ChimeraX)<br/>• Highly irregular polynuclear metal clusters or 3D crystal packing<br/>• Automated NMR/HRMS structure elucidation (assign spectra first, then draw) |

### One-Sentence Desktop AI Install

Open your desktop AI client (such as **DSH Desktop**) and paste:

```text
Please install ChemSmith (https://github.com/WeiQiLuo-HIAS/chemsmith) following AI_SETUP.md: run install.ps1 (or install.sh on macOS/Linux) in the repo root, reuse DSH's bundled Python if available, run the self-tests, and then help me draw my first figure.
```

- **What to expect**: Confirm any prompt asking permission to run the local setup script. Installer v2 probes mirror latency in `1.5 s`, forces `NO_PROXY="*"` for domestic mirrors to bypass VPN system proxies, switches mirrors automatically after a `180 s` timeout if needed, and installs `RDKit` + `Pillow` + `PyYAML` + `mcp` in 1–5 minutes.
- **Important**: Once self-tests pass, **completely close and reopen your desktop AI app** so the MCP tools load cleanly.

### Dual-Mode Workflow: Fast-Lane vs. Mentor Grill-Me

- **Full structures & conditions provided → Fast-Lane**: Give your substrates, reagents, and layout request, and AI renders `.cdxml` / `.svg` / `.png` immediately with zero follow-up questions.
- **Only a rough idea → Mentor Grill-Me**: If you only state a high-level goal (e.g., *"draw a catalytic cycle / radical trapping control experiment / condition table / substrate scope"*), AI calls `chem_catalog(section="playbooks")` across **4 top-journal design playbooks** (*JACS* / *Angew. Chem.* / *Nat. Chem.*: `mechanism`, `control_experiments`, `condition_screening`, `substrate_scope`) and asks **2–3 pure chemistry questions** (never code, coordinates, or pixel sizes) to lock down the key message, bystander abbreviations, and layout before rendering.

### 4 Effortless Ways to Provide Molecules

1. **ChemDraw `Copy As -> SMILES` (Most Accurate)**: Draw or select your structure in ChemDraw -> `Edit -> Copy As -> SMILES` -> paste into chat.
2. **Literature Screenshot or Whiteboard Photo (Fastest)**: Drag in a paper figure, old slide image, or hand-drawn sketch and ask AI to redraw it cleanly in `ACS` / `RSC` / `Angew` style.
3. **Existing `.cdxml` Reference**: Attach a group `.cdxml` file so AI can preserve or restyle existing molecules and layouts.
4. **Plain Text / IUPAC + Standard Abbreviations**: Describe scaffolds and protecting groups directly (e.g., `alpha-D-glucopyranose with 1-OTf and 2-OBz` or `1,4-Br migration via 5-membered [C...Br...C] transition state`).

### Copy-Paste Prompt Templates

<details>
<summary><b>Click to expand: Ready-to-use prompts (including Control Experiments & Mentor Grill-Me)</b></summary>

1. **Catalytic Cycle with Common-Core Alignment**
   > Draw a 4-step clockwise catalytic cycle in `standard_acs` style with `align_common_core` enabled so the shared substrate core stays locked in orientation across intermediates, plus incoming substrate and outgoing product arrows. Export `.cdxml` and `.png`.
2. **Halogen Migration / Smiles Rearrangement TS**
   > Draw a 1,4-bromine migration scheme: reactant on the left, a 5-membered `[C...Br...C]` partial-bond cyclic transition state with electron-pushing curved arrows in the middle, and the rearranged product on the right with conditions and yield.
3. **Control Experiments (TEMPO Trapping + Crossover Dual Cards)**
   > Draw a dual-color control-experiment comparison panel (`equal_width` and `equal_height`): left light-blue card for TEMPO radical trapping (`TEMPO (2.0 equiv)`, reaction suppressed shown with a `"no_go"` `↛` arrow and `Trace` label, plus the trapped adduct); right light-green card for the crossover control showing no intermolecular crossover product. Export `standard_acs` `.cdxml` and `.png`.
4. **Condition Screening Table**
   > Put the reaction scheme at the top and a 5-row condition optimization table underneath (`Entry`, `Catalyst`, `Solvent`, `Temp`, `Yield`), highlighting the optimal entry.
5. **Mentor Grill-Me Mode (From a Rough Idea Only)**
   > I want to put a **catalytic cycle** (or **mechanistic control experiment**) for a dual-catalytic radical migration in my group-meeting slides, and I only have a rough idea so far. Please ask me 2–3 pure chemistry questions first (using the top-journal playbooks) to clarify core simplification, catalyst box, and key takeaway, then draw a *JACS*-style figure.

</details>

> [!CAUTION]
> **Always Verify Stereochemistry Before Presenting or Submitting:**
> AI excels at clean layouts, dashed transition states, and journal styling, but complex multi-stereocenter molecules or new scaffolds can still suffer from inverted wedges/hashes, shifted curved-arrow endpoints, or omitted substituents. **Always open the generated `.cdxml` in ChemDraw or zoom in on the `.png` to verify stereocenters, arrow directions, stoichiometry, and conditions yourself before using it in slides or manuscripts.**

### Troubleshooting FAQ

- **AI responded with ASCII/text boxes instead of drawing**: 90% of the time you forgot to **restart DSH / your desktop AI client** after installation. Close it completely and reopen it; if needed, ask AI to check `python -X utf8 -m chemsmith mcp --selftest` per `AI_SETUP.md`.
- **VPN / proxy stalls `pip` on mirror downloads**: Installer v2 automatically probes mirrors in `1.5 s`, sets `NO_PROXY="*"` for domestic mirrors, and switches mirrors after `180 s`. If GitHub cloning is slow, download the repo ZIP (`<> Code -> Download ZIP`), unzip it, and tell AI to run `install.ps1` / `install.sh` inside the unzipped folder.
- **No ChemDraw installed?**: No problem—`.png` and `.svg` work everywhere without ChemDraw, and anyone with ChemDraw can open your `.cdxml` later.

---

## Developer & CLI Quickstart

### 1. One-Click Install via DSH Plugin Marketplace (Recommended)

In **DeepSeek Harness (DSH) → Settings → Plugin Marketplace**, search **`chemsmith`** and click **Install**. Confirm the one-time setup script ([`install.ps1`](install.ps1) on Windows, [`install.sh`](install.sh) on macOS/Linux — installer v2), which:
1. Finds Python 3.10+ (reusing DSH Desktop's bundled Python runtime automatically if no system Python is installed) and creates an isolated venv at `~/.dsh/chemsmith/venv`.
2. Installs `chemsmith[all]` (`rdkit`, `PyYAML`, `Pillow`, `mcp>=1.0.0,<2.0.0`) using a 1.5 s mirror latency probe, `NO_PROXY="*"` direct bypass for domestic mirrors (tuna/aliyun), and a 180 s wall-clock timeout fallback across mirrors.
3. Copies both [`SKILL.md`](SKILL.md) and [`AI_SETUP.md`](AI_SETUP.md) to `~/.dsh/skills/chemsmith/` and example recipes to `~/.dsh/chemsmith/examples/`.
4. Registers the `chemsmith` MCP server cleanly inside your DSH profile `cordis.patch.yml` and runs `packs` + `mcp --selftest` (including a live stdio JSON-RPC `initialize` + `tools/list` handshake).

Restart DSH Desktop once after installation. To uninstall cleanly anytime, run `~/.dsh/chemsmith/uninstall.ps1` (Windows) or `bash ~/.dsh/chemsmith/uninstall.sh` (macOS/Linux).

### 2. Manual / Developer Install

Requires **Python 3.10+**. Installing `.[all]` pulls in `rdkit`, `PyYAML`, `Pillow`, and `mcp`.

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
  If `pip install -e ".[all]"` was run inside an isolated virtual environment, `chemsmith-mcp` is not on your global `PATH`; set `CHEMSMITH_MCP_COMMAND` (e.g. `<venv>/Scripts/python.exe` on Windows or `<venv>/bin/python` on macOS/Linux) and `CHEMSMITH_MCP_ARGS="-X utf8 -m chemsmith mcp"` before starting/restarting DSH.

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
python -X utf8 -m chemsmith verify out/09.cdxml
python -X utf8 -m chemsmith preview out/09.cdxml --png out/09_preview.png
python -X utf8 -m chemsmith normalize legacy.cdx -o out/clean.cdxml --bond-length 25.2 --cdx --svg --png --json
python -X utf8 -m chemsmith stoich --json-input '[{"name":"PhBr","smiles":"Brc1ccccc1","role":"limiting","mmol":1.0}]' --json
python -X utf8 -m chemsmith mcp --selftest
```

```python
from chemsmith import normalize_external_cdxml, render_recipe

result = render_recipe(recipe_dict, out_cdxml="out/scheme.cdxml", emit_svg=True, emit_png=True)
assert result["ok"]

norm = normalize_external_cdxml("legacy.cdx", "out/clean.cdxml", target_bond_length=25.2, write_cdx=True, write_png=True)
assert norm["ok"]
```

### 5. MCP Tools (6 Converged Tools)

- `chem_draw`: Render a recipe (YAML/JSON dict), SMILES, sugar spec, `generic_haworth`, or flat choice+fill-in-the-blank parameters (`title`, `subtitle`, `kind`, `style_pack`, `reactants`, `products`, `reagent`, `condition`, `yield`, `style_overrides`, `scaffolds`, `alkyne_dir`) into `.cdxml`, `.svg`, `.png` (and optional `.cdx`) with dual-gate verification, strict unknown-parameter typo hints, automatic `row` / `col` / `grid` layout for `items`, freeform `canvas` blocks/arrows, and generic `text`/`line`/`box`/`arrow` annotations.
- `chem_verify`: Validate an existing `.cdxml` file against Gate 1 (DTD schema/attributes) and Gate 2 (geometry/collision/bond-length checks), with optional preview emission and strict parameter validation.
- `chem_read`: Parse an existing `.cdxml` file into structured molecules and text elements for inspection or restyling.
- `chem_catalog`: List installed style presets (`standard_acs`, `rsc`, `angew`, `thesis_clean`, `thesis_minimal`, `presentation`), ring templates (`29` registered templates covering all 6 literature oxocarbenium conformer families, `60°`-sidewall `4H5`/`5H4` *endo*-glycal & `4H3`/`3H4` pyranosyl half-chairs, and `E3`/`3E`/`bicyclic_330` furanosyl envelopes), scene kinds, all 74 built-in abbreviations, and **5 design `playbooks`** (`section="playbooks"`, `genre="mechanism"|"control_experiments"|"condition_screening"|"substrate_scope"|"lab_notebook"`) supporting Fast-Lane vs Mentor Grill-Me coaching.
- `chem_stoich`: Pure-local RDKit stoichiometry and yield calculator computing molecular formulas, MW, exact mass, equivalents, `mol%`, mmol, purity-corrected mass (mg), solvent/reagent volumes (mL / uL), theoretical yield, actual yield %, and clean Markdown tables (CLI fallback: `chemsmith stoich`).
- `normalize_cdxml`: Normalize an externally authored desktop ChemDraw `.cdx` or `.cdxml` file in one step (built-in pure-Python binary `.cdx` codec): strip outer slide borders/header bars while keeping small interior boxes, recolor captions/documents to pure black, unify Latin fonts to Arial (preserving Symbol Greek and CJK fonts), proportionally rescale to a target bond length, tight-crop margins, and optionally emit `.cdx` / `.svg` / `.png`.

---

## Architecture & Clean-Room Boundaries

1. **Scaffolds & Scene Layout (`chemsmith.scaffolds`, `chemsmith.layout`)**: Collision-free `SceneGraph` (supporting general organic reaction schemes, catalytic cycles with `align_common_core` and `clean_arc`, control-experiment & centered 3-line condition tables, `row`/`col`/`grid`/minimalist substrate scopes, wrapped multi-row routes, `slide_frame.title`, `"retro"` and `"no_go"` arrows with automatic label clearance, `equal_width`/`equal_height`), pointed-apex 3D adamantane & IUPAC steroid cages, `4H3` oxocarbenium / α-face anomeric radical / ulosonic glycerol / upright disaccharide carbohydrate scaffolds, native symmetric anhydride `(R-C(=O))2O` curved parentheses, `partial`/`hbond` cyclic transition-state dashed bonds, 74-abbreviation multi-hop expansion, `BondIR.display` (`wavy`/`wedge`/`hash`/`plain`/`bold`), subblock-level `orientations` & sequential `fur_1`/`fur_2`/`pyr_1` cross-molecule mapping, SNFG symbol placement, and electron-pushing curved arrows.
2. **Core (`chemsmith.core`)**: Style presets (`standard_acs`, `rsc`, `angew`, `thesis_clean`, `thesis_minimal`, `presentation`), layout geometry constants, sugar branch attachment/conformer builder, and dual validation gates (Gate 1 DTD/Schema + Gate 2 geometry/collision, ring double-bond inside lock, text page-boundary guard & arc consistency).
3. **Unified Canvas (`chemsmith.canvas`)**: Single `VectorDoc` intermediate representation emitting both stdlib `.svg` and Pillow 2x-supersampled `.png` (directional bond trimming eliminates white halo artifacts over colored cards, automatic formula subscripts on external CDXML atom labels, and clean headless line rendering).
4. **Strict CDXML / CDX I/O (`chemsmith.io`)**: Strict DTD-compliant `.cdxml` writer/reader, clean-room pure-Python binary `.cdx` (`VjCD0100`) ↔ `.cdxml` codec, and `normalize_external_cdxml` cleanup pipeline with zero proprietary binaries or reverse-engineered dependencies.

---

## Ecosystem Matrix

Three decoupled open-source projects—each 100% useful standalone—combine seamlessly into a **benchtop photo -> desktop workbench -> verified chemistry archive** workflow:

| Project | Role & Core Capabilities | Standalone / Integration Mode |
| :--- | :--- | :--- |
| **[`ChemSmith`](https://github.com/WeiQiLuo-HIAS/chemsmith)** | **Pure-local chemistry graphics & RDKit stoichiometry engine** (`.cdxml` / `.svg` / `.png` + `chem_stoich` + `lab_notebook` playbook) | Runs 100% standalone inside single-window **DSH**, Cursor, Claude Code, Codex, and Antigravity |
| **[`dsh-exoskeleton`](https://github.com/WeiQiLuo-HIAS/dsh-exoskeleton)** | **Desktop multi-agent workbench & shared `/preview` sandbox** (`workbench-v2`, [docs](https://weiqiluo-hias.github.io/dsh-exoskeleton/)) | When `~/.dsh/workbench-v2` exists, `install.ps1` / `install.sh` automatically mounts [`dsh-bundle/chemsmith-exoskeleton.mjs`](dsh-bundle/chemsmith-exoskeleton.mjs) to `workbench-v2/parts/chemsmith.mjs`, enabling **`worker.chem`** (including `mcp__chemsmith__chem_stoich`), **`wb_chem_verify`** (Gate 1 + Gate 2 + `/preview` lightbox), and **`wb_chem_notebook_archive`** (`lab_notebook/<YYYY-MM-DD>_<EXP_ID>/` + `/preview` card); cleanly removed by `uninstall.ps1` / `uninstall.sh` |
| **[`ShellMind`](https://github.com/WeiQiLuo-HIAS/ShellMind)** | **Root-free Android mobile companion** (snap bench/notebook notes, fetch literature share links, and queue tasks back to desktop) | Benchtop draft photos snapped in `ShellMind` flow via `dsh-exoskeleton` `/preview` `mobile.artifact` into `worker.chem` (or drag photos directly into desktop chat) to produce `chem_stoich` tables and `thesis_clean` B&W reaction archives |

---

## License & Disclaimer

- Released under the **MIT License** ([LICENSE](LICENSE)).
- ChemDraw® is a registered trademark of Revvity Signals Software, Inc. ChemSmith is an independent open-source project and is not affiliated with Revvity; it only reads and writes the documented plain-text `.cdxml` exchange format.
