# ChemSmith

**ChemDraw for AI Agents.** Free, open-source chemistry drawing software — one canvas, human and AI working together.

> Independent open-source project (MIT License). Not affiliated with ChemDraw® or Revvity; interoperability is implemented via open `.cdx` / `.cdxml` formats.

[中文](README.md) · [Install](#1-install) · [Why ChemSmith](#2-why-chemsmith) · [What It Does](#3-what-it-helps-you-with) · [Core + Thin Shell](#4-standalone-core--open-thin-shell) · [FAQ](#5-faq)

<p align="center">
  <img src="docs/assets/desktop_workspace.png" alt="ChemSmith live vector chemistry workstation" width="96%"/>
</p>

---

## 1. Install

- **Windows Installer (recommended, no coding required)**: Download the latest `ChemSmith_Setup_xxx.exe` from [Releases](https://github.com/WeiQiLuo-HIAS/chemsmith/releases) and run it (if Windows SmartScreen shows a blue prompt, click **More info → Run anyway**). Open ChemSmith, click **AI Connect** at the top to connect installed desktop AI clients (DSH, Cursor, Claude, Antigravity, Codex), then restart that AI client.
- **Other AI Clients / Custom Harnesses / Web AI**: Open **AI Connect → Copy Adapter Protocol** (or run `cs adapter-kit`) and paste the protocol to your own agent so it can connect over MCP or write a thin host shell itself. For web-only chat, drag the blue card from the right panel into your chat window.
- **macOS / Linux / From Source**: Runs on Python 3.10+. See the [Developer Guide](#developer-guide) below.

---

## 2. Why ChemSmith

Existing ways to draw chemistry with AI each hit practical ceilings: raster image generators produce uneditable structures with broken valences; one-shot `.cdxml` scripts often require starting over after a minor layout issue; and automating desktop ChemDraw via ChemScript or Windows COM bridges still requires a commercial license and runs into host automation limits (such as curved mechanism arrows, equilibrium arrows, polymer bracket properties, and coupled movement).

**ChemSmith takes a different approach — a standalone, free, open-source shared canvas built for both chemists and AI agents:**

1. **One shared live canvas with familiar ChemDraw habits**  
   Your AI places molecules, attaches substituents, draws arrows, aligns layouts, and builds tables step by step right in front of you. Controls stay close to ChemDraw muscle memory (hotkeys, scroll to browse pages + `Ctrl+scroll` to zoom, oversized multi-page canvases, `Ctrl+C/V` interoperability), so you can drag structures, lock finished regions, or circle a spot with the red pen for localized revision without relearning a new tool.
2. **Structured canvas feedback that reduces dependence on vision models**  
   Every action returns live object positions and overlap diagnostics on a consistent geometric frame, letting text-only models build routine schemes and tables reliably. For intricate multi-step routes or literature reconstructions, visual inspection of exported previews is still recommended.
3. **Two-way ChemDraw interoperability + closed-loop lab workflow**  
   Read and write `.cdx` / `.cdxml`, export truly vector searchable multi-page `.pdf` / `.svg` / high-res `.png`, import local lab reagent inventory spreadsheets (e.g. X-MOL exports) for low-context agent lookup, and generate audited stoichiometry tables that never silently assume default equivalents or drop unresolved abbreviations.

---

## 3. What It Helps You With

- **Reaction schemes, mechanisms, and catalytic cycles**: Multi-step routes, divergent pathways, dashed transition-state brackets, single/double-barbed curved arrows, and catalytic cycles with consistent core orientation across steps.
- **Native vector screening tables, audited stoichiometry & local lab inventory**: Editable three-line condition tables below schemes; local X-MOL / Excel reagent inventory import so agents query CAS numbers and storage locations without bloating chat context; strict stoichiometry auditing (never silently fills default equivalents or drops unresolved abbreviations) and searchable multi-page vector PDF export.
- **Complex 3D scaffolds & carbohydrate chemistry**: Built-in chair pyranoses, oligosaccharide assembly, bridged/fused scaffolds, protecting groups, automatic left-side substituent mirroring, and native subscript/superscript formatting.
- **Consistent lab style & scaling**: Save your lab's bond lengths, colors, abbreviations, and visual habits locally so every figure dropped into a thesis or 16:9 slide deck shares uniform scale.

<table>
  <tr>
    <td align="center" width="50%">
      <img src="examples/06_catalytic_cycle.png" alt="Catalytic cycle with tangent entry and exit arrows" width="100%"/><br/>
      <b>Catalytic Cycles &amp; Branching Arrows</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/07_condition_table.png" alt="Reaction scheme with vector condition screening table" width="100%"/><br/>
      <b>Schemes + Editable Vector Condition Tables</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/09_halogen_migration.png" alt="Multi-step mechanism with dashed cyclic transition state" width="100%"/><br/>
      <b>Multi-Step Routes &amp; Dashed Transition States</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/02_lewis_x_trisaccharide.png" alt="Lewis X trisaccharide chair assembly" width="100%"/><br/>
      <b>Carbohydrate &amp; Stereochemical Scaffolds</b>
    </td>
  </tr>
</table>

---

## 4. Standalone Core + Open Thin Shell

ChemSmith follows a **standalone local core + thin host shell** architecture. Rather than hardcoding bespoke integrations for every AI product on the market, ChemSmith keeps the vector canvas, ChemDraw codec, and chemistry engine in one self-contained core exposed through standard MCP, CLI, and `app-rpc` JSON contracts.

- Common desktop AI clients (DSH, Cursor, Claude, Antigravity, Codex) connect automatically;
- For any other agent or custom harness, click **AI Connect → Copy Adapter Protocol** (or run `cs adapter-kit`) to obtain a self-contained contract with local paths, MCP config, and `app-rpc` rules — hand it to your own agent to wire up or build a thin shell (see [shells/ADAPTER_KIT.md](shells/ADAPTER_KIT.md) plus reference shells in `shells/antigravity/` and `shells/dsh/`);
- Any custom shell sending heartbeats via `app-rpc` automatically shows up as connected in the desktop dialog.

<p align="center">
  <img src="docs/assets/ai_connect_dialog.png" alt="AI connection manager with open adapter protocol entry" width="460"/>
</p>

---

## 5. FAQ

- **Does ChemSmith include its own LLM, and is it free?**  
  ChemSmith is 100% free and open-source under the MIT License. It does not bundle an LLM — it connects to the AI assistant you already use, so drawing quality scales with your chosen model.
- **Do I need ChemDraw installed?**  
  No. ChemSmith runs standalone and exports crisp `.png`, `.svg`, `.cdx`, and `.cdxml` files that anyone with ChemDraw can open and edit later.
- **Are unpublished structures uploaded to any server?**  
  No. ChemSmith runs 100% locally offline with no backend server; data only moves through your own AI conversation.
- **Can I drop outputs straight into a manuscript?**  
  ChemSmith removes repetitive layout work, but AI models can still occasionally misplace stereocenters or rare substituents. Always inspect the structure in the canvas or ChemDraw before submission.
- **My AI isn't controlling the canvas after installation.**  
  Restart your AI client once after connecting. If it still does not respond, click **AI Connect** at the top of ChemSmith to check status and reconnect.

---

## Developer Guide

<details id="developer-guide">
<summary>Source install, MCP config, CLI reference, and license (click to expand)</summary>

### 1. Install from Source

Requires Python 3.10+:

```bash
git clone https://github.com/WeiQiLuo-HIAS/chemsmith.git
cd chemsmith
pip install -e ".[all]"
```

Verify locally:

```bash
python -X utf8 -m chemsmith mcp --selftest
python -X utf8 -m chemsmith adapter-kit
python -X utf8 -m unittest discover -s tests -p "test_*.py" -v
```

### 2. Standard MCP Configuration (10 Tools with Explicit Boolean ToolAnnotations)

```json
{
  "mcpServers": {
    "chemsmith": {
      "command": "<PATH_TO_CS_OR_PYTHON>",
      "args": ["mcp"]
    }
  }
}
```

(From source, use `"args": ["-X", "utf8", "-m", "chemsmith", "mcp"]`.)

### 3. Common CLI Commands

```bash
cs studio                     # Launch native desktop live canvas
cs integrate --status         # Inspect detected local AI host connections
cs adapter-kit                # Print self-contained Core+Shell integration contract
cs guide                      # Print compact agent workflow guide
cs discover "catalytic cycle" # Query native primitives and JSON examples by intent
cs gesture - --doc rxn.csmith.json   # Execute live canvas gestures over stdin
cs app-rpc --json '{"action":"snapshot"}'  # Thin-shell JSON RPC bridge
cs stoich --json-input '[{"name":"PhBr","smiles":"Brc1ccccc1","role":"limiting","mmol":1.0}]' --json
cs inventory import lab_reagents.xls --json      # Import X-MOL/Excel reagent inventory locally
cs inventory check "Pd(PPh3)4" K2CO3 DMF --json  # Low-context batch stock & cabinet lookup
```

### 4. Documentation & License

- Open Thin-Shell Adapter Kit: [`shells/ADAPTER_KIT.md`](shells/ADAPTER_KIT.md) · [`shells/antigravity/`](shells/antigravity/) · [`shells/dsh/`](shells/dsh/)
- AI Setup & Agent Skill Docs: [`AI_SETUP.md`](AI_SETUP.md) · [`SKILL.md`](SKILL.md)
- Custom Lab Packs & Abbreviations (85 built-in standard abbreviations, plus `thesis_clean`): [`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md)
- Core MCP Tools: `chem_draw`, `draw_workbench`, `chem_canvas`, `chem_stoich`, `chem_inventory`, `chem_verify`, `chem_read`, `chem_catalog`, `normalize_cdxml`
- Changelog: [`CHANGELOG.md`](CHANGELOG.md)
- License & Trademark Notice: Released under the MIT License ([LICENSE](LICENSE)). ChemDraw® is a registered trademark of Revvity Signals Software, Inc. ChemSmith is an independent open-source project and is not affiliated with Revvity; interoperability is implemented solely via open file formats.

</details>
