# ChemSmith `v0.5.1` Architectural Design: Human-in-the-Loop Visual Editing & Rationale-Annotated Feedback Corpus

> **Status**: Approved Design Specification (Pre-Implementation Anchor)  
> **Target Version**: `v0.5.1` (Foundation Seams) → `v0.5.2+` (Interactive Visual Editor & Learning Loop)  
> **Scope**: Universal Chemistry Agent-Native ChemDraw (`chemsmith.workbench`)

---

## 1. Core Design Philosophy & Versioning Discipline

### 1.1 Why We Shifted to Agent-Native ChemDraw (`v0.5.0` Lesson)
Real-world testing revealed a decisive architectural truth: when given a blind, one-shot declarative JSON scene compiler, strong agents bypassed the scene engine completely to assemble figures via raw XML surgery, while weaker models struggled to memorize dozens of nested layout keys.

The cure implemented in `v0.5.0` (`chemsmith.workbench`) establishes our permanent foundation:
1. **Agent-Native ChemDraw (~10 Orthogonal Primitives)**: Live editable `Mol` (`stamp`, `clone`, `markush`, `clear_site`, `attach`, `set_label`, `recolor`, `dim`, `show_terminal_me`, `decorate`, `flip_h`/`flip_v`, `rotate`) + live `Canvas` (`place`, `step`, `bracket`, `arrow`, `curved_arrow`, `text`, `divider`, `align`, `distribute`, `save`).
2. **Correctness by Construction ("Make Invalid States Unrepresentable")**: Enforce 3D chair/cage geometry (`y_flip`, `lift_3d` on 4,6-acetals and bicyclics, resonance canonicalization, `VisualFrame` single truth, fixed-width invisible white locking frames `frame_width_pt`) at the primitive layer rather than stacking brittle post-hoc patches.
3. **Multiple-Choice with `"auto"` / `"custom"` First**: Give weaker models reliable protocol-level dropdowns while never boxing in strong models or non-carbohydrate chemistry domains.
4. **Zero-Context Cold-Start Quality Bar**: A figure is only considered solved when a fresh session with zero prior conversation history reproduces publication-grade output out of the box. Quality strictly outweighs template count.

### 1.2 Strict Versioning Discipline (Non-Negotiable)
- **No Premature Version Inflation**: Incremental architecture foundations and capabilities stay on **`v0.5.x`** (`v0.5.1`, `v0.5.2`, ...). Do not jump minor versions without a genuinely major leap.
- **`v1.0.0` Graduation Standard**: `v1.0.0` is strictly reserved for a polished, rock-solid, production-ready Agent-Native ChemDraw software suite that everyday chemists and AI agents can rely on directly — never an early prototype.

---

## 2. Strategic Goal: Human Visual Tweak GUI + Rationale-Annotated Learning Flywheel

Even the best first-pass AI drawing benefits from 10 seconds of human chemist micro-adjustment (e.g., nudging a label, dimming a failed target product to gray, bumping slide conditions to 17 pt, or tweaking a substituent orientation).

Historically, letting a human edit raw `.cdxml` or `.png` outputs creates a **dead end**: diffing raw anonymous XML nodes (`<n id="103" p="...">`) produces unlearnable coordinate noise, and the AI makes the exact same mistake in the next conversation.

Even worse, an edit delta **without a reason** (`font 12 pt -> 17 pt`) is fundamentally ambiguous: *Was 17 pt desired everywhere, only on 16:9 slides, or only because this single label was short?*

**Our breakthrough for `v0.5.1` onward**:
1. Let **both AI drafts and human GUI edits operate on the exact same semantic `workbench` document & operation language**.
2. Let the human optionally **annotate WHY each tweak was made** (quick category tag + plain-language rationale + scope), continuously accumulating a structured, high-signal **chemistry-drawing preference & reasoning corpus**.

---

## 3. The Three Architectural Seams to Build in `v0.5.1`

To avoid ever rewriting the engine when adding a browser or IDE side-pane GUI in `v0.5.2`, `v0.5.1` lays down **three clean, minimal, reversible seams**:

### Seam 1 — Reversible Live Canvas Project Document (`.csmith.json`)
Every `Canvas` becomes losslessly serializable and reloadable via `Canvas.to_doc()` and `Canvas.from_doc(doc)` (optional sidecar `<name>.csmith.json` emitted alongside `.cdxml` / `.cdx` / `.png`).

```json
{
  "schema_version": "0.5.1",
  "preset": "slide_16_9",
  "frame": {
    "frame_width_pt": 1056.0,
    "frame_height_pt": 594.0,
    "white_frame": true,
    "center_in_frame": false
  },
  "palette": {
    "black": "#000000",
    "gray": "#808080",
    "navy": "#004080"
  },
  "mols": {
    "m_sm": {
      "source": {"kind": "smiles", "value": "..."},
      "role_map": {"O5": "n_1", "C1": "n_2"},
      "edit_log": [
        {"op": "show_terminal_me", "include_alkene_ch2": true}
      ]
    },
    "m_prod_nd": {
      "cloned_from": "m_sm",
      "edit_log": [
        {"op": "clear_site", "site": "C1"},
        {"op": "attach", "site": "C1", "group": "-CH2-CF2H", "dir": -38},
        {"op": "dim", "color": "#808080"}
      ]
    }
  },
  "objects": [
    {"id": "h_sm", "type": "mol", "mol_id": "m_sm", "semantic_role": "reactant", "pos": [48.0, 214.0]},
    {"id": "h_prod", "type": "mol", "mol_id": "m_prod_nd", "semantic_role": "failed_product", "pos": [798.0, 214.0]},
    {"id": "arr_1", "type": "arrow", "src": "h_sm", "dst": "h_prod", "style": "solid", "label_size": 17.0},
    {"id": "fn_1", "type": "text", "semantic_role": "footnote", "size": 14.0, "text": "..."}
  ]
}
```

**Guarantees**:
- Every molecule, arrow, bracket, text block, and divider carries a **stable semantic `id`** and optional **`semantic_role`** (`reactant`, `intermediate`, `product`, `failed_product`, `catalyst`, `reaction_arrow`, `stoichiometry`, `footnote`, `citation`, `panel_header`).
- Reloading `.csmith.json` and calling `.save()` reproduces bit-for-bit identical `.cdxml`, `.cdx`, and `.png`.
- Any future visual GUI simply renders the live `VectorDoc` of `.csmith.json`, applies user clicks/drags as semantic operations on the document, and saves back to `.csmith.json` + `.cdx` / `.png`.

---

### Seam 2 — Unified Semantic Edit Journal with Human Rationale Annotation (`edit_journal.jsonl`)
Whenever a human (or an iterative refinement pass) modifies a `.csmith.json` draft, `chemsmith.workbench.journal` computes a clean semantic diff and appends structured **4-tuple records** to a local JSONL journal (default: `~/.chemsmith/corpus/edit_journal.jsonl`, strictly local and private unless explicitly exported/anonymized by the user):

```json
{
  "event_id": "evt_20261214_001",
  "timestamp": "2026-12-14T09:00:00+08:00",
  "actor": "human",
  "doc_id": "slide2_radicals",
  "context": {
    "preset": "slide_16_9",
    "target_id": "h_prod",
    "target_type": "mol",
    "semantic_role": "failed_product",
    "nearby_labels": ["N.D.", "no reasonable 19F-NMR signal"]
  },
  "delta": {
    "op": "dim",
    "field": "color",
    "before": "#000000",
    "after": "#808080"
  },
  "rationale": {
    "categories": ["visual_hierarchy", "group_house_style"],
    "note": "Failed (N.D.) target structures should always be dimmed in gray (#808080) so readers immediately distinguish failed reactions from working ones."
  },
  "scope": "local_lab_preference"
}
```

#### Structured Four-Tuple Schema
1. **`context`**: Preset (`paper` / `thesis_a4` / `slide_16_9`), target object type & semantic role, relevant chemical scaffold/motif tags, nearby labels.
2. **`delta`**: Exact minimal Workbench operation (`recolor`, `dim`, `set_style`, `move`, `align`, `attach`, `show_terminal_me`, `flip_h`, `set_text`, `resize_arrow`, etc.) with crisp `before` and `after` values.
3. **`rationale`** (First-Class Human Reasoning):
   - **`categories`** (multi-select quick tags):
     - `legibility` (projector/print readability, font sizes, spacing)
     - `visual_hierarchy` (semantic coloring, failed-structure dimming, alignment)
     - `chemical_convention` (3D chair rules, stereochemistry, explicit `Me`, IUPAC subscripts/superscripts)
     - `chemistry_fix` (correcting a wrong bond, valence, stereocenter, or reagent placement)
     - `layout_balance` (arrow length, whitespace density, column alignment)
     - `group_house_style` (research-group specific conventions)
   - **`note`**: Optional 1-sentence plain-language explanation written by the chemist.
4. **`scope`**:
   - `"this_figure_only"` — one-off artistic tweak, do not generalize.
   - `"local_lab_preference"` — applies to this user / research group; eligible for local preference distillation.
   - `"universal_chemistry_rule"` — broadly valid chemistry drawing rule; eligible for anonymized corpus export or engine improvement.

---

### Seam 3 — Two-Level Feedback & Learning Loop

#### Level 1: Immediate Zero-Training Local Preference Memory (`~/.chemsmith/packs/learned/preferences.json`)
- Bridges directly into ChemSmith's existing zero-code Custom Packs mechanism (`docs/CUSTOM_PACKS.md`).
- High-confidence recurring `local_lab_preference` records (e.g., repeated 2–3 times or explicitly pinned by the user) distill into clean, human-editable declarative rules:
  - Example rule 1: `when preset == "slide_16_9" and role == "reaction_arrow" and not is_long -> label_size = 17.0`
  - Example rule 2: `when preset == "slide_16_9" and role in ("footnote", "long_note") -> size = 14.0`
  - Example rule 3: `when semantic_role == "failed_product" -> dim("#808080")`
  - Example rule 4: `when motif == "diacetonide_furanose" -> show_terminal_me(include_alkene_ch2=True)`
- Loaded automatically on every cold-start `Canvas` / MCP `draw_workbench` session — **instant adaptation with zero training cost and 100% local privacy**.

#### Level 2: Trajectory & Reasoning Corpus for Model Learning
- Every human-refined figure automatically yields a clean, aligned trajectory:
  - `(user_intent, ai_draft_csmith_doc, annotated_edit_events[], human_approved_csmith_doc)`
- Directly supports:
  1. **In-context reflection / few-shot retrieval**: retrieve the top-K most relevant past `(delta + rationale)` entries for the current task preset and chemistry domain.
  2. **Regression benchmarking**: turn recurring `chemistry_fix` / `chemical_convention` events into automated test cases.
  3. **Future model fine-tuning (SFT / DPO / RL)**: because both `rejected` (AI draft) and `chosen` (human final) use the exact same concise ~10-op Workbench DSL paired with explicit human rationales, the resulting dataset is orders of magnitude cleaner than raw image or XML pairs.

---

## 4. Phased Implementation Roadmap (`v0.5.1` → `v1.0.0`)

| Version | Focus | Concrete Deliverables |
| :--- | :--- | :--- |
| **`v0.5.1`** | **Reversible Document & Annotated Edit Corpus Foundation** | 1. `Canvas.to_doc()` / `Canvas.from_doc()` (`.csmith.json` lossless round-trip + semantic IDs & roles).<br>2. `chemsmith.workbench.journal`: semantic diff (`diff_docs`), `EditEvent` with `rationale` (`categories` + `note`) & `scope`, JSONL append-only journal.<br>3. Local preference pack loader (`~/.chemsmith/packs/learned/preferences.json`) + `chemsmith prefs` / MCP `workbench_feedback` hooks. |
| **`v0.5.2`** | **Interactive Visual Tweak GUI (ChemDraw-Lite Studio)** | Lightweight interactive SVG/Canvas UI (standalone `chemsmith studio` browser page and/or IDE MCP App side-pane) opening `.csmith.json`: click/select/drag/align/recolor/dim/resize/edit text/flip, live `.cdx`/`.png` re-export, and a low-friction 1-click **"Why this tweak?"** rationale drawer writing directly to `edit_journal.jsonl`. |
| **`v0.5.3+`** | **Preference Distillation & Cross-Domain Hardening** | Automatic distiller turning repeated human tweaks + rationales into local preference rules; multi-domain stress tests (organometallics, catalysis, heterocycles, peptides, natural products); multi-model cold-start visual benchmarks. |
| **`v1.0.0`** | **Production Release Gate** | Only tagged once ALL hold true: (1) high zero-context cold-start quality across diverse chemistry domains, (2) rock-solid desktop ChemDraw OLE round-trip, (3) smooth visual GUI tweak + instant learning loop, (4) clean stable public API & CLI/MCP contracts, (5) verified reliability on both strong and lightweight LLMs. |

---

## 5. Privacy & Open-Source Hygiene Boundary
- All user edit journals (`~/.chemsmith/corpus/`) and distilled lab preferences (`~/.chemsmith/packs/`) live strictly **outside the repository** in the user's home directory by default.
- No proprietary molecules, experiment codes, or personal identifiers are ever written to the open-source codebase.
- Any future community corpus export MUST pass an explicit opt-in anonymization filter stripping molecule-specific identifiers while keeping only abstract `(context, delta, rationale)` chemistry-drawing rules.
