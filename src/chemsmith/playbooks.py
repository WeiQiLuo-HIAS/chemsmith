"""Structured literature figure design playbooks for publication chemistry graphics."""

from __future__ import annotations

from copy import deepcopy
from typing import Any, Dict, Tuple


PLAYBOOK_GENRES: Tuple[str, ...] = (
    "mechanism",
    "control_experiments",
    "condition_screening",
    "substrate_scope",
    "lab_notebook",
)


PLAYBOOKS: Dict[str, Dict[str, Any]] = {
    "mechanism": {
        "genre": "mechanism",
        "title": "Mechanistic Pathway & Catalytic Cycle (JACS / Angew. Chem. / Nat. Chem.)",
        "when_to_use": "Catalytic cycles, multi-step radical/ionic mechanisms, or competing off-cycle pathways.",
        "framing_questions": [
            {
                "id": "narrative_tension",
                "topic": "Chemical Narrative & Key Selectivity",
                "question": "What is the central mechanistic step or selectivity tension (e.g., 1,2-migration vs direct trapping, SET vs RLT, or competing off-cycle elimination)?",
            },
            {
                "id": "abstraction_and_ts",
                "topic": "Spectator Abstraction & Core Alignment",
                "question": "Which spectator substituents should be abstracted (`RO`, `PG`, `R`, `Ts`) with locked common-core orientation (`align_common_core`), and do we need an explicit `[TS]‡` or dimmed competing off-cycle branch?",
            },
            {
                "id": "cycle_io",
                "topic": "Catalyst Box & Cycle Entries/Exits",
                "question": "What catalyst species sits in the isolated box (e.g., `Fe(III)–N3`, `Photocat.`), and which substrates/products enter or exit tangentially?",
            },
        ],
        "visual_discipline": [
            "Keep structures and arrows in restrained black (`fg`) by default; add accents only where chemistry requires emphasis.",
            "Render competing or disfavored off-cycle pathways as dashed `muted_gray` side branches (or `no_go` arrows).",
            "Use plain concentric arcs (`arc_arrow` or `cycle` with generous radius and no filled backdrops) as the default mechanism layout.",
            "Format subscripts cleanly (`N_{3}`, `R_{f}`) and keep catalyst labels uncluttered.",
            "Lock shared cyclic cores across intermediates via `scene.align_common_core: true`.",
        ],
        "recommended_scenes": ["catalytic_cycle", "reaction", "divergent"],
        "recipe_skeleton": {
            "output": "mechanism_cycle.cdxml",
            "style_pack": "standard_acs",
            "items": [
                {"smiles": "C=CC1(Cl)CCN(S(=O)(=O)c2ccc(C)cc2)CC1"},
                {"smiles": "[N-]=[N+]=NC[CH]C1(Cl)CCN(S(=O)(=O)c2ccc(C)cc2)CC1"},
                {"smiles": "[N-]=[N+]=NCC(Cl)[C]1CCN(S(=O)(=O)c2ccc(C)cc2)CC1"},
                {"smiles": "[N-]=[N+]=NCC(Cl)C1(N=[N+]=[N-])CCN(S(=O)(=O)c2ccc(C)cc2)CC1"},
            ],
            "scene": {
                "kind": "catalytic_cycle",
                "align_common_core": True,
                "cycle_nodes": [
                    {
                        "text": "Cat.",
                        "color": "fg",
                    },
                    1,
                    2,
                ],
                "angles_deg": [-90.0, 28.0, 152.0],
                "titles": ["Substrate", "2° Radical Int.", "3° Radical Int.", "Product"],
                "steps": [
                    {
                        "label": "Activation\n•N_{3} addn.",
                        "in_mol": 0,
                        "in_label": "Substrate",
                        "in_color": "fg",
                        "color": "section_navy",
                    },
                    {
                        "label": "1,2-Shift\n[TS]‡",
                        "color": "section_navy",
                    },
                    {
                        "label": "Reductive trap",
                        "out_mol": 3,
                        "out_label": "Product",
                        "out_color": "fg",
                        "color": "fg",
                    },
                ],
                "side_branches": [
                    {
                        "from_mol": 1,
                        "direction_deg": 20.0,
                        "dist_bl": 2.6,
                        "color": "muted_gray",
                        "style": "dashed",
                        "label": "Competing off-cycle\n(suppressed)",
                    }
                ],
                "per_molecule_intents": [
                    {"highlights": [{"atoms": ["a4"], "style": "halo", "color": "highlight_peach", "radius_bl": 0.38}]},
                    {"highlights": [{"atoms": ["a7"], "style": "halo", "color": "highlight_peach", "radius_bl": 0.38}]},
                    {"highlights": [{"atoms": ["a6"], "style": "halo", "color": "highlight_peach", "radius_bl": 0.38}]},
                    {"highlights": [{"atoms": ["a6"], "style": "halo", "color": "highlight_peach", "radius_bl": 0.38}]},
                ],
                "center_label": "Catalytic Cycle",
            },
        },
    },
    "control_experiments": {
        "genre": "control_experiments",
        "title": "Mechanistic Control Experiments & Evidence Stack (JACS / Nat. Chem.)",
        "when_to_use": "Radical trapping, crossover controls, stereochemical probes, or radical-clock evidence figures.",
        "framing_questions": [
            {
                "id": "evidence_modules",
                "topic": "Evidence Modules to Stack",
                "question": "Which mechanistic probes do you have: (a) Radical trapping (`TEMPO` / `BHT` adduct + `detected by HRMS`, product `0% / N.D.`), (b) Intramolecular vs intermolecular crossover (`2 normal products` + `2 crossover products 0%`), or (c) Stereochemical convergence / radical-clock ring opening?",
            },
            {
                "id": "conclusion_takeaway",
                "topic": "Bottom Implication Banner",
                "question": "What 1–2 line takeaway should sit inside the bottom `Implication:` summary banner tying the controls together?",
            },
        ],
        "visual_discipline": [
            "Stack each evidence experiment cleanly in an equal-width vertical `composite` (`layout: 'col'`, `equal_width: true`) with subtle `frame_slate` borders.",
            "Draw trapped adducts explicitly (e.g., `TEMPO` adduct) with `detected by HRMS` and `0% / N.D.` for the suppressed standard product.",
            "Show crossover controls side-by-side (`2 normal products` vs `2 crossover products 0%`) or with `no_go` crossed arrows.",
            "Close with a clean `Implication:` `text_card` panel (`bg_color: 'card_bg_soft'`) summarizing the mechanistic conclusion.",
        ],
        "recommended_scenes": ["composite", "reaction", "text_card"],
        "recipe_skeleton": {
            "output": "control_experiments.cdxml",
            "style_pack": "standard_acs",
            "items": [
                {"smiles": "C=Cc1ccccc1"},
                {"smiles": "CC(ON1CCCC(C)(C)CC1(C)C)c1ccccc1"},
                {"smiles": "C=Cc1ccc(C)cc1"},
                {"smiles": "NCCc1ccc(C)cc1"},
            ],
            "scene": {
                "kind": "composite",
                "layout": "col",
                "equal_width": True,
                "gap_bl": 1.4,
                "children": [
                    {
                        "mol_indices": [0, 1],
                        "card": {"style": "plain", "color": "frame_slate", "header": "(a) Radical Trapping (TEMPO)"},
                        "scene": {
                            "kind": "reaction",
                            "arrows": [
                                {
                                    "reagent": "Std. cond., TEMPO (2.0 equiv)",
                                    "condition": "product: 0% (N.D.)",
                                    "length_bl": 4.4,
                                }
                            ],
                            "titles": ["Model Substrate", "TEMPO Adduct"],
                            "subtitles": ["", "detected by HRMS"],
                        },
                    },
                    {
                        "mol_indices": [2, 3],
                        "card": {
                            "style": "plain",
                            "color": "frame_slate",
                            "header": "(b) Crossover Control (Intramolecular vs Intermolecular)",
                        },
                        "scene": {
                            "kind": "reaction",
                            "arrows": [
                                {
                                    "reagent": "1:1 substrate mixture",
                                    "condition": "crossover products: 0%",
                                    "style": "no_go",
                                    "length_bl": 4.2,
                                }
                            ],
                            "titles": ["Mixed Substrates", "Crossover Product"],
                            "subtitles": ["", "N.D. (intramolecular)"],
                        },
                    },
                    {
                        "scene": {
                            "kind": "text_card",
                            "title": "Implication:",
                            "bg_color": "card_bg_soft",
                            "border_color": "frame_slate",
                            "lines": [
                                "• Radical trapping confirms carbon-centered radical intermediate (HRMS).",
                                "• Zero crossover supports an intramolecular cage/bridged migration pathway.",
                            ],
                        }
                    },
                ],
            },
        },
    },
    "condition_screening": {
        "genre": "condition_screening",
        "title": "Reaction Optimization & Control Screening Table (JACS / Angew. Style)",
        "when_to_use": "Standard-condition deviation tables, ligand/catalyst screening tables, or slide optimization strips.",
        "framing_questions": [
            {
                "id": "table_format",
                "topic": "Table Format Choice",
                "question": "Which layout fits best: (a) JACS 3-column `'Deviation from standard conditions'` table (`Entry | Deviation from standard conditions | Yield (%)`, Row 1 `none`) below the model reaction, (b) Multi-column catalyst/ligand table with numbered ligand structures above, or (c) Presentation horizontal optimization strip?",
            },
            {
                "id": "model_reaction_and_rows",
                "topic": "Model Reaction & Key Controls",
                "question": "What are the model substrate/product, standard conditions above/below the arrow, and the 4–8 key entries (including optimal row and negative controls like `without catalyst`, `dark`, or `air`)?",
            },
        ],
        "visual_discipline": [
            "Place the model reaction cleanly above the screening table (`kind: 'condition_optimization'`).",
            "For JACS sensitivity/control tables, keep Row 1 as `none` with the optimal yield and highlight that row softly (`soft_red_bg` + `optimal_red`).",
            "Keep column headers crisp and format chemical subscripts/superscripts (`Fe(OTf)_{2}`, `hν`, `Yield^{a}`).",
        ],
        "recommended_scenes": ["condition_optimization", "composite"],
        "recipe_skeleton": {
            "output": "condition_screening.cdxml",
            "style_pack": "standard_acs",
            "items": [
                {"smiles": "C=Cc1ccccc1"},
                {"smiles": "[N-]=[N+]=NCC(N=[N+]=[N-])c1ccccc1"},
            ],
            "scene": {
                "kind": "condition_optimization",
                "arrows": [
                    {
                        "reagent": "Fe(OTf)_{2} (5 mol%), TMSN_{3}",
                        "condition": "hν (390 nm), MeCN, rt",
                        "length_bl": 4.2,
                    }
                ],
                "titles": ["Model Substrate", "Standard Product"],
                "subtitles": ["", "94% yield"],
                "optimization_table": {
                    "title": "Deviation from standard conditions",
                    "columns": ["Entry", "Deviation from standard conditions", "Yield (%)"],
                    "rows": [
                        ["1", "none", "94"],
                        ["2", "without Fe(OTf)_{2}", "0"],
                        ["3", "no light (dark, 25 °C)", "N.D."],
                        ["4", "air instead of N_{2}", "38"],
                    ],
                    "highlight_rows": [0],
                    "highlight_color": "soft_red_bg",
                    "best_color": "optimal_red",
                },
            },
        },
    },
    "substrate_scope": {
        "genre": "substrate_scope",
        "title": "Publication Substrate Scope Grid & Three-Line Table",
        "when_to_use": "Substrate scope figures with electronic/steric series, late-stage drug modifications, or limitation examples.",
        "framing_questions": [
            {
                "id": "grouping_and_sections",
                "topic": "Section Grouping & Limitations",
                "question": "How should substrates be grouped across horizontal dividers (e.g., `Aryl & Heteroaryl`, `Late-Stage Functionalization (from <Drug>)`, `Limitations (N.D.)`)?",
            },
            {
                "id": "condensation_and_legend",
                "topic": "Repeating Fragment Abstraction & R-Series",
                "question": "Should a large repeating fragment (sugar or drug core) be replaced with a shaded sphere legend (`●` / `balls`), and can close electronic/steric analogs be condensed into stacked `R = ...` caption lines?",
            },
            {
                "id": "spot_highlight",
                "topic": "Newly Installed Bond / Moiety Accent",
                "question": "Which newly installed atom/bond or migrated stereocenter should carry the single spot highlight (`highlight_peach`) across the scope?",
            },
        ],
        "visual_discipline": [
            "Open with a clear generic reaction banner (`top_banner` or `slide_header`) and shared conditions footnote.",
            "Condense large repeating moieties via `balls` (`legend_box: true`, `legend_symbol: '='`) or stacked `R = ...` text captions.",
            "Separate substrate classes cleanly with `three_line_scope` group headers (`Aryl & Heteroaryl`, `Late-Stage Functionalization`, `Limitations (N.D.)`).",
            "Keep structures black (`fg`) and apply a single `highlight_peach` spot halo on the newly formed or migrated site.",
        ],
        "recommended_scenes": ["three_line_scope", "scope_grid", "composite"],
        "recipe_skeleton": {
            "output": "substrate_scope.cdxml",
            "style_pack": "standard_acs",
            "items": [
                {"smiles": "Clc1ccc(C(Cl)CN=[N+]=[N-])cc1"},
                {"smiles": "COc1ccc(C(Cl)CN=[N+]=[N-])cc1"},
                {"smiles": "CC(=O)Oc1ccc(C(Cl)CN=[N+]=[N-])cc1"},
                {"smiles": "c1ccc2c(c1)ccn2C(Cl)CN=[N+]=[N-]"},
            ],
            "scene": {
                "kind": "three_line_scope",
                "groups": [
                    {"title": "Aryl & Heteroaryl", "items": [0, 1], "per_row": 2},
                    {"title": "Late-Stage Functionalization", "items": [2], "per_row": 1},
                    {"title": "Limitations (N.D.)", "items": [3], "per_row": 1},
                ],
                "titles": ["1a (R = Cl): 89%", "1b (R = OMe): 84%", "1c (from Drug): 76%", "1d (N-vinyl): N.D."],
                "per_molecule_intents": [
                    {"highlights": [{"atoms": ["a6"], "style": "halo", "color": "highlight_peach", "radius_bl": 0.36}]},
                    {"highlights": [{"atoms": ["a7"], "style": "halo", "color": "highlight_peach", "radius_bl": 0.36}]},
                    {},
                    {},
                ],
                "footnote": "Standard conditions: 0.2 mmol scale; spot highlight marks migrated Cl center.",
            },
        },
    },
    "lab_notebook": {
        "genre": "lab_notebook",
        "title": "Lab-Notebook Photo-to-Archive Workflow (Dual-Channel Stoichiometry + CDXML Record)",
        "when_to_use": (
            "Digitizing handwritten lab notebook pages, whiteboard schemes, or bench notes into verified "
            "stoichiometry tables, thesis_clean reaction schemes, and structured experimental archive folders."
        ),
        "channels": {
            "channel_a_mobile_dsh": (
                "Mobile ShellMind -> dsh-exoskeleton /preview mobile.artifact -> worker.chem -> "
                "chem_stoich + chem_draw(style_pack='thesis_clean') + chem_verify -> wb_chem_notebook_archive."
            ),
            "channel_b_standalone_desktop": (
                "Standalone Desktop AI (DSH/Cursor): drag notebook photos into chat -> parse reaction & amounts -> "
                "call chem_stoich + chem_draw(style_pack='thesis_clean', emit_cdx=bool(CHEMSMITH_CDX_CMD)) -> "
                "write lab_notebook/<YYYY-MM-DD>_<EXP_ID>/ containing <EXP_ID>.cdxml (plus optional .cdx), "
                ".png, .svg, stoichiometry.json, and record.md."
            ),
        },
        "extensibility": {
            "layout_reference_slot": None,
            "notes": (
                "Reserved extension slot for user-supplied full-page notebook layout references "
                "or custom lab pack headers without altering core archive structure."
            ),
        },
        "framing_questions": [
            {
                "id": "notebook_reaction_and_scale",
                "topic": "Parsed Reaction, Limiting Reagent & Scale",
                "question": "What are the SMILES/names/roles (`limiting`, `reactant`, `reagent`, `catalyst`, `solvent`, `product`), limiting scale (mmol or mg), densities/molarities, and isolated actual product mass?",
            },
            {
                "id": "archive_metadata",
                "topic": "Experiment ID, Date & Notes",
                "question": "What `<YYYY-MM-DD>` date and `<EXP_ID>` slug (e.g., `EXP-2026-041`), purification notes, and characterization reminders (NMR/HRMS/TLC) should go into `lab_notebook/<YYYY-MM-DD>_<EXP_ID>/record.md`?",
            },
        ],
        "visual_discipline": [
            "Never estimate MW, mmol, or yield by hand: always run `chem_stoich` first and embed its deterministic values.",
            "Render the reaction scheme with `style_pack: 'thesis_clean'` (Arial/Helvetica, clean arrow labels, product yield subtitle).",
            "Archive all artifacts together under `lab_notebook/<YYYY-MM-DD>_<EXP_ID>/` (`.cdxml`, optional `.cdx` when `CHEMSMITH_CDX_CMD` is set, `.png`, `.svg`, `stoichiometry.json`, `record.md`).",
            "On DSH workbench sessions, call `wb_chem_notebook_archive` to persist files and mount the `/preview` card.",
        ],
        "recommended_scenes": ["reaction", "condition_optimization", "composite"],
        "recipe_skeleton": {
            "output": "lab_notebook/2026-12-11_EXP-001/EXP-001.cdxml",
            "style_pack": "thesis_clean",
            "items": [
                {"smiles": "Brc1ccccc1", "title": "**1a** (1.0 equiv)"},
                {"smiles": "C=Cc1ccccc1", "title": "**1b** (1.5 equiv)"},
                {"smiles": "c1ccc(/C=C/c2ccccc2)cc1", "title": "**2a**", "yield": "85%"},
            ],
            "scene": {
                "kind": "reaction",
                "connectors": [
                    {"kind": "plus"},
                    {
                        "kind": "arrow",
                        "reagent": "Pd(OAc)_{2} (5 mol%), PPh_{3} (10 mol%), K_{2}CO_{3}",
                        "condition": "DMF (0.5 M), 110 °C, 12 h",
                        "length_bl": 4.4,
                    },
                ],
            },
        },
    },
}


def get_playbooks(genre: str = "all") -> Dict[str, Any]:
    """Return all literature figure design playbooks or a single requested genre."""
    norm = str(genre or "all").strip().lower()
    if norm == "all":
        return deepcopy(PLAYBOOKS)
    if norm not in PLAYBOOKS:
        raise ValueError(
            f"Unknown playbook genre {genre!r}. Allowed genres: all, {', '.join(PLAYBOOK_GENRES)}"
        )
    return {norm: deepcopy(PLAYBOOKS[norm])}
