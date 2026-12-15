"""Regression guards for v0.5.11 progressive disclosure, SSOT Workbench ops, and zero-ritual verification."""

from __future__ import annotations

import ast
import re
import tempfile
import unittest
from pathlib import Path

from chemsmith.mcp_server import _MCP_WORKBENCH_OP_ENUM, dispatch_tool
from chemsmith.workbench.ops import WORKBENCH_OP_GROUPS, WORKBENCH_OPS

ROOT = Path(__file__).resolve().parents[1]


class TestV0511ProgressiveDisclosureAndSSOT(unittest.TestCase):
    def test_workbench_ops_single_source_of_truth_with_mcp_and_impl(self) -> None:
        """WORKBENCH_OPS, WORKBENCH_OP_GROUPS, ops.py dispatch, and MCP enum stay 100% aligned."""
        self.assertEqual(list(WORKBENCH_OPS), list(_MCP_WORKBENCH_OP_ENUM))
        self.assertEqual(len(WORKBENCH_OPS), len(set(WORKBENCH_OPS)), "Duplicate op name in WORKBENCH_OPS")

        grouped = [op for grp in WORKBENCH_OP_GROUPS.values() for op in grp]
        self.assertEqual(grouped, list(WORKBENCH_OPS))

        # Parse ops.py AST to verify every dispatched `op == "..."` / `op in (...)` is registered.
        ops_src = (ROOT / "src" / "chemsmith" / "workbench" / "ops.py").read_text(encoding="utf-8")
        tree = ast.parse(ops_src)
        dispatched: set[str] = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Compare) and isinstance(node.left, ast.Name) and node.left.id == "op":
                if len(node.ops) == 1 and len(node.comparators) == 1:
                    comp = node.comparators[0]
                    if isinstance(node.ops[0], ast.Eq) and isinstance(comp, ast.Constant) and isinstance(comp.value, str):
                        dispatched.add(comp.value)
                    elif isinstance(node.ops[0], ast.In) and isinstance(comp, (ast.Tuple, ast.List, ast.Set)):
                        for elt in comp.elts:
                            if isinstance(elt, ast.Constant) and isinstance(elt.value, str):
                                dispatched.add(elt.value)

        self.assertEqual(
            set(WORKBENCH_OPS),
            dispatched,
            f"WORKBENCH_OPS drift vs ops.py dispatch: extra={set(WORKBENCH_OPS) - dispatched}, missing={dispatched - set(WORKBENCH_OPS)}",
        )
        for required_op in ("set_bond", "arc_arrow", "branch_at", "protect_oh", "truncate", "box", "sphere", "fragment_badge"):
            self.assertIn(required_op, _MCP_WORKBENCH_OP_ENUM)

    def test_chem_catalog_workbench_section_and_executable_starter(self) -> None:
        """chem_catalog(section='workbench') exposes complete ops/primitives and an executable minimal_ops_example."""
        res = dispatch_tool("chem_catalog", {"section": "workbench"})
        self.assertTrue(res.get("ok"), res)
        wb = res.get("workbench") or {}
        self.assertEqual(wb.get("ops"), list(WORKBENCH_OPS))
        self.assertIn("Mol", wb.get("python_primitives") or {})
        self.assertIn("Canvas", wb.get("python_primitives") or {})
        self.assertIn("thesis_a4", wb.get("presets") or {})

        example = wb.get("minimal_ops_example")
        self.assertIsInstance(example, dict)
        with tempfile.TemporaryDirectory() as tmp:
            out_cdxml = Path(tmp) / "wb_catalog_starter.cdxml"
            draw_res = dispatch_tool(
                "draw_workbench",
                {
                    "spec": example,
                    "out_cdxml": str(out_cdxml),
                    "emit_cdx": True,
                    "emit_png": True,
                },
            )
            self.assertTrue(draw_res.get("ok"), draw_res)
            self.assertTrue(out_cdxml.is_file())
            self.assertTrue(out_cdxml.with_suffix(".cdx").is_file())
            self.assertTrue(out_cdxml.with_suffix(".png").is_file())

    def test_skill_md_python_example_executes_cleanly(self) -> None:
        """The minimal Python Canvas+Mol snippet in SKILL.md runs as-is and passes built-in Gate 2."""
        skill_text = (ROOT / "SKILL.md").read_text(encoding="utf-8")
        match = re.search(r"```python\s*\n(.*?)\n```", skill_text, re.S)
        self.assertIsNotNone(match, "Expected a runnable ```python``` example block in SKILL.md")
        code = match.group(1)

        with tempfile.TemporaryDirectory() as tmp:
            out_path = str(Path(tmp) / "reaction.cdxml").replace("\\", "/")
            run_code = code.replace('"reaction.cdxml"', f'"{out_path}"')
            ns: dict = {}
            exec(compile(run_code, "SKILL.md", "exec"), ns, ns)
            res = ns.get("res")
            self.assertIsInstance(res, dict)
            self.assertTrue(res.get("ok"), res)
            self.assertTrue(Path(out_path).is_file())
            self.assertTrue(Path(out_path).with_suffix(".png").is_file())

    def test_anti_bypass_and_exoskeleton_boundaries(self) -> None:
        """Anti-bypass scopes strictly to chemistry drawings and avoids redundant post-draw chem_verify."""
        rule_txt = (ROOT / "dsh-bundle" / "rules" / "chemsmith-anti-bypass.md").read_text(encoding="utf-8")
        self.assertIn("data visualizations", rule_txt.lower())
        self.assertIn("without calling `chem_verify` again", rule_txt)
        self.assertIn("Canvas", rule_txt)

        exo_txt = (ROOT / "dsh-bundle" / "chemsmith-exoskeleton.mjs").read_text(encoding="utf-8")
        self.assertNotIn("调用 chem_verify 与 wb_chem_verify", exo_txt)
        self.assertIn("draw_workbench", exo_txt)
        self.assertIn("无需重复调 chem_verify", exo_txt)


if __name__ == "__main__":
    unittest.main(verbosity=2)
