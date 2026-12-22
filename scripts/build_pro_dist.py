"""ChemSmith Optional Native Wheel Builder (Cython compiled binary wheel).

Builds a platform-specific binary `.whl` where selected core modules are compiled
into native `.pyd` (Windows) / `.so` (Linux/macOS) extensions for faster startup
(project source code remains 100% open-source under MIT License).

Usage:
    python scripts/build_pro_dist.py --dry-run [--json]
    python scripts/build_pro_dist.py --build [--out-dir dist_pro]
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_ROOT = REPO_ROOT / "src" / "chemsmith"

# Core proprietary engine modules compiled into native binary extensions in Pro distributions.
PRO_COMPILED_MODULES: Tuple[str, ...] = (
    "workbench/kernel.py",
    "workbench/packs_3d.py",
    "workbench/diagrams.py",
    "workbench/canvas.py",
    "workbench/mol.py",
    "workbench/journal.py",
    "workbench/prefs.py",
    "live.py",
    "studio.py",
    "desktop_ipc.py",
    "desktop_app.py",
    "shell_hub.py",
    "invariants.py",
    "visual_diff.py",
    "container_bridge.py",
    "book.py",
    "surgical.py",
    "physics_layout.py",
    "copresence.py",
    "publishing.py",
    "core_dispatch.py",
    "chemdraw_tools.py",
    "chem_intel.py",
    "chem_name.py",
    "top_journal_primitives.py",
    "advanced_chem.py",
    "snap_align.py",
    "reaction_workflow.py",
    "chem_polish.py",
    "periodic_table.py",
    "materials_motifs.py",
    "discover.py",
    "structure_fusion.py",
    "mass_and_isotope.py",
    "synthesis_scheme.py",
    "stereo_projections.py",
    "chem3d_bridge.py",
    "labware_and_tlc.py",
    "conformation_and_mech.py",
    "catalytic_and_pericyclic.py",
    "reaction_audit.py",
    "query_and_polymer.py",
    "electrochem_and_thermo.py",
    "crystal_and_pdb.py",
    "spectra_and_chrom.py",
    "medchem_bio.py",
    "chem_grounding.py",
    "team_pack.py",
    "eln_bridge.py",
    "cdx_stress_and_batch.py",
    "pages_and_layers.py",
    "image_matte.py",
    "ui_workbench.py",
    "chem_orient.py",
    "canvas_sense.py",
    "canvas_relations.py",
    "object_freedom.py",
    "stylesheets.py",
    "assistant_hub.py",
    "vision_import.py",
    "clipboard.py",
    "io/normalizer.py",
)

# Lightweight entry-point shims intentionally kept as thin Python loaders for CLI/MCP packaging.
KEEP_THIN_LOADERS: Tuple[str, ...] = (
    "__init__.py",
    "__main__.py",
    "cli.py",
    "mcp_server.py",
)


def _check_toolchain() -> Dict[str, Any]:
    tools: Dict[str, Any] = {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "arch": platform.machine(),
    }
    for mod in ("Cython", "setuptools", "wheel"):
        try:
            m = __import__(mod)
            tools[mod.lower()] = {"available": True, "version": getattr(m, "__version__", "unknown")}
        except Exception as exc:
            tools[mod.lower()] = {"available": False, "error": str(exc)}
    # Check C compiler presence heuristically
    if os.name == "nt":
        cl_path = shutil.which("cl")
        vswhere = Path(r"C:\Program Files (x86)\Microsoft Visual Studio\Installer\vswhere.exe")
        tools["c_compiler"] = {
            "available": bool(cl_path or vswhere.is_file()),
            "detail": cl_path or (str(vswhere) if vswhere.is_file() else "Install Microsoft C++ Build Tools (MSVC)"),
        }
    else:
        cc = shutil.which("gcc") or shutil.which("clang") or shutil.which("cc")
        tools["c_compiler"] = {"available": bool(cc), "detail": cc or "Install gcc or clang"}
    return tools


def audit_manifest() -> Dict[str, Any]:
    """Verify every target Pro module exists and inspect build toolchain readiness."""
    present: List[str] = []
    missing: List[str] = []
    total_bytes = 0
    for rel in PRO_COMPILED_MODULES:
        p = SRC_ROOT / rel
        if p.is_file():
            present.append(rel)
            total_bytes += p.stat().st_size
        else:
            missing.append(rel)

    all_py = sorted(p.relative_to(SRC_ROOT).as_posix() for p in SRC_ROOT.rglob("*.py"))
    all_bytes = sum((SRC_ROOT / rel).stat().st_size for rel in all_py)
    toolchain = _check_toolchain()
    ready_to_build = (
        not missing
        and bool(toolchain["cython"]["available"])
        and bool(toolchain["setuptools"]["available"])
        and bool(toolchain["wheel"]["available"])
        and bool(toolchain["c_compiler"]["available"])
    )
    return {
        "ok": len(missing) == 0,
        "ready_to_build": ready_to_build,
        "repo_root": str(REPO_ROOT),
        "compiled_module_count": len(present),
        "compiled_modules": present,
        "missing_modules": missing,
        "thin_loaders": list(KEEP_THIN_LOADERS),
        "compiled_source_bytes": total_bytes,
        "total_source_bytes": all_bytes,
        "compiled_share_pct": round(100.0 * total_bytes / max(1, all_bytes), 1),
        "toolchain": toolchain,
    }


def _generate_pro_setup_py(compiled_rel_paths: List[str]) -> str:
    ext_lines = []
    for rel in compiled_rel_paths:
        mod_name = "chemsmith." + rel[:-3].replace("/", ".")
        src_rel = "src/chemsmith/" + rel
        ext_lines.append(f'    Extension("{mod_name}", ["{src_rel}"]),')
    exts_block = "\n".join(ext_lines)
    return f'''from setuptools import Extension, setup
from Cython.Build import cythonize

extensions = [
{exts_block}
]

setup(
    ext_modules=cythonize(
        extensions,
        compiler_directives={{"language_level": "3", "boundscheck": False}},
        nthreads=0,
    ),
)
'''


def verify_wheel_has_no_leaked_sources(wheel_path: Path, compiled_rel_paths: List[str]) -> Dict[str, Any]:
    """Inspect a built `.whl` and confirm zero `.py`/`.c` source leaks for compiled Pro modules."""
    compiled_py_entries = {f"chemsmith/{rel}" for rel in compiled_rel_paths}
    compiled_c_entries = {f"chemsmith/{rel[:-3]}.c" for rel in compiled_rel_paths}
    leaked_py: List[str] = []
    leaked_c: List[str] = []
    binaries: List[str] = []
    with zipfile.ZipFile(wheel_path, "r") as zf:
        for name in zf.namelist():
            norm = name.replace("\\", "/")
            if norm in compiled_py_entries:
                leaked_py.append(norm)
            if norm in compiled_c_entries:
                leaked_c.append(norm)
            if norm.endswith((".pyd", ".so")):
                binaries.append(norm)
    return {
        "ok": len(leaked_py) == 0 and len(leaked_c) == 0 and len(binaries) >= len(compiled_rel_paths),
        "wheel": str(wheel_path),
        "binary_count": len(binaries),
        "leaked_py": leaked_py,
        "leaked_c": leaked_c,
    }


def build_pro_wheel(out_dir: Path) -> Dict[str, Any]:
    """Compile Pro modules inside an isolated staging dir and emit a source-stripped binary wheel."""
    info = audit_manifest()
    if not info["ok"]:
        raise FileNotFoundError(f"Missing Pro modules: {info['missing_modules']}")
    if not info["ready_to_build"]:
        tc = info["toolchain"]
        missing_tools = [
            k for k in ("cython", "setuptools", "wheel", "c_compiler") if not tc.get(k, {}).get("available")
        ]
        raise RuntimeError(
            f"Build toolchain incomplete ({', '.join(missing_tools)}). "
            "Install via `pip install cython setuptools wheel` and ensure a C compiler (MSVC/gcc/clang) is installed."
        )

    out_dir = out_dir.expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    compiled_list = list(info["compiled_modules"])

    with tempfile.TemporaryDirectory(prefix="chemsmith_pro_build_") as td:
        stage = Path(td) / "pkg"
        shutil.copytree(
            REPO_ROOT / "src",
            stage / "src",
            ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo", "*.c", "*.pyd", "*.so"),
        )
        for fname in ("pyproject.toml", "README.md", "LICENSE"):
            src_f = REPO_ROOT / fname
            if src_f.is_file():
                shutil.copy2(src_f, stage / fname)

        (stage / "setup.py").write_text(_generate_pro_setup_py(compiled_list), encoding="utf-8")

        # 1. Compile Cython extensions in-place inside staging directory
        subprocess.run(
            [sys.executable, "setup.py", "build_ext", "--inplace"],
            cwd=str(stage),
            check=True,
        )

        # 2. Strip compiled `.py` and `.c` sources from staged package tree
        for rel in compiled_list:
            py_f = stage / "src" / "chemsmith" / rel
            c_f = py_f.with_suffix(".c")
            if py_f.is_file():
                py_f.unlink()
            if c_f.is_file():
                c_f.unlink()

        # 3. Package stripped binary wheel (no purelib fallback)
        subprocess.run(
            [sys.executable, "setup.py", "bdist_wheel", "--dist-dir", str(out_dir)],
            cwd=str(stage),
            check=True,
        )

    wheels = sorted(out_dir.glob("*.whl"), key=lambda p: p.stat().st_mtime, reverse=True)
    if not wheels:
        raise RuntimeError(f"Wheel build finished but no .whl found in {out_dir}")
    audit = verify_wheel_has_no_leaked_sources(wheels[0], compiled_list)
    return {"ok": audit["ok"], "wheel_audit": audit, "manifest": info}


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Build ChemSmith Pro binary-compiled wheel distribution")
    grp = parser.add_mutually_exclusive_group(required=True)
    grp.add_argument("--dry-run", action="store_true", help="Audit module manifest and toolchain readiness without building")
    grp.add_argument("--build", action="store_true", help="Compile Pro modules via Cython and emit source-stripped .whl")
    parser.add_argument("--out-dir", default=str(REPO_ROOT / "dist_pro"), help="Output directory for built .whl")
    parser.add_argument("--json", action="store_true", help="Print JSON output")
    args = parser.parse_args(argv)

    if args.dry_run:
        res = audit_manifest()
        if args.json:
            print(json.dumps(res, ensure_ascii=False, indent=2))
        else:
            print(f"[DRY-RUN] Pro compiled modules: {res['compiled_module_count']} ({res['compiled_share_pct']}% of source bytes)")
            print(f"  Ready to compile now: {res['ready_to_build']}")
            for mod in res["compiled_modules"]:
                print(f"  - src/chemsmith/{mod}")
            tc = res["toolchain"]
            print(
                "  Toolchain: "
                + ", ".join(
                    f"{k}={'OK' if tc[k]['available'] else 'MISSING'}"
                    for k in ("cython", "setuptools", "wheel", "c_compiler")
                )
            )
        return 0 if res["ok"] else 1

    try:
        res = build_pro_wheel(Path(args.out_dir))
    except Exception as exc:
        err = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
        print(json.dumps(err, ensure_ascii=False, indent=2))
        return 1
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0 if res["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
