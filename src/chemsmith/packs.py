"""Local asset pack loader for styles and abbreviations.

Public built-in assets live under `chemsmith/assets/standard/`.
Optional user/lab packs may live under `~/.chemsmith/packs/<pack_name>/`
or directories specified via the `CHEMSMITH_PACKS_DIR` environment variable.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional


STANDARD_ASSETS_DIR = Path(__file__).resolve().parent / "assets" / "standard"


@dataclass
class PackBundle:
    """Merged runtime styles and abbreviation definitions."""

    styles: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    abbreviations: List[Dict[str, Any]] = field(default_factory=list)
    loaded_packs: List[str] = field(default_factory=list)


def _read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _default_pack_roots(
    extra_dirs: Optional[List[Path]] = None,
    include_user_packs: bool = True,
) -> List[Path]:
    roots: List[Path] = []
    if include_user_packs:
        env_dir = os.environ.get("CHEMSMITH_PACKS_DIR", "").strip()
        if env_dir:
            for seg in env_dir.split(os.pathsep):
                if seg.strip():
                    roots.append(Path(seg.strip()).expanduser())
        env_home = os.environ.get("CHEMSMITH_HOME", "").strip()
        if env_home:
            roots.append(Path(env_home).expanduser() / "packs")
        else:
            home_packs = Path.home() / ".chemsmith" / "packs"
            roots.append(home_packs)
    if extra_dirs:
        roots.extend(Path(p).expanduser() for p in extra_dirs)
    return roots


def load_packs(
    extra_dirs: Optional[List[Path]] = None,
    include_user_packs: bool = True,
) -> PackBundle:
    """Load standard open-source assets plus optional local extension packs."""
    bundle = PackBundle()

    std_styles_path = STANDARD_ASSETS_DIR / "styles.json"
    if std_styles_path.is_file():
        bundle.styles.update(_read_json(std_styles_path))

    std_abbr_path = STANDARD_ASSETS_DIR / "abbreviations.json"
    abbr_by_label: Dict[str, Dict[str, Any]] = {}
    if std_abbr_path.is_file():
        for item in _read_json(std_abbr_path):
            abbr_by_label[item["label"]] = dict(item)

    bundle.loaded_packs.append("standard")

    for root in _default_pack_roots(extra_dirs, include_user_packs=include_user_packs):
        if not root.is_dir():
            continue
        for pack_dir in sorted(root.iterdir()):
            if not pack_dir.is_dir():
                continue
            manifest_path = pack_dir / "pack.json"
            if not manifest_path.is_file():
                continue
            manifest = _read_json(manifest_path)
            pack_name = manifest.get("name", pack_dir.name)
            if not manifest.get("enabled", True):
                continue

            styles_dir = pack_dir / "styles"
            if styles_dir.is_dir():
                for sf in sorted(styles_dir.glob("*.json")):
                    data = _read_json(sf)
                    if isinstance(data, dict):
                        bundle.styles.update(data)

            frags_dir = pack_dir / "fragments"
            if frags_dir.is_dir():
                for ff in sorted(frags_dir.glob("*.json")):
                    items = _read_json(ff)
                    if isinstance(items, list):
                        for item in items:
                            abbr_by_label[item["label"]] = dict(item)

            bundle.loaded_packs.append(pack_name)

    bundle.abbreviations = sorted(
        abbr_by_label.values(),
        key=lambda d: (-int(d.get("priority", 50)), -len(d["label"]), d["label"]),
    )
    return bundle
