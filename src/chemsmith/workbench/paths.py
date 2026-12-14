"""Local ChemSmith home, corpus journal, and learned preference pack paths.

All user feedback journals and distilled local preference packs default to
`~/.chemsmith/` (or `$CHEMSMITH_HOME` when overridden) so personal/lab drawing
preferences stay strictly local and never leak into open-source repositories.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Optional


def get_chemsmith_home(home: Optional[Path | str] = None) -> Path:
    """Resolve the local ChemSmith state root (`$CHEMSMITH_HOME` or `~/.chemsmith`)."""
    if home is not None:
        return Path(home).expanduser()
    env_home = os.environ.get("CHEMSMITH_HOME", "").strip()
    if env_home:
        return Path(env_home).expanduser()
    return Path.home() / ".chemsmith"


def get_corpus_dir(home: Optional[Path | str] = None) -> Path:
    """Directory storing local edit journals and trajectories."""
    return get_chemsmith_home(home) / "corpus"


def get_journal_path(
    journal_path: Optional[Path | str] = None,
    *,
    home: Optional[Path | str] = None,
) -> Path:
    """Append-only JSONL journal of rationale-annotated human edits."""
    if journal_path is not None:
        return Path(journal_path).expanduser()
    return get_corpus_dir(home) / "edit_journal.jsonl"


def get_trajectories_dir(home: Optional[Path | str] = None) -> Path:
    """Directory storing aligned (draft -> annotated edits -> final) trajectories."""
    return get_corpus_dir(home) / "trajectories"


def get_learned_pack_dir(home: Optional[Path | str] = None) -> Path:
    """Directory for the local learned preference pack (`~/.chemsmith/packs/learned`)."""
    return get_chemsmith_home(home) / "packs" / "learned"


def get_preferences_path(
    prefs_path: Optional[Path | str] = None,
    *,
    home: Optional[Path | str] = None,
) -> Path:
    """Path to the local learned preference rules file (`preferences.json`)."""
    if prefs_path is not None:
        return Path(prefs_path).expanduser()
    return get_learned_pack_dir(home) / "preferences.json"


__all__ = [
    "get_chemsmith_home",
    "get_corpus_dir",
    "get_journal_path",
    "get_trajectories_dir",
    "get_learned_pack_dir",
    "get_preferences_path",
]
