"""ChemSmith Pro v0.9.0 Core 2: One-Click Lab Team Pack (`.csmith-pack`) Export & Import.

Lets a senior grad student configure custom abbreviations (`ABz`, `STol`, etc.), custom vector
motifs, Asset Vault images/cutouts, and learned AI style preferences once, export a single compact
`.csmith-pack` zip bundle, and share it with the entire lab group for one-click lossless import.
"""

from __future__ import annotations

import json
import time
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

from .chem_polish import get_custom_nicknames_path
from .container_bridge import get_vault_dir
from .materials_motifs import get_custom_motifs_path
from .ui_workbench import get_workspace_layout_path, load_workspace_layout, save_workspace_layout
from .workbench.paths import get_preferences_path

__all__ = [
    "export_team_pack",
    "import_team_pack",
]


def _read_json_safe(p: Path) -> Any:
    if not p.is_file():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None


def export_team_pack(
    out_path: Union[str, Path],
    *,
    home: Optional[Union[str, Path]] = None,
    pack_name: str = "ChemSmith Lab Pack",
    description: str = "",
    include_nicknames: bool = True,
    include_motifs: bool = True,
    include_vault: bool = True,
    include_prefs: bool = True,
    include_layout: bool = True,
) -> Dict[str, Any]:
    """Bundle custom nicknames, custom vector motifs, Asset Vault items, style prefs, and custom toolbar into a `.csmith-pack` zip."""
    out_p = Path(out_path).expanduser().resolve()
    if out_p.suffix.lower() not in (".csmith-pack", ".zip"):
        out_p = out_p.with_suffix(".csmith-pack")
    out_p.parent.mkdir(parents=True, exist_ok=True)

    counts: Dict[str, int] = {"nicknames": 0, "motifs": 0, "vault_files": 0, "prefs": 0, "pinned_tools": 0}
    with zipfile.ZipFile(out_p, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        if include_nicknames:
            np = get_custom_nicknames_path(home)
            data = _read_json_safe(np)
            if isinstance(data, dict) and data:
                zf.writestr("custom_nicknames.json", json.dumps(data, ensure_ascii=False, indent=2))
                entries = data.get("entries") if isinstance(data.get("entries"), dict) else (data.get("nicknames") if isinstance(data.get("nicknames"), dict) else data)
                counts["nicknames"] = len(entries)

        if include_motifs:
            mp = get_custom_motifs_path(home)
            data = _read_json_safe(mp)
            if isinstance(data, dict) and data:
                zf.writestr("custom_motifs.json", json.dumps(data, ensure_ascii=False, indent=2))
                entries = data.get("entries") if isinstance(data.get("entries"), dict) else (data.get("motifs") if isinstance(data.get("motifs"), dict) else data)
                counts["motifs"] = len(entries)

        if include_prefs:
            pp = get_preferences_path(home=home)
            data = _read_json_safe(pp)
            if isinstance(data, dict) and data:
                zf.writestr("preferences.json", json.dumps(data, ensure_ascii=False, indent=2))
                items = (data.get("rules") or []) + (data.get("guidance") or [])
                counts["prefs"] = len(items) if isinstance(items, list) else 1

        if include_vault:
            vd = get_vault_dir(home)
            if vd.is_dir():
                for fp in sorted(vd.rglob("*")):
                    if fp.is_file():
                        rel = fp.relative_to(vd).as_posix()
                        zf.write(fp, f"vault/{rel}")
                        counts["vault_files"] += 1

        if include_layout:
            lp = get_workspace_layout_path(home)
            ldata = _read_json_safe(lp)
            if isinstance(ldata, dict) and ldata.get("pinned_tools"):
                zf.writestr("workspace_layout.json", json.dumps(ldata, ensure_ascii=False, indent=2))
                counts["pinned_tools"] = len(ldata.get("pinned_tools") or [])

        manifest = {
            "schema": "chemsmith_team_pack_v1",
            "pack_name": str(pack_name or "ChemSmith Lab Pack"),
            "description": str(description or ""),
            "created_ts": int(time.time()),
            "counts": counts,
        }
        zf.writestr("pack_manifest.json", json.dumps(manifest, ensure_ascii=False, indent=2))

    return {
        "ok": True,
        "pack_path": str(out_p),
        "pack_name": manifest["pack_name"],
        "size_bytes": out_p.stat().st_size,
        "counts": counts,
    }


def import_team_pack(
    pack_path: Union[str, Path],
    *,
    home: Optional[Union[str, Path]] = None,
    overwrite: bool = False,
) -> Dict[str, Any]:
    """Non-destructively merge a `.csmith-pack` bundle into the local ChemSmith profile."""
    p = Path(pack_path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"Team pack not found: {p}")

    merged = {"nicknames_added": 0, "motifs_added": 0, "vault_files_copied": 0, "prefs_added": 0, "tools_pinned": 0}
    manifest: Dict[str, Any] = {}

    with zipfile.ZipFile(p, "r") as zf:
        names = set(zf.namelist())
        if "pack_manifest.json" in names:
            try:
                manifest = json.loads(zf.read("pack_manifest.json").decode("utf-8"))
            except Exception:
                manifest = {}

        # 1. Merge custom nicknames (handles `{entries: {...}}`, `{nicknames: {...}}`, or flat dicts)
        if "custom_nicknames.json" in names:
            incoming = json.loads(zf.read("custom_nicknames.json").decode("utf-8"))
            if isinstance(incoming, dict):
                np = get_custom_nicknames_path(home)
                np.parent.mkdir(parents=True, exist_ok=True)
                cur = _read_json_safe(np)
                wrap_key = "entries" if isinstance(incoming.get("entries"), dict) else ("nicknames" if isinstance(incoming.get("nicknames"), dict) else None)
                if wrap_key:
                    cur_d = cur if isinstance(cur, dict) else {"schema_version": 1, wrap_key: {}}
                    dst_map = cur_d.setdefault(wrap_key, {})
                    for k, v in incoming[wrap_key].items():
                        if overwrite or k not in dst_map:
                            dst_map[k] = v
                            merged["nicknames_added"] += 1
                    np.write_text(json.dumps(cur_d, ensure_ascii=False, indent=2), encoding="utf-8")
                else:
                    cur_d = cur if isinstance(cur, dict) else {}
                    for k, v in incoming.items():
                        if overwrite or k not in cur_d:
                            cur_d[k] = v
                            merged["nicknames_added"] += 1
                    np.write_text(json.dumps(cur_d, ensure_ascii=False, indent=2), encoding="utf-8")

        # 2. Merge custom motifs
        if "custom_motifs.json" in names:
            incoming = json.loads(zf.read("custom_motifs.json").decode("utf-8"))
            if isinstance(incoming, dict):
                mp = get_custom_motifs_path(home)
                mp.parent.mkdir(parents=True, exist_ok=True)
                cur = _read_json_safe(mp)
                wrap_key = "entries" if isinstance(incoming.get("entries"), dict) else ("motifs" if isinstance(incoming.get("motifs"), dict) else None)
                if wrap_key:
                    cur_d = cur if isinstance(cur, dict) else {"schema_version": 1, wrap_key: {}}
                    dst_map = cur_d.setdefault(wrap_key, {})
                    for k, v in incoming[wrap_key].items():
                        if overwrite or k not in dst_map:
                            dst_map[k] = v
                            merged["motifs_added"] += 1
                    mp.write_text(json.dumps(cur_d, ensure_ascii=False, indent=2), encoding="utf-8")
                else:
                    cur_d = cur if isinstance(cur, dict) else {}
                    for k, v in incoming.items():
                        if overwrite or k not in cur_d:
                            cur_d[k] = v
                            merged["motifs_added"] += 1
                    mp.write_text(json.dumps(cur_d, ensure_ascii=False, indent=2), encoding="utf-8")

        # 3. Merge learned style preferences (`rules` & `guidance`)
        if "preferences.json" in names:
            incoming = json.loads(zf.read("preferences.json").decode("utf-8"))
            if isinstance(incoming, dict):
                pp = get_preferences_path(home=home)
                pp.parent.mkdir(parents=True, exist_ok=True)
                cur = _read_json_safe(pp)
                cur_d = cur if isinstance(cur, dict) else {"rules": [], "guidance": []}
                for key_field in ("rules", "guidance"):
                    cur_list = cur_d.get(key_field)
                    if not isinstance(cur_list, list):
                        cur_list = []
                    existing_ids = {str(x.get("id") or x.get("note") or x) for x in cur_list}
                    for rec in (incoming.get(key_field) or []):
                        rid = str(rec.get("id") or rec.get("note") or rec) if isinstance(rec, dict) else str(rec)
                        if overwrite or rid not in existing_ids:
                            cur_list.append(rec)
                            existing_ids.add(rid)
                            merged["prefs_added"] += 1
                    cur_d[key_field] = cur_list
                pp.write_text(json.dumps(cur_d, ensure_ascii=False, indent=2), encoding="utf-8")

        # 4. Merge Asset Vault files safely (guard against zip-slip)
        vd = get_vault_dir(home)
        vd.mkdir(parents=True, exist_ok=True)
        vd_resolved = vd.resolve()
        for member in sorted(names):
            if not member.startswith("vault/") or member.endswith("/"):
                continue
            rel = member[len("vault/"):]
            dest = (vd / rel).resolve()
            if not str(dest).startswith(str(vd_resolved)):
                continue
            if dest.name == "index.json" and dest.is_file() and not overwrite:
                # Merge vault index entries cleanly instead of clobbering local index
                try:
                    cur_idx = json.loads(dest.read_text(encoding="utf-8"))
                    inc_idx = json.loads(zf.read(member).decode("utf-8"))
                    if isinstance(cur_idx, dict) and isinstance(inc_idx, dict):
                        cur_assets = cur_idx.get("assets") if isinstance(cur_idx.get("assets"), list) else []
                        inc_assets = inc_idx.get("assets") if isinstance(inc_idx.get("assets"), list) else []
                        seen = {str(a.get("id") or a.get("alias") or "") for a in cur_assets if isinstance(a, dict)}
                        for a in inc_assets:
                            if isinstance(a, dict) and str(a.get("id") or a.get("alias") or "") not in seen:
                                cur_assets.append(a)
                                seen.add(str(a.get("id") or a.get("alias") or ""))
                        cur_idx["assets"] = cur_assets
                        dest.write_text(json.dumps(cur_idx, ensure_ascii=False, indent=2), encoding="utf-8")
                        merged["vault_files_copied"] += 1
                        continue
                except Exception:
                    pass
            if overwrite or not dest.exists():
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(zf.read(member))
                merged["vault_files_copied"] += 1

        # 5. Merge shared custom toolbar pins cleanly
        if "workspace_layout.json" in names:
            try:
                inc_lay = json.loads(zf.read("workspace_layout.json").decode("utf-8"))
                if isinstance(inc_lay, dict):
                    cur_lay = load_workspace_layout(home)
                    if overwrite and isinstance(inc_lay.get("pinned_tools"), list):
                        cur_lay["pinned_tools"] = list(inc_lay["pinned_tools"])
                        merged["tools_pinned"] = len(cur_lay["pinned_tools"])
                    else:
                        for tid in (inc_lay.get("pinned_tools") or []):
                            if tid not in cur_lay["pinned_tools"]:
                                cur_lay["pinned_tools"].append(tid)
                                merged["tools_pinned"] += 1
                    save_workspace_layout(cur_lay, actor="team_pack", home=home)
            except Exception:
                pass

    return {
        "ok": True,
        "pack_name": manifest.get("pack_name") or p.stem,
        "pack_path": str(p),
        "merged": merged,
    }
