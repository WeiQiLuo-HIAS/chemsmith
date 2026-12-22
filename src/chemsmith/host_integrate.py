"""Native AI Host Auto-Integration for ChemSmith (DSH / Cursor / Claude / Antigravity / Codex).

Pure standard-library module safe to invoke both from the Windows installer (`cs.exe integrate --install`),
from the desktop app's one-click AI Connection Center dialog, and from CLI diagnostics (`cs integrate --status`).

Registers ChemSmith's stdio MCP server (`cs.exe mcp`) and skill cards across all detected local AI hosts
with atomic writes, one-time backups, idempotent updates, real path verification (no false green lights),
and clean non-destructive uninstall that preserves every other user MCP server.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

BEGIN_MARKER = "# BEGIN chemsmith (managed by ChemSmith)"
END_MARKER = "# END chemsmith"

_BLOCK_RE = re.compile(
    r"(?ms)^" + re.escape(BEGIN_MARKER) + r"\r?\n.*?^" + re.escape(END_MARKER) + r"\r?\n?"
)
_LEGACY_PRO_BEGIN_MARKER = "# BEGIN chemsmith (managed by ChemSmith Pro)"
_LEGACY_PRO_BLOCK_RE = re.compile(
    r"(?ms)^" + re.escape(_LEGACY_PRO_BEGIN_MARKER) + r"\r?\n.*?^" + re.escape(END_MARKER) + r"\r?\n?"
)
_LEGACY_BEGIN_MARKER = "# BEGIN chemsmith (managed by chemsmith installer)"
_LEGACY_BLOCK_RE = re.compile(
    r"(?ms)^" + re.escape(_LEGACY_BEGIN_MARKER) + r"\r?\n.*?^" + re.escape(END_MARKER) + r"\r?\n?"
)

# Skip internal test/scratch DSH profiles when auto-registering
_SKIP_PROFILE_PREFIXES = ("wb-t", "wsp-test", "verify-", "workbench-test", "_bak", "_tmp", "test-")


def _atomic_write(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".chemsmith.tmp")
    tmp.write_text(content, encoding="utf-8", newline="\n")
    os.replace(tmp, path)


def _yaml_single_quote(value: str) -> str:
    return "'" + str(value).replace("'", "''") + "'"


def _resolve_app_dir(app_dir: Optional[str] = None) -> Path:
    if app_dir and str(app_dir).strip():
        return Path(app_dir).expanduser().resolve()
    if getattr(sys, "frozen", False):
        return Path(sys.executable).resolve().parent
    # Dev/source fallback: look for installed app or sys.executable dir
    if os.name == "nt":
        local_app = Path(os.environ.get("LOCALAPPDATA", str(Path.home() / "AppData" / "Local")))
        for folder in ("ChemSmith", "ChemSmith Pro"):
            cand = local_app / "Programs" / folder
            if (cand / "cs.exe").is_file():
                return cand
    return Path(sys.executable).resolve().parent


def _resolve_cs_command(app_dir: Path) -> Dict[str, Any]:
    """Return executable command + args to launch `mcp` cleanly for both frozen Windows bundles and Python envs."""
    cs_exe = app_dir / ("cs.exe" if os.name == "nt" else "cs")
    gui_exe = app_dir / ("ChemSmith.exe" if os.name == "nt" else "ChemSmith")
    if cs_exe.is_file():
        return {
            "command": str(cs_exe.resolve()),
            "mcp_args": ["mcp"],
            "cs_cli": str(cs_exe.resolve()),
            "gui_exe": str(gui_exe.resolve()) if gui_exe.is_file() else str(cs_exe.resolve()),
            "is_frozen_bundle": True,
        }
    py_exe = str(Path(sys.executable).resolve())
    return {
        "command": py_exe,
        "mcp_args": ["-X", "utf8", "-m", "chemsmith", "mcp"],
        "cs_cli": f'"{py_exe}" -X utf8 -m chemsmith',
        "gui_exe": f'"{py_exe}" -X utf8 -m chemsmith studio',
        "is_frozen_bundle": False,
    }


def resolve_dsh_profiles(dsh_home: Path) -> List[Path]:
    """Find real DSH profile directories to register ChemSmith MCP in (respects marketplace targetProfile)."""
    if not dsh_home.is_dir():
        return []
    candidates: List[Path] = []
    seen = set()

    def add_dir(p: Path) -> None:
        try:
            rp = p.resolve()
        except OSError:
            rp = p
        if rp.is_dir() and str(rp) not in seen:
            seen.add(str(rp))
            candidates.append(rp)

    env_dir = os.environ.get("DSH_PROFILE_DIR", "").strip()
    if env_dir:
        add_dir(Path(env_dir))

    cfg_file = dsh_home / "marketplace" / "config.json"
    if cfg_file.is_file():
        try:
            cfg = json.loads(cfg_file.read_text(encoding="utf-8"))
            target = str(cfg.get("targetProfile") or "").strip()
            if target and re.match(r"^[a-zA-Z0-9_-]+$", target):
                add_dir(dsh_home / "profiles" / target)
        except Exception:
            pass

    env_prof = os.environ.get("DSH_PROFILE", "").strip()
    if env_prof and re.match(r"^[a-zA-Z0-9_-]+$", env_prof):
        add_dir(dsh_home / "profiles" / env_prof)

    # Always include standard desktop profile if present
    profiles_root = dsh_home / "profiles"
    if (profiles_root / "desktop").is_dir():
        add_dir(profiles_root / "desktop")

    # Fallback: if no targetProfile/desktop existed yet, pick any real non-test profile
    if not candidates and profiles_root.is_dir():
        for child in sorted(profiles_root.iterdir(), key=lambda x: x.name):
            if not child.is_dir():
                continue
            low = child.name.lower()
            if any(low.startswith(pref) for pref in _SKIP_PROFILE_PREFIXES):
                continue
            if (child / "cordis.patch.yml").exists() or (child / "package.json").exists():
                add_dir(child)

    # Fallback for root-level DSH layout (older/minimal installs with ~/.dsh/cordis.patch.yml)
    if not candidates and (dsh_home / "cordis.patch.yml").is_file():
        add_dir(dsh_home)

    return candidates


def _build_dsh_mcp_block(command: str, mcp_args: Iterable[str]) -> str:
    cmd_q = _yaml_single_quote(command)
    arg_lines = [f"          - {_yaml_single_quote(a)}" for a in mcp_args]
    return "\n".join(
        [
            BEGIN_MARKER,
            "- insert:",
            "    - id: chemsmith",
            "      name: '@deepseek-ai/dsh-mcp-client'",
            "      config:",
            "        serverName: chemsmith",
            "        transport: stdio",
            f"        command: {cmd_q}",
            "        args:",
            *arg_lines,
            "        toolCallTimeoutMs: 120000",
            "        cwd: !!js process.cwd()",
            END_MARKER,
        ]
    )


def _strip_empty_yaml_array(text: str) -> str:
    lines = [ln for ln in text.splitlines() if not re.match(r"^\[\]\s*$", ln)]
    return "\n".join(lines).strip()


def _strip_unmarked_chemsmith_dsh_blocks(text: str) -> Tuple[str, int]:
    """Remove any unmarked legacy top-level YAML list entry referencing chemsmith MCP/plugin."""
    if not text.strip():
        return text, 0
    lines = text.splitlines(keepends=True)
    # Partition into top-level chunks starting at column-0 `- ` entries (preserving header comments)
    chunks: List[str] = []
    cur: List[str] = []
    for ln in lines:
        if ln.startswith("- ") and cur:
            chunks.append("".join(cur))
            cur = [ln]
        else:
            cur.append(ln)
    if cur:
        chunks.append("".join(cur))

    kept: List[str] = []
    removed = 0
    pat_cs = re.compile(
        r"^\s*(?:-\s*)?(?:id|serverName)\s*:\s*['\"]?chemsmith['\"]?\s*$"
        r"|chemsmith-exoskeleton"
        r"|\.dsh[/\\]chemsmith[/\\]venv",
        re.MULTILINE | re.IGNORECASE,
    )
    for ch in chunks:
        if ch.lstrip().startswith("- ") and pat_cs.search(ch):
            removed += 1
            continue
        kept.append(ch)
    return "".join(kept), removed


def cleanup_legacy_dsh_chemsmith(user_home: Path) -> List[str]:
    """Remove obsolete open-source ~/.dsh/chemsmith venv/rules so DSH agents never fall back to old code."""
    removed: List[str] = []
    dsh_home = user_home / ".dsh"
    if not dsh_home.is_dir():
        return removed
    legacy_dir = dsh_home / "chemsmith"
    if legacy_dir.is_dir():
        shutil.rmtree(legacy_dir, ignore_errors=True)
        if not legacy_dir.exists():
            removed.append(str(legacy_dir))
        else:
            # Fallback: at least disable the legacy venv/scripts if a file was momentarily locked
            for sub in ("venv", "src"):
                sp = legacy_dir / sub
                if sp.is_dir():
                    shutil.rmtree(sp, ignore_errors=True)
            removed.append(f"PARTIAL:{legacy_dir}")
    for old_file in (
        dsh_home / "rules" / "chemsmith-anti-bypass.md",
        dsh_home / "workbench-v2" / "plugins" / "chemsmith-exoskeleton.mjs",
    ):
        if old_file.is_file():
            try:
                old_file.unlink()
                removed.append(str(old_file))
            except OSError:
                pass
    return removed


def register_dsh_patch_file(patch_path: Path, command: str, mcp_args: Iterable[str]) -> str:
    """Idempotently register ChemSmith MCP in a DSH `cordis.patch.yml` (replacing any legacy entry)."""
    existing = patch_path.read_text(encoding="utf-8") if patch_path.is_file() else ""
    block = _build_dsh_mcp_block(command, mcp_args)

    if patch_path.is_file():
        bak = patch_path.with_name(patch_path.name + ".bak-pre-chemsmith")
        if not bak.exists():
            try:
                shutil.copy2(patch_path, bak)
            except OSError:
                pass

    had_managed = (
        (BEGIN_MARKER in existing and END_MARKER in existing)
        or (_LEGACY_PRO_BEGIN_MARKER in existing and END_MARKER in existing)
        or (_LEGACY_BEGIN_MARKER in existing and END_MARKER in existing)
    )
    cleaned = _BLOCK_RE.sub("", existing)
    cleaned = _LEGACY_PRO_BLOCK_RE.sub("", cleaned)
    cleaned = _LEGACY_BLOCK_RE.sub("", cleaned)
    cleaned, legacy_removed = _strip_unmarked_chemsmith_dsh_blocks(cleaned)
    cleaned = re.sub(r"\n{3,}", "\n\n", cleaned).strip()
    base = _strip_empty_yaml_array(cleaned)
    content = f"{base}\n\n{block}\n" if base else f"{block}\n"
    _atomic_write(patch_path, content)
    if legacy_removed > 0:
        return f"REPLACED_LEGACY:{patch_path}"
    if had_managed:
        return f"UPDATED:{patch_path}"
    return f"REGISTERED:{patch_path}"


def unregister_dsh_patch_file(patch_path: Path) -> str:
    if not patch_path.is_file():
        return f"MISSING:{patch_path}"
    existing = patch_path.read_text(encoding="utf-8")
    cleaned = _BLOCK_RE.sub("", existing)
    cleaned = _LEGACY_PRO_BLOCK_RE.sub("", cleaned)
    cleaned = _LEGACY_BLOCK_RE.sub("", cleaned)
    cleaned, legacy_removed = _strip_unmarked_chemsmith_dsh_blocks(cleaned)
    if cleaned == existing and legacy_removed == 0:
        return f"UNCHANGED:{patch_path}"
    cleaned = re.sub(r"\n{3,}", "\n\n", cleaned).strip()
    lines = cleaned.splitlines()
    has_content = any(ln.strip() and not ln.strip().startswith("#") for ln in lines)
    if has_content:
        final_text = f"{cleaned}\n"
    else:
        comments = [ln for ln in lines if ln.strip().startswith("#")]
        final_text = ("\n".join(comments) + "\n[]\n") if comments else "[]\n"
    _atomic_write(patch_path, final_text)
    return f"UNREGISTERED:{patch_path}"


def _build_skill_md(cs_cli: str, gui_exe: str, *, has_mcp: bool = False) -> str:
    mcp_tip = (
        "1. **优先直调已注册的 MCP 工具**：直接调用 `mcp__chemsmith__chem_canvas`（画图与微调）、"
        "`mcp__chemsmith__chem_draw`、`mcp__chemsmith__chem_verify`、`mcp__chemsmith__chem_stoich`、"
        "`mcp__chemsmith__chem_inventory`（低上下文查课题组 X-MOL 试剂库存与柜位，无需把整份 Excel 喂进对话），"
        "桌面画板会自动实时播放你的绘制步骤并同步画面。\n"
        if has_mcp
        else ""
    )
    return (
        "---\n"
        "name: chemsmith\n"
        "description: 使用本机已安装的 ChemSmith（给 AI 用的 ChemDraw）绘制、核验、规整和导出可编辑 ChemDraw (.cdx/.cdxml)、"
        "高清图片、PPT/Word 图册，并在桌面实时画板中向用户展示每一步绘制过程与接收红笔圈改。\n"
        "whenToUse: 当用户要求画化学分子、反应式、催化循环、机理图、底物表、条件筛选表、立体骨架、"
        "论文或 PPT 化学配图、把已有 CDX/PPT 里的化学图改成统一画风、或者查看画板红笔圈改意见时立即使用。\n"
        "---\n\n"
        "# ChemSmith 本地化学绘图工作站（已自动接通）\n\n"
        "用户电脑已安装独立版 ChemSmith，**严禁调用旧版 `~/.dsh/chemsmith/venv`、翻读 `site-packages` 源码或自己手写 SVG/matplotlib/CDXML 坐标脚本绕开引擎**，直接调用下方绝对路径引擎：\n"
        f"- 命令行引擎：`{cs_cli}`\n"
        f"- 独立桌面画板：`{gui_exe}`\n\n"
        "## 标准操作步骤\n"
        f"{mcp_tip}"
        f"2. **命令行实时联动**：先运行 `{cs_cli} studio --bg` 确保桌面画板已打开，再用 `{cs_cli} gesture -`（推荐，支持完整高级原语）或 `{cs_cli} do -` 动作流逐步绘制与微调，桌面端会实时跟随播放绘制过程。\n"
        "3. **常用顶刊复杂机理与配合物原语（无需查源码）**：\n"
        "   - 先用 `set_palette` 锁死克制双色顶刊色盘（如 `navy_plum` / `slate_crimson` / `teal_coral`），严禁随手乱配色。\n"
        "   - 同心单/双催化循环用 `cycle` / `dual_cycle`；多底物无交叉合流与竞争分叉用 `reaction_junction`；光滑三次样条弯箭用 `spline_arrow`；互换取代基朝向用 `swap_substituents`。\n"
        "   - 任意过渡金属配合物（含中心金属、配位箭头 `dative`、楔/虚楔立体键、氢键桥、外层电荷方括号与图题）：用 `coord_complex`。\n"
        "   - 现代顶刊光照图标：`scientific_icon(kind='photo_lamp')`；单环催化徽章：`cycle_badge`；圆头粗箭头：`block_arrow`；3D 球封端：`sphere_cap`；竖立 Selectfluor：`add_mol(smiles='selectfluor')`。\n"
        f"4. **实时感知、查询玩法与体检交付**：调用 `look` 实时感知画布碰撞；运行 `{cs_cli} discover <关键词>` 或 `{cs_cli} guide` 查看全部能力；"
        f"运行 `{cs_cli} inspect` 检查物理硬伤、锁定区域和用户红笔批注。\n"
    )


def _write_skill_card(skill_parent: Path, cs_cli: str, gui_exe: str, *, has_mcp: bool = False) -> Optional[str]:
    if not skill_parent.is_dir():
        return None
    dst = skill_parent / "skills" / "chemsmith" / "SKILL.md"
    _atomic_write(dst, _build_skill_md(cs_cli, gui_exe, has_mcp=has_mcp))
    return str(dst)


def _deploy_antigravity_plugin(user_home: Path, app_dir: Path, command: str, mcp_args: List[str]) -> Optional[str]:
    cfg_dir = user_home / ".gemini" / "config"
    if not cfg_dir.is_dir():
        return None
    src_dir = app_dir / "shells" / "antigravity"
    dst_dir = cfg_dir / "plugins" / "chemsmith"
    (dst_dir / "assets").mkdir(parents=True, exist_ok=True)
    (dst_dir / "skills" / "chemsmith").mkdir(parents=True, exist_ok=True)
    if src_dir.is_dir():
        for rel in ("plugin.json", "README.md", "assets/logo.svg", "skills/chemsmith/SKILL.md"):
            sp = src_dir / rel
            if sp.is_file():
                shutil.copy2(sp, dst_dir / rel)
    mcp_cfg = {
        "mcpServers": {
            "chemsmith": {
                "command": command,
                "args": list(mcp_args),
            }
        }
    }
    _atomic_write(dst_dir / "mcp_config.json", json.dumps(mcp_cfg, ensure_ascii=False, indent=2) + "\n")
    return str(dst_dir)


def _merge_json_mcp_server(cfg_path: Path, command: str, mcp_args: List[str]) -> str:
    """Safely merge `mcpServers.chemsmith` into a JSON host config (Cursor / Claude Desktop) without touching other servers."""
    data: Dict[str, Any] = {}
    if cfg_path.is_file():
        try:
            raw = json.loads(cfg_path.read_text(encoding="utf-8"))
            if isinstance(raw, dict):
                data = raw
        except Exception:
            bak = cfg_path.with_name(cfg_path.name + ".bak-pre-chemsmith")
            if not bak.exists():
                try:
                    shutil.copy2(cfg_path, bak)
                except OSError:
                    pass
            data = {}
    servers = data.get("mcpServers")
    if not isinstance(servers, dict):
        servers = {}
        data["mcpServers"] = servers
    existed = "chemsmith" in servers
    servers["chemsmith"] = {
        "command": command,
        "args": list(mcp_args),
    }
    _atomic_write(cfg_path, json.dumps(data, ensure_ascii=False, indent=2) + "\n")
    return f"{'UPDATED' if existed else 'REGISTERED'}:{cfg_path}"


def _remove_json_mcp_server(cfg_path: Path) -> str:
    """Remove only `mcpServers.chemsmith` from a JSON host config while preserving all other MCP servers."""
    if not cfg_path.is_file():
        return f"MISSING:{cfg_path}"
    try:
        data = json.loads(cfg_path.read_text(encoding="utf-8"))
    except Exception:
        return f"UNCHANGED:{cfg_path}"
    if not isinstance(data, dict) or not isinstance(data.get("mcpServers"), dict):
        return f"UNCHANGED:{cfg_path}"
    if "chemsmith" not in data["mcpServers"]:
        return f"UNCHANGED:{cfg_path}"
    data["mcpServers"].pop("chemsmith", None)
    _atomic_write(cfg_path, json.dumps(data, ensure_ascii=False, indent=2) + "\n")
    return f"UNREGISTERED:{cfg_path}"


def _inspect_json_mcp_server(cfg_path: Path) -> Tuple[bool, bool, str]:
    """Return (registered, command_exists, command_str) for a JSON MCP config."""
    if not cfg_path.is_file():
        return False, False, ""
    try:
        data = json.loads(cfg_path.read_text(encoding="utf-8"))
        entry = (data.get("mcpServers") or {}).get("chemsmith") if isinstance(data, dict) else None
        if isinstance(entry, dict) and entry.get("command"):
            cmd = str(entry["command"]).strip()
            exists = Path(cmd).is_file() or bool(shutil.which(cmd))
            return True, exists, cmd
    except Exception:
        pass
    return False, False, ""


def _claude_desktop_config_path(user_home: Path) -> Optional[Path]:
    if os.name == "nt":
        appdata = os.environ.get("APPDATA")
        base = Path(appdata) if appdata else (user_home / "AppData" / "Roaming")
        cdir = base / "Claude"
        return cdir / "claude_desktop_config.json" if cdir.is_dir() else None
    if sys.platform == "darwin":
        cdir = user_home / "Library" / "Application Support" / "Claude"
        return cdir / "claude_desktop_config.json" if cdir.is_dir() else None
    cdir = user_home / ".config" / "Claude"
    return cdir / "claude_desktop_config.json" if cdir.is_dir() else None


def install_host_integrations(
    app_dir: Optional[str] = None,
    *,
    user_home: Optional[Path] = None,
) -> Dict[str, Any]:
    """Install/refresh ChemSmith integrations across all detected local AI hosts (DSH, Cursor, Claude, Antigravity, Codex)."""
    u_home = Path(user_home).expanduser().resolve() if user_home else Path.home().resolve()
    resolved_app = _resolve_app_dir(app_dir)
    cmd_info = _resolve_cs_command(resolved_app)
    command = cmd_info["command"]
    mcp_args = list(cmd_info["mcp_args"])
    cs_cli = f'"{command}"' if cmd_info["is_frozen_bundle"] else cmd_info["cs_cli"]
    gui_exe = f'"{cmd_info["gui_exe"]}"' if cmd_info["is_frozen_bundle"] else cmd_info["gui_exe"]

    dsh_results: List[str] = []
    dsh_mcp_ok = False
    legacy_cleaned: List[str] = []
    dsh_home = u_home / ".dsh"
    if dsh_home.is_dir():
        if cmd_info["is_frozen_bundle"]:
            legacy_cleaned = cleanup_legacy_dsh_chemsmith(u_home)
        profs = resolve_dsh_profiles(dsh_home)
        # If DSH is installed (~/.dsh exists) but hasn't created desktop profile yet, initialize desktop profile cleanly
        if not profs:
            desktop_prof = dsh_home / "profiles" / "desktop"
            desktop_prof.mkdir(parents=True, exist_ok=True)
            profs = [desktop_prof]
        for prof_dir in profs:
            pf = prof_dir / "cordis.patch.yml"
            dsh_results.append(register_dsh_patch_file(pf, command, mcp_args))
            dsh_mcp_ok = True
        sk = _write_skill_card(dsh_home, cs_cli, gui_exe, has_mcp=dsh_mcp_ok)
        if sk:
            dsh_results.append(f"SKILL:{sk}")

    cursor_res: Optional[str] = None
    cursor_dir = u_home / ".cursor"
    if cursor_dir.is_dir():
        cursor_res = _merge_json_mcp_server(cursor_dir / "mcp.json", command, mcp_args)

    claude_mcp_res: Optional[str] = None
    claude_desk_cfg = _claude_desktop_config_path(u_home)
    if claude_desk_cfg is not None:
        claude_mcp_res = _merge_json_mcp_server(claude_desk_cfg, command, mcp_args)
    claude_code_cfg = u_home / ".claude.json"
    if claude_code_cfg.is_file():
        claude_mcp_res = _merge_json_mcp_server(claude_code_cfg, command, mcp_args)
    claude_sk = _write_skill_card(u_home / ".claude", cs_cli, gui_exe, has_mcp=bool(claude_mcp_res))

    agy_dir = _deploy_antigravity_plugin(u_home, resolved_app, command, mcp_args)
    codex_sk = _write_skill_card(u_home / ".codex", cs_cli, gui_exe, has_mcp=False)

    connected_hosts: List[str] = []
    if dsh_mcp_ok:
        connected_hosts.append("DSH")
    if cursor_res:
        connected_hosts.append("Cursor")
    if claude_mcp_res or claude_sk:
        connected_hosts.append("Claude")
    if agy_dir:
        connected_hosts.append("反重力")
    if codex_sk:
        connected_hosts.append("Codex")

    return {
        "ok": True,
        "app_dir": str(resolved_app),
        "command": command,
        "mcp_args": mcp_args,
        "connected_hosts": connected_hosts,
        "dsh": dsh_results,
        "dsh_mcp_ok": dsh_mcp_ok,
        "cursor": cursor_res,
        "claude_mcp": claude_mcp_res,
        "legacy_cleaned": legacy_cleaned,
        "antigravity": agy_dir,
        "claude": claude_sk,
        "codex": codex_sk,
        "dsh_restart_hint": bool(dsh_mcp_ok),
    }


def uninstall_host_integrations(*, user_home: Optional[Path] = None) -> Dict[str, Any]:
    """Cleanly remove installer-managed ChemSmith registrations from local AI hosts without affecting other servers."""
    u_home = Path(user_home).expanduser().resolve() if user_home else Path.home().resolve()
    dsh_removed: List[str] = []
    dsh_home = u_home / ".dsh"
    if dsh_home.is_dir():
        profiles_root = dsh_home / "profiles"
        checked = set()
        for prof_dir in resolve_dsh_profiles(dsh_home):
            pf = prof_dir / "cordis.patch.yml"
            if str(pf) not in checked and pf.is_file():
                checked.add(str(pf))
                dsh_removed.append(unregister_dsh_patch_file(pf))
        if profiles_root.is_dir():
            for child in sorted(profiles_root.iterdir(), key=lambda x: x.name):
                pf = child / "cordis.patch.yml"
                if str(pf) not in checked and pf.is_file():
                    checked.add(str(pf))
                    res = unregister_dsh_patch_file(pf)
                    if res.startswith("UNREGISTERED:"):
                        dsh_removed.append(res)
        root_pf = dsh_home / "cordis.patch.yml"
        if str(root_pf) not in checked and root_pf.is_file():
            res = unregister_dsh_patch_file(root_pf)
            if res.startswith("UNREGISTERED:"):
                dsh_removed.append(res)

    json_removed: List[str] = []
    for jcfg in (
        u_home / ".cursor" / "mcp.json",
        u_home / ".claude.json",
        _claude_desktop_config_path(u_home),
    ):
        if jcfg is not None and jcfg.is_file():
            r = _remove_json_mcp_server(jcfg)
            if r.startswith("UNREGISTERED:"):
                json_removed.append(r)

    removed_dirs: List[str] = []
    removed_dirs.extend(cleanup_legacy_dsh_chemsmith(u_home))
    for p in (
        u_home / ".dsh" / "skills" / "chemsmith",
        u_home / ".gemini" / "config" / "plugins" / "chemsmith",
        u_home / ".claude" / "skills" / "chemsmith",
        u_home / ".codex" / "skills" / "chemsmith",
    ):
        if p.is_dir():
            shutil.rmtree(p, ignore_errors=True)
            removed_dirs.append(str(p))

    return {"ok": True, "dsh": dsh_removed, "json_mcp": json_removed, "removed_dirs": removed_dirs}


def inspect_host_integrations(*, user_home: Optional[Path] = None) -> Dict[str, Any]:
    """Inspect real registration status across local AI hosts (verifies command paths on disk, zero false green lights)."""
    u_home = Path(user_home).expanduser().resolve() if user_home else Path.home().resolve()
    dsh_home = u_home / ".dsh"
    dsh_mcp_profiles: List[str] = []
    dsh_cmd_valid = False
    if dsh_home.is_dir():
        for prof_dir in resolve_dsh_profiles(dsh_home):
            pf = prof_dir / "cordis.patch.yml"
            if pf.is_file():
                try:
                    txt = pf.read_text(encoding="utf-8")
                    if (
                        BEGIN_MARKER in txt
                        or _LEGACY_PRO_BEGIN_MARKER in txt
                        or re.search(r"(?m)^\s*(?:-\s*)?serverName\s*:\s*['\"]?chemsmith['\"]?\s*$", txt)
                    ):
                        dsh_mcp_profiles.append(prof_dir.name)
                        m_cmd = re.search(r"(?m)^\s*command:\s*['\"]?([^'\"\r\n]+)['\"]?\s*$", txt)
                        if m_cmd:
                            c_raw = m_cmd.group(1).strip()
                            if Path(c_raw).is_file() or shutil.which(c_raw):
                                dsh_cmd_valid = True
                except OSError:
                    pass

    dsh_skill = (dsh_home / "skills" / "chemsmith" / "SKILL.md").is_file()
    cursor_present = (u_home / ".cursor").is_dir()
    cursor_mcp, cursor_valid, _ = _inspect_json_mcp_server(u_home / ".cursor" / "mcp.json")

    claude_desk_cfg = _claude_desktop_config_path(u_home)
    claude_present = (u_home / ".claude").is_dir() or (u_home / ".claude.json").is_file() or (claude_desk_cfg is not None)
    cl_mcp1, cl_v1, _ = _inspect_json_mcp_server(u_home / ".claude.json")
    cl_mcp2, cl_v2, _ = _inspect_json_mcp_server(claude_desk_cfg) if claude_desk_cfg is not None else (False, False, "")
    claude_mcp = cl_mcp1 or cl_mcp2
    claude_valid = cl_v1 or cl_v2
    claude_skill = (u_home / ".claude" / "skills" / "chemsmith" / "SKILL.md").is_file()

    agy_present = (u_home / ".gemini" / "config").is_dir()
    agy_cfg = u_home / ".gemini" / "config" / "plugins" / "chemsmith" / "mcp_config.json"
    agy_mcp, agy_valid, _ = _inspect_json_mcp_server(agy_cfg)

    codex_present = (u_home / ".codex").is_dir()
    codex_skill = (u_home / ".codex" / "skills" / "chemsmith" / "SKILL.md").is_file()
    legacy_venv = (dsh_home / "chemsmith" / "venv").is_dir()

    return {
        "ok": True,
        "dsh_present": dsh_home.is_dir(),
        "dsh_mcp_profiles": dsh_mcp_profiles,
        "dsh_cmd_valid": dsh_cmd_valid,
        "dsh_skill": dsh_skill,
        "cursor_present": cursor_present,
        "cursor_mcp": cursor_mcp,
        "cursor_cmd_valid": cursor_valid,
        "claude_present": claude_present,
        "claude_mcp": claude_mcp,
        "claude_cmd_valid": claude_valid,
        "claude_skill": claude_skill,
        "antigravity_present": agy_present,
        "antigravity_mcp": agy_mcp,
        "antigravity_cmd_valid": agy_valid,
        "codex_present": codex_present,
        "codex_skill": codex_skill,
        "legacy_dsh_venv_present": legacy_venv,
        "hosts": {
            "dsh": {
                "label": "DeepSeek Harness (DSH)",
                "present": dsh_home.is_dir(),
                "mcp_registered": bool(dsh_mcp_profiles),
                "command_valid": dsh_cmd_valid,
                "skill": dsh_skill,
                "profiles": dsh_mcp_profiles,
            },
            "cursor": {
                "label": "Cursor",
                "present": cursor_present,
                "mcp_registered": cursor_mcp,
                "command_valid": cursor_valid,
                "skill": False,
            },
            "claude": {
                "label": "Claude (Code / Desktop)",
                "present": claude_present,
                "mcp_registered": claude_mcp,
                "command_valid": claude_valid,
                "skill": claude_skill,
            },
            "antigravity": {
                "label": "Antigravity (反重力)",
                "present": agy_present,
                "mcp_registered": agy_mcp,
                "command_valid": agy_valid,
                "skill": (u_home / ".gemini" / "config" / "plugins" / "chemsmith" / "skills" / "chemsmith" / "SKILL.md").is_file(),
            },
            "codex": {
                "label": "Codex",
                "present": codex_present,
                "mcp_registered": False,
                "command_valid": False,
                "skill": codex_skill,
            },
        },
    }
