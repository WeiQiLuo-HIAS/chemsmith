"""Local Shell Discovery & Zero-Switch Message Bridge for ChemSmith.

Connects the standalone ChemSmith engine + native Qt6 desktop canvas with thin host shells
(Antigravity MCP App shell, DSH Cordis shell, or any third-party Harness adapter):

1. Active shell registry (`~/.chemsmith/active_shells.json`):
   Host shells periodically heartbeat their host name, session label, and real `capabilities`
   (e.g. `ui.sidePane`, `chat.sendMessage`, `chat.attachContext`). Stale shells expire automatically
   so the desktop canvas never shows a false green light.
2. Zero-switch outbox (`~/.chemsmith/shell_outbox.json`):
   When the user clicks "发给当前 AI" inside the standalone Qt6 window while a host shell with
   `chat.sendMessage` is online, the message is placed into the outbox and picked up within ~1 s
   by the active host shell, which delivers it directly into the user's current chat conversation
   via native host APIs (`app.sendMessage` in Antigravity, `sessions.prompt` in DSH) with zero
   window switching and zero copy-paste!
"""

from __future__ import annotations

import json
import os
import shutil
import sys
import time
import uuid
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Union

from .workbench.paths import get_chemsmith_home

__all__ = [
    "get_active_shells_file",
    "get_shell_outbox_file",
    "get_canvas_connect_card_file",
    "write_canvas_connect_card",
    "build_shell_adapter_kit",
    "register_or_heartbeat_shell",
    "unregister_shell",
    "list_active_shells",
    "get_preferred_dispatch_shell",
    "enqueue_shell_message",
    "poll_shell_messages",
    "ack_shell_message",
    "get_shell_message",
]

DEFAULT_SHELL_TTL_SEC = 18.0


def get_active_shells_file(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "active_shells.json"


def get_shell_outbox_file(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "shell_outbox.json"


def get_canvas_connect_card_file(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "Connect_ChemSmith_Canvas.md"


def _resolve_local_engine_command() -> str:
    """Resolve the cleanest local `cs` invocation command for any external AI agent."""
    if getattr(sys, "frozen", False):
        exe_dir = Path(sys.executable).resolve().parent
        for name in ("cs.exe", "cs"):
            cand = exe_dir / name
            if cand.is_file():
                return f'"{cand}"'
    which_cs = shutil.which("cs")
    if which_cs:
        return "cs"
    if os.name == "nt":
        local_app = os.environ.get("LOCALAPPDATA") or str(Path.home() / "AppData" / "Local")
        pf = os.environ.get("ProgramFiles") or r"C:\Program Files"
        for base in (
            Path(local_app) / "Programs" / "ChemSmith",
            Path(pf) / "ChemSmith",
            Path(local_app) / "Programs" / "ChemSmith Pro",
            Path(pf) / "ChemSmith Pro",
        ):
            cand = base / "cs.exe"
            if cand.is_file():
                return f'"{cand}"'
    return "python -m chemsmith"


def write_canvas_connect_card(
    doc_path: Union[str, Path],
    *,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Generate a universal, harness-agnostic drag-and-drop connect card for ANY AI chat window."""
    doc_p = Path(doc_path).expanduser().resolve()
    engine_cmd = _resolve_local_engine_command()
    card_p = get_canvas_connect_card_file(home)
    card_p.parent.mkdir(parents=True, exist_ok=True)

    card_md = (
        "# ChemSmith 实时化学画布连接卡\n\n"
        "用户刚刚把本机正在打开的 **ChemSmith** 实时化学画布拖进了你的对话窗口，"
        "希望由你直接在这张画布上陪他绘图、改图与做化学计算。\n\n"
        f"- **当前实时图纸**：`{doc_p}`\n"
        f"- **本机引擎命令**：`{engine_cmd}`\n"
        "- **重要规则**：请只使用上方独立版引擎或 MCP 工具，**严禁调用旧版 `~/.dsh/chemsmith/venv`、翻查 `site-packages` 源码或手写 SVG/Python 坐标脚本绕开引擎**。如果用户刚装完新版且 DSH 一直开着，提醒用户重启一次 DSH 并新开一条对话即可完全生效。\n\n"
        "## 请按你所处的环境自动接管（无需用户做任何配置）\n"
        f"1. **如果你有 `chem_canvas` 工具**：请先调用 `chem_canvas({{\"doc\": \"{doc_p.as_posix()}\"}})` 打开侧边实时画板并同步当前会话。\n"
        f"2. **如果你能执行本机命令**：先用 `{engine_cmd} guide` 或 `{engine_cmd} discover <意图关键词>`（例如 `配合物`、`3D桥环`、`催化徽章`、`光照`、`粗箭头`、`波浪线`、`色盘`、`缩写`、`当量`、`对齐`、`周期表`）1 秒拿到现成 JSON 范例，再通过 `{engine_cmd} gesture - --doc \"{doc_p}\"` 或 `{engine_cmd} do -` 直接操作 `{doc_p}`（桌面画布会自动实时刷新）。\n"
        "3. **如果你是纯网页版 AI 无法执行本机命令**：请直接根据用户口述给出清晰结构或反应方案，用户在桌面端粘贴即可成图。\n\n"
        "## 协作方式\n"
        "- 首轮简短确认已连上画布，直接问用户第一张图想画什么，不要罗列长功能清单。\n"
        "- 遇到用户提到课题组缩写、投料表计算、金属配合物或文献复刻时，按需调用引擎原生能力完成。\n"
    )

    tmp = card_p.with_suffix(card_p.suffix + f".{os.getpid()}.{uuid.uuid4().hex[:6]}.tmp")
    tmp.write_text(card_md, encoding="utf-8")
    try:
        tmp.replace(card_p)
    except Exception:
        try:
            card_p.write_text(card_md, encoding="utf-8")
        finally:
            tmp.unlink(missing_ok=True)

    drag_text = (
        f"我刚把本机 ChemSmith 实时画布拖进来了（当前图纸：{doc_p}；本机引擎：{engine_cmd}）。"
        f"如果你有 chem_canvas 工具请先调用它打开画板，否则可用 `{engine_cmd} discover <关键词>` 按需查范例并接管图纸。"
        "首轮不用列功能菜单，确认连上后直接问我第一张图想画什么就行。"
    )
    return {
        "ok": True,
        "card_path": str(card_p),
        "doc_path": str(doc_p),
        "engine_cmd": engine_cmd,
        "drag_text": drag_text,
    }


def _find_reference_shells_dir() -> Optional[Path]:
    """Locate bundled reference thin-shell source directory (`shells/`) when running from repo."""
    candidates = [
        Path(__file__).resolve().parents[2] / "shells",
        Path(__file__).resolve().parent / "shells",
    ]
    for cand in candidates:
        if (cand / "ADAPTER_KIT.md").is_file() or (cand / "dsh").is_dir():
            return cand
    return None


def build_shell_adapter_kit(
    *,
    home: Optional[Union[str, Path]] = None,
    doc_path: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Build a self-contained Core+Shell integration contract so ANY third-party Agent/Harness can write its own thin shell."""
    from .host_integrate import _resolve_app_dir, _resolve_cs_command

    app_dir = _resolve_app_dir()
    cmd_info = _resolve_cs_command(app_dir)
    home_dir = get_chemsmith_home(home).resolve()
    mcp_cmd = str(cmd_info["command"])
    mcp_args = list(cmd_info["mcp_args"])
    cs_cli = str(cmd_info["cs_cli"])
    ref_shells = _find_reference_shells_dir()
    doc_s = str(Path(doc_path).expanduser().resolve()) if doc_path else ""

    mcp_snippet = json.dumps(
        {
            "mcpServers": {
                "chemsmith": {
                    "command": mcp_cmd,
                    "args": mcp_args,
                }
            }
        },
        ensure_ascii=False,
        indent=2,
    )

    lines: List[str] = [
        "# ChemSmith 核心 + 插件薄壳接入协议（供第三方 Agent / Harness 使用）",
        "",
        "本机已安装独立的 ChemSmith 化学绘图核心。请根据你当前所处的 Agent / Harness 能力，",
        "直接按下面的标准接口接入，或为当前宿主编写一个轻量插件壳（不要修改 ChemSmith 核心源码，也不要手写 SVG/Python 坐标绕开引擎）。",
        "",
        "## 1. 本机核心入口",
        f"- CLI 命令：`{cs_cli}`",
        f"- 核心数据目录：`{home_dir}`",
        f"- 标准 stdio MCP 启动：`{mcp_cmd}`，参数 `{json.dumps(mcp_args, ensure_ascii=False)}`",
    ]
    if doc_s:
        lines.append(f"- 当前画布文件：`{doc_s}`")
    if ref_shells is not None:
        lines.append(f"- 参考薄壳源码目录：`{ref_shells}`（含 `antigravity/` MCP App 路线与 `dsh/` 原生插件路线）")

    lines.extend(
        [
            "",
            "## 2. 接入方式（二选一，或组合使用）",
            "",
            "### 方式 A：标准 MCP 接入（推荐，无需写代码）",
            "将以下配置写入当前宿主的 MCP 配置文件即可调用全部化学绘图、校验与计算工具：",
            "```json",
            mcp_snippet,
            "```",
            "- 若宿主支持 MCP Apps（`text/html;profile=mcp-app`），调用 `chem_canvas` 即可在侧栏直接嵌入实时画板。",
            "- 若宿主不支持 MCP，可直接通过命令行调用：",
            f"  - `{cs_cli} guide`（查看完整用法）",
            f"  - `{cs_cli} discover <关键词>`（按意图查询可用原语与 JSON 范例）",
            f"  - `{cs_cli} gesture - --doc \"<图纸路径>\"`（执行矢量绘图动作，桌面端实时刷新）",
            f"  - `{cs_cli} inbox`（读取用户在桌面端留下的红笔圈改和待画任务）",
            "",
            "### 方式 B：为当前宿主编写轻量插件壳（Thin Shell）",
            "薄壳只负责 3 件事：展示实时 SVG 画板、把用户在画板上的修改意见发进当前对话、中继桌面端发出的直发消息。",
            f"所有通信统一走 `{cs_cli} app-rpc --json '<payload>'`（或 MCP 工具 `chem_app_rpc`），输入输出均为 JSON：",
            "",
            "1. **取图与操作画板**：",
            '   - `{"action": "snapshot", "doc": "<可选路径>"}` -> 返回 `svg_text`、`content_bbox_pt`、`review_notes`、`recent_docs`、`mtime_ns`。',
            '   - `{"action": "add_note", "doc": "...", "instruction": "...", "bbox_bl": [x1,y1,x2,y2]}` / `resolve_note` / `delete_note`。',
            '   - `{"action": "clean"}` / `export` / `open_desktop` / `open_chemdraw`。',
            "2. **周期心跳（每 1~2 秒调用一次，桌面端自动识别你的插件壳在线）**：",
            "   ```json",
            '   {',
            '     "action": "poll",',
            '     "shell_id": "my_harness_01",',
            '     "host_name": "你的宿主名称",',
            '     "host_id": "my_harness",',
            '     "session_label": "当前会话",',
            '     "capabilities": ["ui.sidePane", "chat.sendMessage"],',
            '     "doc": "<当前图纸路径>",',
            '     "last_mtime_ns": 0',
            '   }',
            "   ```",
            '   注：仅当插件壳真的能调用宿主原生接口往当前对话发消息时，才声明 `"chat.sendMessage"`。',
            "3. **中继桌面端发件箱并回执**：",
            '   - `poll` 返回的 `outbox` 列表包含用户在桌面端发出的消息；投递到宿主当前对话后立即调用：',
            '     `{"action": "ack_outbox", "id": "<msg.id>", "shell_id": "my_harness_01", "status": "delivered"}`（失败传 `"failed"`）。',
            "4. **退出注销**：",
            '   - 插件关闭或宿主退出时调用 `{"action": "unregister_shell", "shell_id": "my_harness_01"}`。',
            "",
            "## 3. 备选：命令行单向注册",
            "如果不需要侧栏界面，只要让桌面端能直接唤起你的 Agent，可运行：",
            f'`{cs_cli} assistant set --name "<你的名称>" --cmd "<启动命令，支持 {{prompt}} {{doc}} {{image}}>"`',
            "",
            "请先检查你当前宿主支持哪种接入方式，直接帮我完成配置或生成最小可用的插件壳并测试连通。",
        ]
    )

    md_text = "\n".join(lines) + "\n"
    return {
        "ok": True,
        "command": mcp_cmd,
        "mcp_args": mcp_args,
        "cs_cli": cs_cli,
        "home_dir": str(home_dir),
        "doc_path": doc_s,
        "reference_shells_dir": str(ref_shells) if ref_shells is not None else "",
        "mcp_config": {"mcpServers": {"chemsmith": {"command": mcp_cmd, "args": mcp_args}}},
        "markdown": md_text,
    }


def _read_json_safe(path: Path, default: Any) -> Any:
    if not path.is_file():
        return default
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return default


def _write_json_atomic(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".{os.getpid()}.{uuid.uuid4().hex[:6]}.tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    try:
        tmp.replace(path)
    except Exception:
        try:
            path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        finally:
            tmp.unlink(missing_ok=True)


def register_or_heartbeat_shell(
    shell_id: str,
    host_name: str,
    *,
    host_id: str = "",
    session_label: str = "",
    capabilities: Optional[Sequence[str]] = None,
    pid: Optional[int] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Register or refresh heartbeat for a live thin host shell (Antigravity / DSH / custom)."""
    now = time.time()
    sf = get_active_shells_file(home)
    raw = _read_json_safe(sf, {})
    shells = raw if isinstance(raw, dict) else {}

    # Prune long-dead shells (> 10 min old) to keep registry tidy
    cleaned: Dict[str, Any] = {}
    for k, v in shells.items():
        if isinstance(v, dict) and (now - float(v.get("last_seen_ts", 0.0))) < 600.0:
            cleaned[str(k)] = v

    sid = str(shell_id or "").strip() or f"{host_id or 'shell'}_{os.getpid()}"
    prev = cleaned.get(sid) if isinstance(cleaned.get(sid), dict) else {}
    caps = list(dict.fromkeys(str(c) for c in (capabilities if capabilities is not None else prev.get("capabilities") or [])))
    entry = {
        "shell_id": sid,
        "host_id": str(host_id or prev.get("host_id") or host_name).strip().lower(),
        "host_name": str(host_name or prev.get("host_name") or "AI 客户端").strip(),
        "session_label": str(session_label if session_label else prev.get("session_label") or "当前会话").strip(),
        "capabilities": caps,
        "pid": int(pid if pid is not None else prev.get("pid") or os.getpid()),
        "last_seen_ts": round(now, 3),
    }
    cleaned[sid] = entry
    _write_json_atomic(sf, cleaned)
    return entry


def unregister_shell(shell_id: str, *, home: Optional[Union[str, Path]] = None) -> bool:
    sf = get_active_shells_file(home)
    raw = _read_json_safe(sf, {})
    if not isinstance(raw, dict) or shell_id not in raw:
        return False
    raw.pop(shell_id, None)
    _write_json_atomic(sf, raw)
    return True


def list_active_shells(
    *,
    home: Optional[Union[str, Path]] = None,
    max_age_sec: float = DEFAULT_SHELL_TTL_SEC,
) -> List[Dict[str, Any]]:
    """Return currently live thin host shells ordered by most recent heartbeat."""
    now = time.time()
    raw = _read_json_safe(get_active_shells_file(home), {})
    if not isinstance(raw, dict):
        return []
    live: List[Dict[str, Any]] = []
    for entry in raw.values():
        if not isinstance(entry, dict):
            continue
        age = now - float(entry.get("last_seen_ts", 0.0))
        if age <= float(max_age_sec):
            item = dict(entry)
            item["age_sec"] = round(max(0.0, age), 2)
            live.append(item)
    live.sort(key=lambda e: float(e.get("last_seen_ts", 0.0)), reverse=True)
    return live


def get_preferred_dispatch_shell(
    *,
    home: Optional[Union[str, Path]] = None,
    max_age_sec: float = DEFAULT_SHELL_TTL_SEC,
) -> Optional[Dict[str, Any]]:
    """Pick the most recently active live host shell capable of `chat.sendMessage`."""
    live = list_active_shells(home=home, max_age_sec=max_age_sec)
    for sh in live:
        if "chat.sendMessage" in (sh.get("capabilities") or []):
            return sh
    return live[0] if live else None


def enqueue_shell_message(
    text: str,
    *,
    doc_path: Optional[Union[str, Path]] = None,
    target_shell_id: Optional[str] = None,
    source: str = "desktop",
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Queue a direct message from the standalone desktop canvas to the live host shell."""
    now = time.time()
    obf = get_shell_outbox_file(home)
    raw = _read_json_safe(obf, [])
    entries = [e for e in raw if isinstance(e, dict) and (now - float(e.get("created_ts", 0.0))) < 3600.0]

    msg_id = f"m_{uuid.uuid4().hex[:10]}"
    item: Dict[str, Any] = {
        "id": msg_id,
        "text": str(text or "").strip(),
        "doc_path": str(Path(doc_path).expanduser().resolve()) if doc_path else "",
        "target_shell_id": str(target_shell_id or "").strip(),
        "source": str(source or "desktop"),
        "status": "pending",
        "delivered_by": "",
        "error": "",
        "created_ts": round(now, 3),
        "updated_ts": round(now, 3),
    }
    entries.append(item)
    entries = entries[-40:]
    _write_json_atomic(obf, entries)
    return item


def poll_shell_messages(
    shell_id: str,
    *,
    limit: int = 5,
    home: Optional[Union[str, Path]] = None,
) -> List[Dict[str, Any]]:
    """Return pending messages targeted at `shell_id` (or broadcast to any capable shell)."""
    now = time.time()
    obf = get_shell_outbox_file(home)
    raw = _read_json_safe(obf, [])
    if not isinstance(raw, list):
        return []
    sid = str(shell_id or "").strip()
    out: List[Dict[str, Any]] = []
    for e in raw:
        if not isinstance(e, dict):
            continue
        if e.get("status") != "pending":
            continue
        if (now - float(e.get("created_ts", 0.0))) > 120.0:
            continue
        tgt = str(e.get("target_shell_id") or "").strip()
        if tgt and tgt != sid:
            continue
        out.append(dict(e))
        if len(out) >= max(1, int(limit)):
            break
    return out


def ack_shell_message(
    msg_id: str,
    *,
    shell_id: str,
    status: str = "delivered",
    error: str = "",
    home: Optional[Union[str, Path]] = None,
) -> Optional[Dict[str, Any]]:
    """Mark a polled outbox message as delivered (or failed) after host sendMessage completes."""
    now = time.time()
    obf = get_shell_outbox_file(home)
    raw = _read_json_safe(obf, [])
    if not isinstance(raw, list):
        return None
    updated: Optional[Dict[str, Any]] = None
    for e in raw:
        if isinstance(e, dict) and str(e.get("id")) == str(msg_id):
            e["status"] = str(status or "delivered")
            e["delivered_by"] = str(shell_id or "")
            e["error"] = str(error or "")
            e["updated_ts"] = round(now, 3)
            updated = dict(e)
            break
    if updated is not None:
        _write_json_atomic(obf, raw)
    return updated


def get_shell_message(msg_id: str, *, home: Optional[Union[str, Path]] = None) -> Optional[Dict[str, Any]]:
    raw = _read_json_safe(get_shell_outbox_file(home), [])
    if not isinstance(raw, list):
        return None
    for e in raw:
        if isinstance(e, dict) and str(e.get("id")) == str(msg_id):
            return dict(e)
    return None
