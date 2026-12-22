"""Zero-glue Universal AI Assistant Slot & Offline Pending Inbox (`~/.chemsmith/assistant.json` + `inbox.json`).

Design principles:
- Zero vendor hardcoding, zero harness-specific discovery or launcher glue.
- ChemSmith defines one universal blank slot (`assistant.json`) that accepts:
  * `app`: any desktop shortcut (`.lnk`) or executable (`.exe`) dropped in by the user;
  * `url`: any web AI URL pasted by the user;
  * `command`: any local CLI/agent invocation template self-registered by the user's own AI (`{prompt}`, `{doc}`, `{image}`);
  * `vision_api`: user's own OpenAI-compatible multimodal endpoint for direct in-app screenshot conversion.
- ChemSmith also maintains one single-truth global inbox (`inbox.json`) where screenshots, red-pen
  tasks, and free-text drawing requests can accumulate offline while reading papers, ready for ANY
  AI session to drain via `cs inbox`.
"""

from __future__ import annotations

import json
import os
import shlex
import subprocess
import webbrowser
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

from .vision_import import build_agent_convert_prompt, load_vision_config
from .workbench.paths import get_chemsmith_home

__all__ = [
    "get_assistant_slot_file",
    "get_inbox_file",
    "load_assistant_slot",
    "save_assistant_slot",
    "clear_assistant_slot",
    "launch_assistant_for_task",
    "add_inbox_task",
    "list_inbox_tasks",
    "resolve_inbox_task",
    "delete_inbox_task",
    "build_inbox_handoff_prompt",
    "get_first_run_copy_prompt",
    "get_ai_onboarding_playbook",
    "is_onboarding_dismissed",
    "mark_onboarding_dismissed",
]


def get_assistant_slot_file(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "assistant.json"


def get_inbox_file(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "inbox.json"


def load_assistant_slot(home: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    """Load the universal user-bound AI assistant slot (never hardcodes vendor lists)."""
    p = get_assistant_slot_file(home)
    if p.is_file():
        try:
            raw = json.loads(p.read_text(encoding="utf-8"))
            if isinstance(raw, dict) and raw.get("mode"):
                return {
                    "mode": str(raw.get("mode") or ""),
                    "name": str(raw.get("name") or "我的 AI 助手"),
                    "target": str(raw.get("target") or ""),
                }
        except Exception:
            pass
    # Fall back smoothly to vision_api if the user already configured a direct API key
    vcfg = load_vision_config(home=home)
    if vcfg.get("api_key", "").strip():
        return {
            "mode": "vision_api",
            "name": f"视觉直出 ({vcfg.get('model') or 'API'})",
            "target": vcfg.get("api_base", ""),
        }
    return {"mode": "", "name": "未绑定", "target": ""}


def save_assistant_slot(
    mode: str,
    target: str,
    *,
    name: Optional[str] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Bind any app/shortcut, web URL, self-registered CLI command, or vision_api into the universal slot."""
    m = str(mode or "").strip().lower()
    if m not in ("app", "url", "command", "vision_api"):
        raise ValueError("Assistant mode must be one of: app, url, command, vision_api")
    tgt = str(target or "").strip()
    if m in ("app", "url", "command") and not tgt:
        raise ValueError(f"Assistant mode {m!r} requires a non-empty target.")

    eff_name = str(name or "").strip()
    if not eff_name:
        if m == "app":
            eff_name = Path(tgt).stem or "本地 AI 软件"
        elif m == "url":
            host = tgt.split("://", 1)[-1].split("/", 1)[0]
            eff_name = host or "网页 AI"
        elif m == "command":
            eff_name = tgt.split()[0] if tgt.split() else "命令行 AI"
        else:
            eff_name = "视觉直出 API"

    data = {"mode": m, "name": eff_name[:28], "target": tgt}
    p = get_assistant_slot_file(home)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return data


def clear_assistant_slot(home: Optional[Union[str, Path]] = None) -> bool:
    p = get_assistant_slot_file(home)
    if p.is_file():
        p.unlink(missing_ok=True)
        return True
    return False


def launch_assistant_for_task(
    prompt: str,
    *,
    doc_path: Optional[Union[str, Path]] = None,
    image_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
    dry_run: bool = False,
) -> Dict[str, Any]:
    """Wake up or invoke the user's bound assistant from the universal slot (zero vendor glue)."""
    slot = load_assistant_slot(home=home)
    mode = slot.get("mode", "")
    target = slot.get("target", "")
    name = slot.get("name", "AI 助手")

    if not mode:
        return {"ok": False, "needs_binding": True, "error": "尚未绑定默认 AI 助手"}
    if mode == "vision_api":
        return {"ok": True, "mode": "vision_api", "name": name, "action": "use_vision_api"}
    if mode == "app":
        app_p = Path(target).expanduser()
        if not dry_run:
            if os.name == "nt":
                os.startfile(str(app_p))  # type: ignore[attr-defined]
            else:
                subprocess.Popen([str(app_p)], start_new_session=True)
        return {
            "ok": True,
            "mode": "app",
            "name": name,
            "target": str(app_p),
            "needs_paste": True,
            "message": f"已打开「{name}」并把任务复制到剪贴板，在输入框按 Ctrl+V 回车即可",
        }
    if mode == "url":
        if not dry_run:
            webbrowser.open(target)
        return {
            "ok": True,
            "mode": "url",
            "name": name,
            "target": target,
            "needs_paste": True,
            "message": f"已打开网页「{name}」并把任务复制到剪贴板，按 Ctrl+V 回车即可",
        }
    if mode == "command":
        doc_s = str(Path(doc_path).expanduser().resolve()) if doc_path else ""
        img_s = str(Path(image_path).expanduser().resolve()) if image_path else ""
        rendered = (
            target.replace("{prompt}", prompt)
            .replace("{doc}", doc_s)
            .replace("{image}", img_s)
        )
        if not dry_run:
            popen_kw: Dict[str, Any] = {
                "stdin": subprocess.DEVNULL,
                "stdout": subprocess.DEVNULL,
                "stderr": subprocess.DEVNULL,
            }
            if os.name == "nt":
                popen_kw["creationflags"] = (
                    getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0x00000200)
                    | getattr(subprocess, "DETACHED_PROCESS", 0x00000008)
                )
            else:
                popen_kw["start_new_session"] = True
            if "{prompt}" in target or "{doc}" in target or "{image}" in target:
                args_list = shlex.split(rendered, posix=(os.name != "nt"))
                subprocess.Popen(args_list, **popen_kw)
            else:
                args_list = shlex.split(target, posix=(os.name != "nt")) + [prompt]
                subprocess.Popen(args_list, **popen_kw)
        return {
            "ok": True,
            "mode": "command",
            "name": name,
            "rendered_command": rendered,
            "needs_paste": False,
            "message": f"已自动向「{name}」派出任务，稍等片刻即可在画布看到实时绘制",
        }
    return {"ok": False, "error": f"未知助手模式：{mode}"}


# ---------------------------------------------------------------------------
# Global Offline Pending Inbox (`~/.chemsmith/inbox.json`)
# ---------------------------------------------------------------------------


def _load_inbox_raw(home: Optional[Union[str, Path]] = None) -> List[Dict[str, Any]]:
    p = get_inbox_file(home)
    if not p.is_file():
        return []
    try:
        raw = json.loads(p.read_text(encoding="utf-8"))
        if isinstance(raw, list):
            return [e for e in raw if isinstance(e, dict) and e.get("id")]
    except Exception:
        pass
    return []


def _save_inbox_raw(entries: List[Dict[str, Any]], home: Optional[Union[str, Path]] = None) -> None:
    p = get_inbox_file(home)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(entries, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def add_inbox_task(
    instruction: str,
    *,
    kind: str = "request",
    title: Optional[str] = None,
    doc_path: Optional[Union[str, Path]] = None,
    image_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Append a drawing/screenshot/literature-lookup task to the global offline ChemSmith inbox."""
    entries = _load_inbox_raw(home)
    existing_ids = {str(e.get("id")) for e in entries}
    seq = len(entries) + 1
    while f"t{seq}" in existing_ids:
        seq += 1
    tid = f"t{seq}"
    now_iso = datetime.now().astimezone().isoformat(timespec="seconds")
    doc_s = str(Path(doc_path).expanduser().resolve()) if doc_path else ""
    img_s = str(Path(image_path).expanduser().resolve()) if image_path else ""
    eff_title = str(title or "").strip()
    if not eff_title:
        eff_title = "截屏转矢量" if kind == "screenshot" else (str(instruction or "").strip()[:22] or "待画任务")
    item: Dict[str, Any] = {
        "id": tid,
        "kind": str(kind or "request"),
        "title": eff_title,
        "instruction": str(instruction or "").strip(),
        "doc_path": doc_s,
        "image_path": img_s,
        "status": "open",
        "reply": "",
        "created_at": now_iso,
    }
    entries.insert(0, item)
    entries = entries[:60]
    _save_inbox_raw(entries, home)
    return item


def list_inbox_tasks(
    *,
    status: Optional[str] = "open",
    home: Optional[Union[str, Path]] = None,
) -> List[Dict[str, Any]]:
    entries = _load_inbox_raw(home)
    if status is None:
        return entries
    want = str(status).strip().lower()
    return [e for e in entries if str(e.get("status", "open")).lower() == want]


def resolve_inbox_task(
    task_id: str,
    *,
    reply: str = "",
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    entries = _load_inbox_raw(home)
    for e in entries:
        if str(e.get("id")) == str(task_id):
            e["status"] = "done"
            e["reply"] = str(reply or "")
            e["resolved_at"] = datetime.now().astimezone().isoformat(timespec="seconds")
            _save_inbox_raw(entries, home)
            return e
    raise KeyError(f"Inbox task {task_id!r} not found.")


def delete_inbox_task(task_id: str, *, home: Optional[Union[str, Path]] = None) -> bool:
    entries = _load_inbox_raw(home)
    kept = [e for e in entries if str(e.get("id")) != str(task_id)]
    if len(kept) == len(entries):
        return False
    _save_inbox_raw(kept, home)
    return True


def build_inbox_handoff_prompt(
    *,
    single_task: Optional[Dict[str, Any]] = None,
    home: Optional[Union[str, Path]] = None,
) -> str:
    """Build a crisp plain-Chinese prompt for any AI session to process one task or drain the whole inbox."""
    if single_task is not None:
        if single_task.get("image_path") and single_task.get("doc_path"):
            base = build_agent_convert_prompt(single_task["image_path"], single_task["doc_path"])
            return f'{base} 完成后运行 `cs inbox done {single_task["id"]}`。'
        doc_part = f'，画到 "{single_task["doc_path"]}"' if single_task.get("doc_path") else ""
        return (
            f'请帮我用 ChemSmith 处理待画任务 #{single_task["id"]}：{single_task.get("instruction") or single_task.get("title")}'
            f'{doc_part}。完成后运行 `cs inbox done {single_task["id"]}`。'
        )
    tasks = list_inbox_tasks(status="open", home=home)
    if len(tasks) == 1:
        return build_inbox_handoff_prompt(single_task=tasks[0], home=home)
    if not tasks:
        return "请运行 `cs inbox` 查看我在 ChemSmith 里留下的待画任务或红笔批注并帮我处理。"
    return f"我在 ChemSmith 待画箱里攒了 {len(tasks)} 条任务，请运行 `cs inbox` 逐条读取原图与需求，用 ChemSmith 动作流画好并标记完成。"


# ---------------------------------------------------------------------------
# Self-Contained AI-Guided Onboarding (`cs onboard`)
# Let the customer's own AI teach them live on canvas in 2 minutes (zero manual)
# ---------------------------------------------------------------------------


def get_first_run_copy_prompt() -> str:
    """One plain-Chinese sentence the user pastes into ANY AI chat to start live 1-on-1 onboarding."""
    return (
        "我刚装好 ChemSmith，请你先运行 `cs onboard` 看一下接入说明，"
        "然后帮我把画布连上并现场画一个反应示例。"
    )


def get_ai_onboarding_playbook() -> str:
    """Compact self-contained teaching script printed by `cs onboard` for the user's own AI."""
    return "\n".join(
        [
            "ChemSmith AI-Guided Live Onboarding Playbook (For the User's AI Tutor)",
            "Audience: a chemist who may be completely non-technical. Speak plain everyday language, ZERO code/engineering jargon.",
            "",
            "Follow these 4 interactive steps live on their desktop canvas:",
            "1. Read `cs guide` silently so you know all ChemSmith commands (`cs do`, `cs studio --bg`, `cs inspect`, `cs inbox`, `cs assistant`).",
            "2. Connect yourself once (if you support a CLI/launch command, register via `cs assistant set --name <YourName> --cmd \"...\"`; otherwise tell the user they can drag your desktop icon into ChemSmith's top '绑定 AI 助手' button anytime).",
            "3. Live Demo on Canvas (20 seconds): tell the user to watch their ChemSmith window, run `cs studio --bg` to make sure it is open, then pipe a clean 1-step reaction into `cs do -` so they see your blue virtual cursor draw molecules, arrow, and conditions step by step:",
            "   new paper",
            "   mol sm c1ccccc1O",
            "   mol prod COc1ccccc1 right_of=sm",
            '   arrow rxn1 sm prod above="MeI, K2CO3" below="acetone, 60 °C, 94%"',
            "   export out/welcome_demo",
            "4. Guide the user through 3 high-value hands-on moves (one short step at a time, wait for them):",
            "   - Move & Coach: invite them to drag a molecule slightly, hover an atom and press O/N/Space to edit, or pick the red pen to circle anything and write a note; then run `cs inspect` and fix it live.",
            "   - Screenshot & Offline Inbox: point out the top '截屏识图' button (crop any reaction from a PDF -> auto-saved to '待画箱', ready for you via `cs inbox` anytime even if they forgot to open chat).",
            "   - Native Delivery: remind them Ctrl+C copies directly into desktop ChemDraw (fully editable CDX) or PowerPoint.",
            "5. Immediately transition to their real work: ask what paper figure, literature screenshot, or group-meeting slide they need to draw today.",
        ]
    )


ONBOARDING_TOUR_VERSION = "0.9.2_tour_v2"


def is_onboarding_dismissed(home: Optional[Union[str, Path]] = None) -> bool:
    p = get_chemsmith_home(home) / "onboarding_seen.json"
    if not p.is_file():
        return False
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
        if not isinstance(data, dict) or not bool(data.get("dismissed", False)):
            return False
        # Require current tour version so upgrades from older installs see the new spotlight tour once
        return str(data.get("version") or "") == ONBOARDING_TOUR_VERSION
    except Exception:
        return False


def mark_onboarding_dismissed(dismissed: bool = True, *, home: Optional[Union[str, Path]] = None) -> None:
    p = get_chemsmith_home(home) / "onboarding_seen.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(
        json.dumps({"dismissed": bool(dismissed), "version": ONBOARDING_TOUR_VERSION}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

