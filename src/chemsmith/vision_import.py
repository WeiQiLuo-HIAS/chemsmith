"""ChemSmith Screenshot-to-Editable-Vector Bridge (Zero-Harness Agent Handoff + Optional Direct Vision API).

Turns any chemistry screenshot (isolated molecule, multi-step reaction scheme, stereoselective
comparison, catalytic cycle, or screening table) into an editable `.csmith.json` + native `.cdx`:
- Mode A (Default, zero API key needed): attaches the screenshot as `reference_image` on single truth
  and generates a one-line plain-Chinese prompt for any local multimodal AI session (Antigravity, DSH,
  Claude, etc.), which rebuilds the entire figure live with virtual cursor + onion-skin verification.
- Mode B (Optional direct in-app conversion): calls any user-configured OpenAI-compatible multimodal
  endpoint stored locally in `~/.chemsmith/vision_api.json` to emit a pure ChemSmith action stream and
  execute it straight onto the active canvas.
"""

from __future__ import annotations

import base64
import json
import mimetypes
import re
import urllib.request
from pathlib import Path
from typing import Any, Dict, Optional, Union

from .workbench.paths import get_chemsmith_home

__all__ = [
    "get_vision_config_path",
    "load_vision_config",
    "save_vision_config",
    "build_agent_convert_prompt",
    "extract_action_stream",
    "convert_screenshot_via_api",
]


def get_vision_config_path(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "vision_api.json"


def load_vision_config(home: Optional[Union[str, Path]] = None) -> Dict[str, str]:
    p = get_vision_config_path(home)
    defaults = {
        "api_base": "https://api.openai.com/v1",
        "api_key": "",
        "model": "gpt-4o",
    }
    if not p.is_file():
        return defaults
    try:
        raw = json.loads(p.read_text(encoding="utf-8"))
        if isinstance(raw, dict):
            for k in defaults:
                if k in raw and raw[k] is not None:
                    defaults[k] = str(raw[k]).strip()
    except Exception:
        pass
    return defaults


def save_vision_config(
    *,
    api_base: str,
    api_key: str,
    model: str,
    home: Optional[Union[str, Path]] = None,
) -> Path:
    p = get_vision_config_path(home)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(
        json.dumps(
            {
                "api_base": str(api_base or "").strip().rstrip("/"),
                "api_key": str(api_key or "").strip(),
                "model": str(model or "").strip(),
            },
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    return p


def build_agent_convert_prompt(image_path: Union[str, Path], doc_path: Union[str, Path]) -> str:
    """Return a concise, zero-jargon Chinese instruction to paste into any multimodal AI chat."""
    img_p = str(Path(image_path).expanduser().resolve())
    doc_p = str(Path(doc_path).expanduser().resolve())
    return (
        f'请读取这张化学截图 "{img_p}"，用 ChemSmith 动作流（`cs do -`）把它完整还原成可编辑矢量图纸并保存到 "{doc_p}"'
        f'（保留立体化学、保护基缩写、反应箭头与上下条件，画完后与原图核对并修正冲突）。'
    )


def extract_action_stream(raw_text: str) -> str:
    """Extract clean ChemSmith action lines from an LLM reply (with or without fenced code blocks)."""
    txt = str(raw_text or "").strip()
    if not txt:
        return ""
    fence = re.search(r"```(?:[a-zA-Z0-9_-]*)\n([\s\S]*?)```", txt)
    if fence:
        txt = fence.group(1).strip()
    valid_heads = {
        "new", "open", "mol", "atom", "bond", "attach", "replace", "pose", "adjust", "mark",
        "text", "box", "arrow", "cycle", "dual_cycle", "branch", "couple", "link",
        "table", "energy", "axis", "snfg", "peptide", "icon", "sphere",
        "move", "layout", "edit", "import", "inspect", "export",
    }
    kept = []
    for ln in txt.splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        head = s.split(None, 1)[0].lower()
        if head in valid_heads:
            kept.append(s)
    return "\n".join(kept)


def convert_screenshot_via_api(
    image_path: Union[str, Path],
    doc_path: Union[str, Path],
    *,
    preset: str = "paper",
    home: Optional[Union[str, Path]] = None,
    timeout: float = 90.0,
) -> Dict[str, Any]:
    """Send a chemistry screenshot to a user-configured OpenAI-compatible vision endpoint and build live truth."""
    from .live import get_guide_text, run_action_script

    cfg = load_vision_config(home=home)
    api_key = cfg.get("api_key", "").strip()
    api_base = cfg.get("api_base", "").strip().rstrip("/")
    model = cfg.get("model", "").strip()
    if not api_key or not api_base or not model:
        return {
            "ok": False,
            "error": "尚未配置直连多模态 API Key（你也可以直接使用免费的“交给当前 AI 会话还原”）",
        }

    img_p = Path(image_path).expanduser().resolve()
    if not img_p.is_file():
        return {"ok": False, "error": f"找不到截图文件：{img_p}"}

    mime, _ = mimetypes.guess_type(str(img_p))
    mime = mime or "image/png"
    b64 = base64.b64encode(img_p.read_bytes()).decode("ascii")
    data_uri = f"data:{mime};base64,{b64}"

    guide = get_guide_text(include_local_prefs=False)
    sys_prompt = (
        "You are an expert organic chemistry graphics engineer.\n"
        "Convert the uploaded chemistry image (single molecule, reaction scheme, catalytic cycle, or screening table) "
        "into a pure ChemSmith action stream that faithfully preserves all connectivity, stereochemistry, protecting "
        "group abbreviations, arrow conditions, and layout.\n"
        "Output ONLY runnable ChemSmith action lines (no prose, no Python code). Do not include `export`.\n\n"
        f"{guide}"
    )
    user_text = (
        f"Start with `new {preset}` and reconstruct the full chemistry graphic from this screenshot cleanly with zero overlaps."
    )

    endpoint = api_base if api_base.endswith("/chat/completions") else f"{api_base}/chat/completions"
    body = {
        "model": model,
        "temperature": 0.1,
        "messages": [
            {"role": "system", "content": sys_prompt},
            {
                "role": "user",
                "content": [
                    {"type": "text", "text": user_text},
                    {"type": "image_url", "image_url": {"url": data_uri}},
                ],
            },
        ],
    }

    req = urllib.request.Request(
        endpoint,
        data=json.dumps(body, ensure_ascii=False).encode("utf-8"),
        headers={
            "Content-Type": "application/json",
            "Authorization": f"Bearer {api_key}",
        },
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=float(timeout)) as resp:
            resp_data = json.loads(resp.read().decode("utf-8"))
    except Exception as exc:
        return {"ok": False, "error": f"请求视觉模型接口失败：{exc}"}

    choices = resp_data.get("choices") or []
    raw_reply = ""
    if choices and isinstance(choices[0], dict):
        msg = choices[0].get("message") or {}
        raw_reply = str(msg.get("content") or "")

    actions = extract_action_stream(raw_reply)
    if not actions:
        return {"ok": False, "error": "模型未返回有效的 ChemSmith 绘图动作流", "raw_reply": raw_reply[:600]}

    dp = Path(doc_path).expanduser().resolve()
    res = run_action_script(actions, doc_path=dp, use_local_prefs=True)
    if not res.get("ok"):
        return {"ok": False, "error": f"还原动作执行失败：{res.get('error')}", "actions": actions}

    cv = res["canvas"]
    cv._wb.set_reference_image(img_p, opacity=0.30, visible=True, mode="overlay", note="截图一键转换原图")
    cv._wb.save_doc(dp, doc_id=cv._wb.doc_id or dp.stem.replace(".csmith", ""), notify_live=False)
    return {
        "ok": True,
        "doc": str(dp),
        "actions_run": res.get("actions_run", 0),
        "conflict_count": res.get("conflict_count", 0),
        "actions": actions,
    }
