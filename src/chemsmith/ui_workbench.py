"""Human x Agent shared custom toolbar & detachable floating panel layout manager.

Stores user/Agent toolbar pins, floating dock visibility/positions, and tool usage counts
in `~/.chemsmith/workspace_layout.json` so both the Qt6 desktop UI and any connected AI Agent
can add/remove frequently used tools or toggle floating windows seamlessly.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .workbench.paths import get_chemsmith_home

__all__ = [
    "WORKBENCH_TOOLS",
    "FLOATING_PANELS",
    "DEFAULT_PINNED_TOOLS",
    "get_workspace_layout_path",
    "load_workspace_layout",
    "save_workspace_layout",
    "manage_ui_layout",
]

# Plain-language chemistry tool registry (zero invented jargon)
WORKBENCH_TOOLS: Tuple[Dict[str, str], ...] = (
    # 1. 排版与微调 (Human top-frequency edits)
    {"id": "align_row", "label": "整行对齐反应式", "category": "排版与微调", "action": "_act_cleanup_reaction", "tip": "按条件文字宽度自动拉长箭头并对齐整行反应式"},
    {"id": "align_core", "label": "对齐公共骨架", "category": "排版与微调", "action": "_act_align_scaffold", "tip": "把同系列分子的相同骨架精准对齐"},
    {"id": "clean_struct", "label": "规整结构", "category": "排版与微调", "action": "_act_clean_selected", "tip": "规整键长键角，自动保留椅式和 3D 骨架"},
    {"id": "auto_reflow", "label": "推开重叠", "category": "排版与微调", "action": "_act_auto_reflow", "tip": "自动推开画布上撞在一起的结构和文字"},
    {"id": "depth_fade", "label": "3D 纵深淡化", "category": "排版与微调", "action": "_act_depth_fade_selected", "tip": "让立体骨架前深后浅，增强层次感"},
    {"id": "renumber", "label": "化合物重编号", "category": "排版与微调", "action": "_act_renumber_compounds", "tip": "按从左到右顺序自动重排 1, 2, 3… 编号"},
    # 2. 结构与立体
    {"id": "periodic_table", "label": "元素周期表", "category": "结构与立体", "action": "_act_open_periodic_table", "tip": "打开 118 号元素周期表，点选即用"},
    {"id": "custom_abbr", "label": "自定义缩写", "category": "结构与立体", "action": "_act_open_custom_nicknames", "tip": "管理课题组常用基团缩写（如 ABz、STol）并参与精确算质量"},
    {"id": "batch_replace", "label": "批量替换基团", "category": "结构与立体", "action": "_act_batch_replace_dialog", "tip": "整图批量替换基团或反应条件文字"},
    {"id": "cip_label", "label": "标 R/S 与 E/Z", "category": "结构与立体", "action": "_act_annotate_cip_selected", "tip": "自动计算并标出手性中心 (R)/(S) 与双键 (E)/(Z)"},
    {"id": "chem3d", "label": "生成 3D 构象", "category": "结构与立体", "action": "_act_chem3d_dialog", "tip": "离线生成能量优化 3D 透视结构或导出 .xyz"},
    {"id": "style_sub", "label": "局部高亮着色", "category": "结构与立体", "action": "_act_style_substructure_selected", "tip": "给指定基团或化学键改色、加粗或加底色"},
    # 3. 分析与投料
    {"id": "stoich_table", "label": "反应投料表", "category": "分析与投料", "action": "_act_show_reaction_stoich_table", "tip": "根据画布反应式（含缩写和箭头条件）算投料量和产率"},
    {"id": "reaction_audit", "label": "质量守恒检查", "category": "分析与投料", "action": "_act_audit_reaction_balance", "tip": "检查反应前后原子是否守恒并计算原子经济性"},
    {"id": "elem_analysis", "label": "元素分析 (SI)", "category": "分析与投料", "action": "_act_show_elemental_analysis", "tip": "生成论文 SI 可直接粘贴的理论元素分析语句"},
    {"id": "hrms_plot", "label": "高分辨质谱峰图", "category": "分析与投料", "action": "_act_hrms_isotope_plot_selected", "tip": "画出所选分子的高分辨同位素分布峰图"},
    {"id": "chem_props", "label": "物化性质 (cLogP)", "category": "分析与投料", "action": "_act_show_chem_properties", "tip": "查看 cLogP、tPSA、氢键供受体数和 InChIKey"},
    {"id": "check_struct", "label": "结构查错", "category": "分析与投料", "action": "_act_check_structure_full", "tip": "检查化合价异常、重叠键和立体标注问题"},
    {"id": "mol_facts", "label": "分子核验汇总", "category": "分析与投料", "action": "_act_show_ground_knowledge", "tip": "一键汇总整张画布的分子式、高分辨和反应核验结果"},
    # 4. 图谱、仪器与文件
    {"id": "tlc_plate", "label": "点板图 (TLC)", "category": "图谱与素材", "action": "_act_tlc_plate_dialog", "tip": "按 Rf 值直接画出标准薄层色谱点板图"},
    {"id": "import_cif", "label": "导入晶体 CIF/PDB", "category": "图谱与素材", "action": "_act_import_cif_pdb_dialog", "tip": "导入单晶 .cif 或蛋白配体 .pdb 生成球棍/热椭球图"},
    {"id": "remove_bg", "label": "图片去白底", "category": "图谱与素材", "action": "_act_remove_bg_and_add_vault", "tip": "离线把图片白底抠成透明背景并存进素材库"},
    {"id": "asset_vault", "label": "个人素材库", "category": "图谱与素材", "action": "_act_open_asset_vault", "tip": "管理和插入常用截图、透明抠图与课题组图形"},
    {"id": "pages_mgr", "label": "页面管理 / PDF", "category": "图谱与素材", "action": "_act_open_pages_dialog", "tip": "增删切换多页图纸并导出多页 PDF"},
    {"id": "layers_mgr", "label": "图层显隐", "category": "图谱与素材", "action": "_act_open_layers_dialog", "tip": "分层显示、隐藏或锁定结构、注释、高亮和图表"},
    {"id": "cdx_check", "label": "ChemDraw 兼容检查", "category": "图谱与素材", "action": "_act_verify_cdx_roundtrip", "tip": "检查当前图导出成 .cdx 后再回读是否完全一致"},
)

_TOOL_BY_ID: Dict[str, Dict[str, str]] = {t["id"]: t for t in WORKBENCH_TOOLS}

# Detachable native Qt6 floating dock panels (ChemDraw-style tear-off palettes)
FLOATING_PANELS: Tuple[Dict[str, Any], ...] = (
    {
        "id": "analysis_dock",
        "title": "分子信息",
        "default_visible": False,
        "default_floating": False,
        "default_area": "right",
        "tip": "实时显示选中分子的分子式、分子量、精确质量、高分辨和元素分析，可随时拖出悬浮",
    },
    {
        "id": "custom_tools_dock",
        "title": "常用工具",
        "default_visible": False,
        "default_floating": False,
        "default_area": "right",
        "tip": "你和 AI 都可以把常用功能放到这里，随时可拖出来变成独立浮窗",
    },
    {
        "id": "layout_micro_dock",
        "title": "对齐与微调",
        "default_visible": False,
        "default_floating": True,
        "default_area": "right",
        "tip": "专门放手动修图最常用的对齐、间距、旋转、翻转和规整按钮，可拖到顺眼的位置浮着",
    },
    {
        "id": "element_props_dock",
        "title": "元素属性",
        "default_visible": False,
        "default_floating": True,
        "default_area": "right",
        "tip": "自由调节任意选中元素的宽高比例、旋转错切、线宽虚实、颜色透明、箭头形状，以及拆散组合图元",
    },
)

_PANEL_BY_ID: Dict[str, Dict[str, Any]] = {p["id"]: p for p in FLOATING_PANELS}

DEFAULT_PINNED_TOOLS: Tuple[str, ...] = (
    "align_row",
    "clean_struct",
    "stoich_table",
    "periodic_table",
    "custom_abbr",
)


def get_workspace_layout_path(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "workspace_layout.json"


def _default_layout() -> Dict[str, Any]:
    return {
        "schema_version": 1,
        "updated_ts": 0,
        "pinned_tools": list(DEFAULT_PINNED_TOOLS),
        "panels": {
            p["id"]: {
                "visible": bool(p["default_visible"]),
                "floating": bool(p["default_floating"]),
                "area": str(p["default_area"]),
            }
            for p in FLOATING_PANELS
        },
        "usage_counts": {},
        "last_modified_by": "default",
    }


def load_workspace_layout(home: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    """Load persisted custom toolbar & floating panel layout with safe defaults."""
    base = _default_layout()
    lp = get_workspace_layout_path(home)
    if not lp.is_file():
        return base
    try:
        raw = json.loads(lp.read_text(encoding="utf-8"))
        if not isinstance(raw, dict):
            return base
        pins = [str(t) for t in (raw.get("pinned_tools") or []) if str(t) in _TOOL_BY_ID]
        # Preserve explicitly empty list if key exists
        if "pinned_tools" in raw and isinstance(raw["pinned_tools"], list):
            base["pinned_tools"] = list(dict.fromkeys(pins))
        raw_panels = raw.get("panels")
        if isinstance(raw_panels, dict):
            for pid, pspec in base["panels"].items():
                inc = raw_panels.get(pid)
                if isinstance(inc, dict):
                    if "visible" in inc:
                        pspec["visible"] = bool(inc["visible"])
                    if "floating" in inc:
                        pspec["floating"] = bool(inc["floating"])
                    if inc.get("area") in ("left", "right", "top", "bottom"):
                        pspec["area"] = str(inc["area"])
        uc = raw.get("usage_counts")
        if isinstance(uc, dict):
            base["usage_counts"] = {str(k): int(v) for k, v in uc.items() if str(k) in _TOOL_BY_ID and int(v) > 0}
        base["updated_ts"] = float(raw.get("updated_ts") or 0)
        base["last_modified_by"] = str(raw.get("last_modified_by") or "user")
    except Exception:
        pass
    return base


def save_workspace_layout(
    layout: Dict[str, Any],
    *,
    actor: str = "user",
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Persist custom toolbar & floating panel layout to disk."""
    lp = get_workspace_layout_path(home)
    lp.parent.mkdir(parents=True, exist_ok=True)
    clean = _default_layout()
    if isinstance(layout.get("pinned_tools"), list):
        clean["pinned_tools"] = list(dict.fromkeys(str(t) for t in layout["pinned_tools"] if str(t) in _TOOL_BY_ID))
    if isinstance(layout.get("panels"), dict):
        for pid, pspec in clean["panels"].items():
            inc = layout["panels"].get(pid)
            if isinstance(inc, dict):
                if "visible" in inc:
                    pspec["visible"] = bool(inc["visible"])
                if "floating" in inc:
                    pspec["floating"] = bool(inc["floating"])
                if inc.get("area") in ("left", "right", "top", "bottom"):
                    pspec["area"] = str(inc["area"])
    if isinstance(layout.get("usage_counts"), dict):
        clean["usage_counts"] = {str(k): int(v) for k, v in layout["usage_counts"].items() if str(k) in _TOOL_BY_ID and int(v) > 0}
    clean["updated_ts"] = time.time()
    clean["last_modified_by"] = str(actor or "user")
    lp.write_text(json.dumps(clean, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return clean


def _resolve_tool_id(token: str) -> Optional[str]:
    """Resolve a tool ID or plain Chinese/English keyword to a canonical tool ID."""
    q = str(token or "").strip().lower()
    if not q:
        return None
    if q in _TOOL_BY_ID:
        return q
    for t in WORKBENCH_TOOLS:
        if q == t["label"].lower() or q in t["label"].lower() or q in t["id"].lower():
            return t["id"]
    for t in WORKBENCH_TOOLS:
        if q in t["tip"].lower():
            return t["id"]
    return None


def _resolve_panel_id(token: str) -> Optional[str]:
    q = str(token or "").strip().lower()
    if not q:
        return None
    aliases = {
        "analysis": "analysis_dock",
        "info": "analysis_dock",
        "mw": "analysis_dock",
        "hrms": "analysis_dock",
        "分子信息": "analysis_dock",
        "分析": "analysis_dock",
        "tools": "custom_tools_dock",
        "custom": "custom_tools_dock",
        "常用工具": "custom_tools_dock",
        "工具栏": "custom_tools_dock",
        "layout": "layout_micro_dock",
        "align": "layout_micro_dock",
        "对齐": "layout_micro_dock",
        "对齐与微调": "layout_micro_dock",
        "props": "element_props_dock",
        "properties": "element_props_dock",
        "style": "element_props_dock",
        "属性": "element_props_dock",
        "元素属性": "element_props_dock",
        "样式": "element_props_dock",
    }
    if q in _PANEL_BY_ID:
        return q
    if q in aliases:
        return aliases[q]
    for p in FLOATING_PANELS:
        if q in p["title"].lower() or q in p["id"].lower():
            return p["id"]
    return None


def manage_ui_layout(
    action: str = "get",
    *,
    tool: Optional[Union[str, Sequence[str]]] = None,
    panel: Optional[str] = None,
    visible: Optional[bool] = None,
    floating: Optional[bool] = None,
    area: Optional[str] = None,
    actor: str = "ai",
    min_uses: int = 3,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Read or update the shared desktop toolbar & detachable floating panels (used by both Human UI & AI Agents)."""
    act = str(action or "get").strip().lower()
    lay = load_workspace_layout(home)

    if act == "list_tools":
        return {
            "ok": True,
            "tools": [
                {
                    "id": t["id"],
                    "label": t["label"],
                    "category": t["category"],
                    "tip": t["tip"],
                    "pinned": t["id"] in lay["pinned_tools"],
                    "uses": int(lay["usage_counts"].get(t["id"], 0)),
                }
                for t in WORKBENCH_TOOLS
            ],
            "panels": [
                {
                    "id": p["id"],
                    "title": p["title"],
                    "tip": p["tip"],
                    **lay["panels"][p["id"]],
                }
                for p in FLOATING_PANELS
            ],
        }

    if act == "get":
        return {
            "ok": True,
            "layout_path": str(get_workspace_layout_path(home)),
            "pinned_tools": [
                {"id": tid, "label": _TOOL_BY_ID[tid]["label"], "category": _TOOL_BY_ID[tid]["category"]}
                for tid in lay["pinned_tools"]
                if tid in _TOOL_BY_ID
            ],
            "panels": {
                pid: {"title": _PANEL_BY_ID[pid]["title"], **ps}
                for pid, ps in lay["panels"].items()
                if pid in _PANEL_BY_ID
            },
            "last_modified_by": lay.get("last_modified_by", "default"),
        }

    if act == "pin":
        raw_list = [tool] if isinstance(tool, str) else list(tool or [])
        added: List[str] = []
        unknown: List[str] = []
        for tk in raw_list:
            tid = _resolve_tool_id(str(tk))
            if tid is None:
                unknown.append(str(tk))
                continue
            if tid not in lay["pinned_tools"]:
                lay["pinned_tools"].append(tid)
                added.append(tid)
        if not added and unknown:
            return {
                "ok": False,
                "error": f"未找到工具：{', '.join(unknown)}。可调用 action='list_tools' 查看全部可放进界面上的工具。",
            }
        # Auto-show the custom tools dock when pinning a tool so the user sees it right away
        if added:
            lay["panels"]["custom_tools_dock"]["visible"] = True
        saved = save_workspace_layout(lay, actor=actor, home=home)
        return {
            "ok": True,
            "action": "pin",
            "added": [{"id": t, "label": _TOOL_BY_ID[t]["label"]} for t in added],
            "pinned_tools": saved["pinned_tools"],
            "custom_tools_visible": saved["panels"]["custom_tools_dock"]["visible"],
        }

    if act == "unpin":
        raw_list = [tool] if isinstance(tool, str) else list(tool or [])
        removed: List[str] = []
        for tk in raw_list:
            tid = _resolve_tool_id(str(tk))
            if tid and tid in lay["pinned_tools"]:
                lay["pinned_tools"].remove(tid)
                removed.append(tid)
        saved = save_workspace_layout(lay, actor=actor, home=home)
        return {
            "ok": True,
            "action": "unpin",
            "removed": [{"id": t, "label": _TOOL_BY_ID[t]["label"]} for t in removed],
            "pinned_tools": saved["pinned_tools"],
        }

    if act == "set_panel":
        pid = _resolve_panel_id(str(panel or ""))
        if pid is None:
            return {
                "ok": False,
                "error": f"未找到面板「{panel}」。可用面板：analysis_dock（分子信息）、custom_tools_dock（常用工具）、layout_micro_dock（对齐与微调）。",
            }
        ps = lay["panels"][pid]
        if visible is not None:
            ps["visible"] = bool(visible)
        if floating is not None:
            ps["floating"] = bool(floating)
        if area in ("left", "right", "top", "bottom"):
            ps["area"] = str(area)
        saved = save_workspace_layout(lay, actor=actor, home=home)
        return {
            "ok": True,
            "action": "set_panel",
            "panel": pid,
            "title": _PANEL_BY_ID[pid]["title"],
            **saved["panels"][pid],
        }

    if act == "record_use":
        tid = _resolve_tool_id(str(tool or ""))
        if tid is None:
            return {"ok": False, "error": f"Unknown tool: {tool}"}
        lay["usage_counts"][tid] = int(lay["usage_counts"].get(tid, 0)) + 1
        saved = save_workspace_layout(lay, actor=actor, home=home)
        cnt = saved["usage_counts"][tid]
        suggest = (tid not in saved["pinned_tools"]) and (cnt >= max(1, int(min_uses)))
        return {
            "ok": True,
            "tool": tid,
            "label": _TOOL_BY_ID[tid]["label"],
            "uses": cnt,
            "suggest_pin": suggest,
            "message": f"你最近用了 {cnt} 次「{_TOOL_BY_ID[tid]['label']}」，可以直接放到常用工具栏里。" if suggest else "",
        }

    if act == "suggest_pins":
        thresh = max(1, int(min_uses))
        cands = [
            {
                "id": tid,
                "label": _TOOL_BY_ID[tid]["label"],
                "category": _TOOL_BY_ID[tid]["category"],
                "uses": cnt,
            }
            for tid, cnt in sorted(lay["usage_counts"].items(), key=lambda kv: -kv[1])
            if tid not in lay["pinned_tools"] and cnt >= thresh and tid in _TOOL_BY_ID
        ]
        return {"ok": True, "candidates": cands}

    if act == "reset":
        saved = save_workspace_layout(_default_layout(), actor=actor, home=home)
        return {"ok": True, "action": "reset", "pinned_tools": saved["pinned_tools"]}

    raise ValueError(f"Unknown ui_layout action '{action}'. Use get/list_tools/pin/unpin/set_panel/record_use/suggest_pins/reset.")
