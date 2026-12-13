# ChemSmith 安装与配置指南（AI_SETUP.md）

> **平台说明**：ChemSmith 是本地运行的电脑端插件。如果当前对话环境没有本地终端或文件读写能力（例如手机 DeepSeek App 或网页版聊天窗口），请直接告知用户将 `https://github.com/WeiQiLuo-HIAS/chemsmith` 转到电脑上的 **DeepSeek Harness（DSH）桌面端**、Cursor、Claude Code 或 Antigravity 中再执行安装。

---

## 第 1 步：在 DSH 桌面端一键安装（推荐首选，适合所有模型）

> **重要提示（请优先使用内置脚本，不要自己从头下载 Python 或手动拼安装命令）：**
> 1. **DSH 桌面端已内置 Python 3.12**（Windows 默认位于 `%USERPROFILE%\.dsh\dsh-runtimes\dsh-primary-runtime\dependencies\python\python.exe`）。仓库根目录的一键脚本会自动复用它或系统已有 Python，**不需要重新安装 Python**。
> 2. 如果用户电脑里已经有一个装好 `rdkit` 的 Python / conda 环境，可直接把路径传给脚本的 `-PythonExe`（或 `--python`），无需重复下载大包。

### 1.1 获取代码

```bash
git clone https://github.com/WeiQiLuo-HIAS/chemsmith.git
cd chemsmith
```

如果网络无法 `git clone`，请让用户在 GitHub 页面右上角点 **`<> Code -> Download ZIP`** 下载并解压，然后在解压目录运行下面脚本。

### 1.2 运行一键安装脚本

- **Windows（PowerShell）**：
  ```powershell
  powershell -NoProfile -ExecutionPolicy Bypass -File .\install.ps1
  # 如需指定已有包含 rdkit 的 Python：
  # powershell -NoProfile -ExecutionPolicy Bypass -File .\install.ps1 -PythonExe "C:\path\to\python.exe"
  ```
- **macOS / Linux**：
  ```bash
  bash ./install.sh
  # 如需指定已有 Python：
  # bash ./install.sh --python /path/to/python3
  ```

脚本会自动完成以下全部工作：
1. 自动查找系统 Python 3.10+ 或 DSH 桌面端自带的 Python 3.12（`~/.dsh/dsh-runtimes/`）；
2. 校验 DSH profile 目录，并在 `~/.dsh/chemsmith/venv` 建立隔离虚拟环境；
3. 检测是否已预装依赖（已具备则 `--no-deps` 秒装）；否则由安装器 v2 先做 **1.5 秒镜像测速**，并在访问清华源/阿里云源时设置 `NO_PROXY="*"` 彻底绕过系统代理直连（回退官方 PyPI），每步 `--prefer-binary --timeout 20 --retries 1` 且带 **180 秒总超时自动切源** 安装 `.[all]`（含 `mcp>=1.0.0,<2.0.0` 兼容锁定）；
4. 复制 [`SKILL.md`](SKILL.md) 与 [`AI_SETUP.md`](AI_SETUP.md) 至 `~/.dsh/skills/chemsmith/`、示例配方至 `~/.dsh/chemsmith/examples/`；若检测到已安装 `~/.dsh/workbench-v2`（`dsh-exoskeleton` / DSH 外骨骼工作台），同步部署 `workbench-v2/parts/chemsmith.mjs` 联动桥接（未安装时不会创建 `workbench-v2` 目录）；
5. 自动将 `chemsmith` MCP 条目幂等写入 DSH profile 的 `cordis.patch.yml`，并跑完 `packs` 与 `mcp --selftest`（含 6 大工具 `chem_draw`/`chem_verify`/`chem_read`/`chem_catalog`/`chem_stoich`/`normalize_cdxml` 全链路自检 + 真实 stdio JSON-RPC `initialize`/`tools/list` 握手验证）。

---

## 第 2 步：其他桌面 AI 客户端或手工配置（Claude Code / Cursor / Codex / Antigravity）

如果用户使用的不是 DSH 桌面端，可以手工安装虚拟环境并配置 MCP：

```bash
python -m venv ~/.chemsmith-venv
<VENV_PYTHON> -X utf8 -m pip install -e ".[all]"
```

然后在客户端的 `mcpServers` 中加入：

```json
{
  "mcpServers": {
    "chemsmith": {
      "command": "<VENV_PYTHON>",
      "args": ["-X", "utf8", "-m", "chemsmith", "mcp"],
      "env": {
        "PYTHONPATH": "<REPO_PATH>/src"
      }
    }
  }
}
```

- **CLI 兜底模式**：如果当前客户端暂不支持挂载 MCP，也可直接用命令出图：
  ```bash
  <VENV_PYTHON> -X utf8 -m chemsmith render <recipe.yml> -o <out.cdxml>
  ```
- **自检命令**（`packs` 应输出 `"abbreviation_count": 74`，`mcp --selftest` 应输出 `"ok": true` 与 `"mcp_ok": true`）：
  ```bash
  <VENV_PYTHON> -X utf8 -m chemsmith packs
  <VENV_PYTHON> -X utf8 -m chemsmith mcp --selftest
  <VENV_PYTHON> -X utf8 -m chemsmith render examples/01_glucopyranose_chair.yml -o <TEMP_DIR>/smoke.cdxml --json
  ```

---

## 第 3 步：常见网络与环境排查

| 现象 / 原因 | 解决方法 |
| :--- | :--- |
| **开着 VPN 时卡在清华/阿里云镜像站** | Windows 下开着 Clash/V2Ray 时代理写死在系统注册表里，不设 `NO_PROXY="*"` 会导致 `pip` 依然绕道国外节点下 `rdkit`（60 MB）而卡死。`install.ps1` / `install.sh`（v2）会自动测速并设 `NO_PROXY="*"` 直连镜像且带 180 秒总超时切源。如手工运行 `pip`，Windows 请务必先执行 `$env:NO_PROXY="*"; $env:no_proxy="*"`，再带 `--prefer-binary --timeout 20 --retries 1` 安装。 |
| **电脑没有装过 Python** | 使用 DSH 桌面端时**无需单独安装 Python**，`install.ps1` / `install.sh` 会自动复用 `~/.dsh/dsh-runtimes/` 里的 Python 3.12。非 DSH 环境请从 python.org 安装 Python 3.11+。 |
| **`ModuleNotFoundError: yaml / PIL / mcp`** | 安装时漏掉了 `[all]` 可选依赖，重新运行 `pip install -e ".[all]"` 或直接运行 `install.ps1`。 |
| **Windows 中文路径或希腊字母编码异常** | 运行命令与 MCP `args` 均加上 `-X utf8`。 |
| **重启 DSH 后插件工具未出现** | 确认 `~/.dsh/profiles/<profile>/cordis.patch.yml` 中已写入 `chemsmith` 条目（脚本会自动写入，手动安装需设 `CHEMSMITH_MCP_COMMAND` 指向 venv Python），然后彻底关闭并重开 DSH。 |

---

## 第 4 步：安装完成后的用户引导（建议回复内容）

全部自检通过后，可以用简明中文向用户反馈，避免输出大段终端日志：

1. **确认结果**：ChemSmith 已安装通过自检，可生成 ChemDraw 可编辑 `.cdxml` 与高清 `.png` / `.svg`。
2. **重启提示**：提醒用户**彻底关闭并重新打开一次 DSH**（如为 CLI 直调模式可直接出图）。
3. **快速开始提问**（用户已给明结构或明确版式时走 **Fast-Lane 极速直出**；若用户只给了一句话大意，先调 `chem_catalog(section="playbooks", genre=...)` 用 2～3 个纯化学问题确认核心叙事，不要询问颜色/像素）：
   - 想画哪类图（机理与催化循环 `mechanism` / 对照验证实验 `control_experiments` / 条件筛选对照表 `condition_screening` / 底物范围 `substrate_scope` / 实验记录本照片归档 `lab_notebook` / 糖化学或文献重绘）？
   - 打算怎么提供分子（ChemDraw `Edit -> Copy As -> SMILES` / 文献截图或手绘实验台草稿照片 / 手机 `ShellMind` 传图 / 现有 `.cdxml` / 中文描述）？
   - 偏好哪种期刊或论文风格（`ACS` / `RSC` / `Angew` / `thesis_minimal` 纯化学极简黑白论文样式 / `thesis_clean` 论文紧致无框三线表与标准黑白记录本配图风格 / `presentation` 大字号组会汇报样式）？
4. **科研核对提醒**：提醒用户出图与计量核算后在 ChemDraw 或 `record.md` 中核对一次手性构型、箭头指向、投料量与产率。

日常画图、外部 `.cdx`/`.cdxml` 规范化清洗与实验记录本归档规则（含 Fast-Lane 与 Mentor 模式路由、5 大 Playbooks、`chem_stoich` 化学计量核算、`normalize_cdxml` / `chemsmith normalize` / `normalize_external_cdxml` 纯 Python 二进制 `.cdx` 编解码与一键去外框/纯黑文字/统一 Arial 保留 Symbol 与中文/按目标键长缩放/紧致裁边、双通道 `lab_notebook/<YYYY-MM-DD>_<EXP_ID>/` 归档、`thesis_minimal` 纯化学极简论文模式——`a)/b)` 简洁面板标、无外框无中心标题纯黑催化循环并支持 `box`/`show_center_title` 局部覆写、黑白三线条件表与底物谱、`thesis_clean` 紧致画布与 `presentation` 大字号汇报样式、`style_role: "failed_target"` 失败底物灰化弱显、三线表对齐与自动折行脚注/单糖及二糖多环质心中心线与行/网格共享标题基线、`center_last_row` 末行居中、纵向多面板 `(a)/(b)` 默认左对齐、多行折行及汇聚式 `convergent_branch` T 型分支路线/极简底物谱 `col_span=2` 混排与手性圆角图例/饱满近圆形催化循环与自动换行催化剂方框 `max_box_width_bl` 及贴边文献级进出支箭与 `>= 8.8 pt` 文字避让、NOESY 负曲率外侧标注、桌面版 ChemDraw 环双键严格锁内与 `ring_double_bond_outside`/`text_overflows_page` 门控、对称酸酐正 `120°` 羰基与正立苯环、自动 3D 金刚烷与 IUPAC 甾体骨架、严格竖直 `C1` 轴向键与通用 `C2` 左下锁定 `118°`、正宗 `60°` 侧壁 `1.000 BL` `4H3`/`3H4`/`4H5`/`5H4` 吡喃半椅（恢复平齐 `C2→C1` `WedgeEnd` 无锯齿台阶）与 `E3`/`3E`/`[3.3.0]` 呋喃氧鎓信封模板（共 29 套注册环模板，涵盖六大文献氧鎓构象家族 `chair`/`4E`/`4H3_generic`/`4H3_sideon`/`3H4_sideon`/`B25` 与通用截断 Haworth `generic_haworth`）、原生 ChemDraw `sShaded` 渐变取代基彩球 `substituent_spheres` 与圆角图例 `substituent_legend`、左侧基团自动镜像翻转与 `wrong_side_group_label` 门控、外部 CDXML 化学式自动下标与无箭头线段 `ArrowheadHead="None"` 正确渲染、`PTFAI` 供体默认外展反式 `E` 构象、波浪键杂原子避让裁剪、催化循环左右外侧分子等高对称、二糖均一糖苷键长、`anomeric_h: true` 显式异头氢、未指定 `α/β` 异头碳自动波浪键与未指定 `C=N` `E`/`Z` 兼容、`L-Rhap`/`L-Fucp` 自动 `1C4` 椅式、直立 `0°` 零交叉 `(1→6)` 二糖拼装（平面 `2,3-O-isopropylidene` 呋喃糖始终保持缩丙酮清爽朝下零穿叉）、外侧 `-CH2-X` 支链向右折线舒展、零交叉文献级 `[3.3.0]` / `3E` 呋喃氧鎓信封（`C4-O4+` 水平后边、`C2-C1` 水平粗体前边、`C3->C2` 陡楔、`2,3-`缩丙酮居左上外侧与 `5,6-`缩丙酮直立 `C4` 上方）、对称 `Ph2P(O)H` 与 `180°` 共线内炔、`BondIR.display`、`align_common_core`、`equal_width`/`equal_height`、`slide_frame.title`、`"retro"`/`"no_go"` 箭头）、扁平化 MCP 填空参数及 11 个参考模板索引（`01`～`11`，含 `examples/11_fe_cl_migration_cycle.yml`）请见根目录 [`SKILL.md`](SKILL.md)，版本变更记录见 [`CHANGELOG.md`](CHANGELOG.md)。
