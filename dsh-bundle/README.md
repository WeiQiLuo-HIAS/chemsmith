# ChemSmith for DeepSeek Harness (DSH)

> **一键安装推荐**：如果你从「DSH 插件市场」安装 `chemsmith`，市场会自动执行仓库根目录的 [`install.ps1`](../install.ps1) / [`install.sh`](../install.sh) 在 `~/.dsh/chemsmith/` 完成全套部署（卸载用 [`uninstall.ps1`](../uninstall.ps1) / [`uninstall.sh`](../uninstall.sh)）。下面方式适合在本地克隆后手动挂载 `dsh-bundle`。

完整新手引导与 AI 自动安装剧本请见仓库根目录的 [`AI_SETUP.md`](../AI_SETUP.md) 与 [`SKILL.md`](../SKILL.md)。

## 方式 A：命令行快速安装

> **完整安装提示**：如果你希望同时将 [`SKILL.md`](../SKILL.md) 与 [`AI_SETUP.md`](../AI_SETUP.md) 一并部署到 `~/.dsh/skills/chemsmith/` 并自动复用 DSH 自带 Python 3.12，推荐直接运行仓库根目录的 [`install.ps1`](../install.ps1)（Windows）或 [`install.sh`](../install.sh)（macOS/Linux）。下面命令仅适合手动挂载 `dsh-bundle`：

```bash
pip install "chemsmith[all] @ git+https://github.com/WeiQiLuo-HIAS/chemsmith.git"
dsh plugin add "github:WeiQiLuo-HIAS/chemsmith#path:dsh-bundle"
# 或在本地克隆仓库根目录运行：
# pip install -e ".[all]" && dsh plugin add "./dsh-bundle"
```

如果你使用的是**独立虚拟环境**（`chemsmith-mcp` 不在系统全局 `PATH` 中），请在启动 DSH 前设置下面两个环境变量指向该虚拟环境中的 Python：

- **macOS / Linux**：
  ```bash
  export CHEMSMITH_MCP_COMMAND="/path/to/.chemsmith-venv/bin/python"
  export CHEMSMITH_MCP_ARGS="-X utf8 -m chemsmith mcp"
  ```
- **Windows PowerShell**：
  ```powershell
  $env:CHEMSMITH_MCP_COMMAND = "C:\path\to\.chemsmith-venv\Scripts\python.exe"
  $env:CHEMSMITH_MCP_ARGS = "-X utf8 -m chemsmith mcp"
  # 如需永久生效（重开 DSH 后自动读取）：
  setx CHEMSMITH_MCP_COMMAND "C:\path\to\.chemsmith-venv\Scripts\python.exe"
  setx CHEMSMITH_MCP_ARGS "-X utf8 -m chemsmith mcp"
  ```

安装完成后，**彻底关闭并重新打开一次 DSH 桌面端**生效。

## 方式 B：直接对 DSH 说一句话（新手推荐）

把下面这句话复制发给电脑端 DSH：

> 请帮我安装 ChemSmith 化学作图插件（`https://github.com/WeiQiLuo-HIAS/chemsmith`）：请按仓库里的 `AI_SETUP.md` 和 `SKILL.md` 优先运行根目录一键脚本 `install.ps1`（Mac/Linux 运行 `install.sh`）复用 DSH 自带 Python 完成安装、部署技能文档并跑通 `chemsmith mcp --selftest`，自检通过后带我画第一张图。

挂载成功后，模型侧即可直接调用 7 大 MCP 工具（配套防绕过作图规范见 [`rules/chemsmith-anti-bypass.md`](rules/chemsmith-anti-bypass.md)）：
- `mcp__chemsmith__chem_draw`（绘制 `.cdxml` / `.cdx` / `.svg` / `.png` 并自动过化学结构与几何碰撞质检，支持固定宽隐形白框、`PoseSeed` 反应链锁姿、`standard_acs` / `rsc` / `angew` / `thesis_clean` / `thesis_minimal` / `presentation` / `custom` 预设）
- `mcp__chemsmith__draw_workbench`（执行 Agent-Native ChemDraw 活画板操作 `stamp`/`clone`/`markush`/`attach`/`flip_h`/`step`/`parallel_2`/`bracket`/`divider`/`align`/`distribute`，支持 `paper` / `thesis_a4` / `slide_16_9` 预设与固定宽隐形白框导出 `.cdxml`/`.cdx`/`.png`/`.svg`）
- `mcp__chemsmith__chem_verify`（校验结构或已有 `.cdxml`）
- `mcp__chemsmith__chem_read`（从 `.cdxml` 反读结构、SMILES 与化学式）
- `mcp__chemsmith__chem_catalog`（查看支持的期刊样式、37 套注册环模板、81 个标准缩写、16 种排版场景、`starters` 快捷卡与 5 大设计剧本含 `lab_notebook`）
- `mcp__chemsmith__chem_stoich`（纯本地 RDKit 化学计量与产率计算：自动核算分子式、MW、`exact_mass`、4 位小数 `hrms` 加合离子、当量、`mol%`、投料质量/体积、理论产量与实际收率）
- `mcp__chemsmith__normalize_cdxml`（一键规范化清洗外部桌面 ChemDraw `.cdx`/`.cdxml` 文件：去装饰外框保留小内框、统一纯黑文字与 Arial 字体、按目标键长等比缩放、紧致裁边并导出 `.cdxml`/`.cdx`/`.svg`/`.png`）

## 与 `dsh-exoskeleton`（DSH 外骨骼工作台 / `workbench-v2`）与 `ShellMind` 生态联动

- ChemSmith 在单窗口 DSH 下可 100% 独立运行；
- 当本机同时安装有 [`dsh-exoskeleton`](https://github.com/WeiQiLuo-HIAS/dsh-exoskeleton)（存在 `~/.dsh/workbench-v2`，参见 [在线文档](https://weiqiluo-hias.github.io/dsh-exoskeleton/)）时，`install.ps1` / `install.sh` 会自动将 [`chemsmith-exoskeleton.mjs`](chemsmith-exoskeleton.mjs) 部署为 `~/.dsh/workbench-v2/parts/chemsmith.mjs`，注册 `worker.chem` 化学画师工位（含 `mcp__chemsmith__chem_stoich` 权限）、`wb_chem_verify` 双阀/灯箱预览工具，以及 **`wb_chem_notebook_archive`** 实验记录本一键归档工具（按 `lab_notebook/<YYYY-MM-DD>_<EXP_ID>/` 整理 `.cdxml`/`.cdx`/`.png`/`.svg`、`stoichiometry.json` 与 `record.md` 并挂载 `/preview` 卡片），天然承接来自手机伴侣 [`ShellMind`](https://github.com/WeiQiLuo-HIAS/ShellMind) 拍摄上传的实验台草稿照片；卸载时由 `uninstall.ps1` / `uninstall.sh` 一并清理。
