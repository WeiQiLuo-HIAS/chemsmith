# ChemSmith

**给 AI 用的 ChemDraw。** 免费开源的化学绘图软件，让你和 AI 在同一张矢量画布上共同工作。

> 独立开源项目（MIT 协议），与 ChemDraw® / Revvity 无官方关联，仅面向 `.cdx` / `.cdxml` 等公开格式实现双向互操作。

[English](README_EN.md) · [怎么装](#一怎么装) · [为什么选它](#二为什么需要-chemsmith) · [效果预览](#三平时科研能省哪些活) · [核心与开放插件壳](#四独立核心--开放插件薄壳) · [常见问题](#五常见问题)

<p align="center">
  <img src="docs/assets/desktop_workspace.png" alt="ChemSmith 实时矢量化学画板界面" width="96%"/>
</p>

---

## 一、怎么装

- **Windows（推荐，不懂代码直接用）**：打开本页右侧 [Releases](https://github.com/WeiQiLuo-HIAS/chemsmith/releases) 下载最新 `ChemSmith_Setup_xxx.exe` 双击安装（如果 Windows 弹出蓝色安全拦截提示，点「更多信息 → 仍要运行」）。打开软件后点顶部「连接 AI」，自动连上本机常见的 AI 客户端（DSH、Cursor、Claude、Antigravity、Codex），重启一次对应的 AI 软件即可直接说话画图。
- **其他 AI 客户端 / 自研框架 / 网页版**：点软件里的「连接 AI → 复制接入协议」（或运行 `cs adapter-kit`），把这份标准协议发给你的 Agent，它自己就能完成接入或写出适配插件壳；纯网页版 AI 也可以直接把右侧蓝色卡片拖进聊天窗。
- **macOS / Linux 或源码运行**：支持 Python 3.10+ 本地安装运行，具体命令见页底[开发者说明](#开发者安装cli-与开放协议)。

---

## 二、为什么需要 ChemSmith

在 AI 时代画化学反应式，常见的做法各有门槛：直接生成图片没法二次编辑；让模型手写脚本一次性拼 `.cdxml`，画歪一处往往就要整张重来；而通过 ChemScript 或第三方 Windows COM 桥接桌面 ChemDraw，不仅依赖付费正版授权，还会受限于宿主自动化接口（例如部分机理弯箭头、双向平衡箭头、聚合物属性与对象联动难以精细控制）。

**ChemSmith 走的是另一条路——为人和 AI 建一张完全独立、开源免费的共享化学画布：**

1. **人机共享同一张活画布，导师改图式的红笔体验**  
   AI 调用放分子、接基团、拉箭头、对齐、排表格等真实绘图动作，每一步实时画在你眼前。操作手感延续 ChemDraw 习惯（快捷键、滚轮上下翻页 + `Ctrl` 滚轮缩放、超大跨页画板、`Ctrl+C/V` 互通），随时可以接管拖分子、改原子、锁住满意区域，或拿红笔圈出局部让 AI 原地精修。
2. **结构化画布反馈，大幅降低对视觉模型的依赖**  
   画布维护统一键长基准与几何坐标反馈，每步操作都会返回对象位置与重叠检查结果，纯文本模型也能完成大部分常规反应路线与表格搭建；遇到复杂多步图或文献复刻时，仍建议结合预览或视觉模型复核细节。
3. **双向兼容 ChemDraw + 科研工作流闭环**  
   可读写 `.cdx` / `.cdxml`、导出可搜索的真矢量多页 `.pdf` / `.svg` / 高清 `.png`，并把课题组本地试剂库存（支持 X-MOL 表格导入）、严谨投料核算（绝不静默套用默认当量或漏算未解析缩写）与实验记录串联在同一张画布上。

---

## 三、平时科研能省哪些活

- **反应路线、机理图与催化循环**：支持多步反应、分叉路线、虚线过渡态方括号、单/双电子弯箭头和催化循环，前后步骤共用的核心骨架自动保持朝向一致。
- **原生矢量筛选表、严谨投料表与课题组试剂库存**：可在反应式下方生成可编辑的学术三线条件优化表；支持直接导入课题组 X-MOL 导出的 Excel 库存表建本地索引，供 AI 按需查 CAS 号与存放柜位而不占满上下文；实验投料表严格校验绑定当量与未解析缩写（缺当量或含未注册标签时明确提示并暂停对应质量/产率输出，绝不静默凑数），并支持导出文字可搜索的真矢量多页 PDF。
- **复杂立体骨架与糖化学**：内置常见立体桥环、椅式吡喃糖、寡糖拼装、保护基与基团缩写，左侧取代基自动镜像防倒写，条件里的上下标自动转成 ChemDraw 原生格式。
- **记住课题组画风与统一比例**：可把常用键长、配色、缩写和习惯保存在本地，插进论文或 16:9 组会 PPT 时保持整套图键长比例一致。

<table>
  <tr>
    <td align="center" width="50%">
      <img src="examples/06_catalytic_cycle.png" alt="催化循环示意图" width="100%"/><br/>
      <b>催化循环与贴边进出支箭</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/07_condition_table.png" alt="反应式与条件筛选三线表" width="100%"/><br/>
      <b>反应式 + 原生矢量条件优化表</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/09_halogen_migration.png" alt="多步路线与五元环过渡态" width="100%"/><br/>
      <b>多步反应与虚线五元环过渡态</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/02_lewis_x_trisaccharide.png" alt="Lewis X 寡糖椅式拼装" width="100%"/><br/>
      <b>复杂寡糖椅式构象拼装</b>
    </td>
  </tr>
</table>

---

## 四、独立核心 + 开放插件薄壳

ChemSmith 采用**独立本地核心 + 宿主插件薄壳**的设计：我们专注把本地化学画布、ChemDraw 编解码与计算核心做扎实，不对市面上每一款客户端逐家硬写适配代码。

- 常见桌面 AI 客户端（DSH、Cursor、Claude、Antigravity、Codex）提供开箱自动连接；
- 其他任意 Agent 或自研 Harness，只需要在软件里点「连接 AI → 复制接入协议」（或运行 `cs adapter-kit`），就能拿到包含本机真实路径、标准 MCP 配置和 `app-rpc` 契约的自包含说明，直接交给你的 Agent 即可接入或生成适配薄壳（仓库内 [shells/ADAPTER_KIT.md](shells/ADAPTER_KIT.md) 同时附有 `shells/antigravity/` 和 `shells/dsh/` 两套参考实现）；
- 任何按协议发送心跳的自定义插件壳上线后，都会自动出现在软件的连接状态列表里。

<p align="center">
  <img src="docs/assets/ai_connect_dialog.png" alt="AI 连接管理与开放协议入口" width="460"/>
</p>

---

## 五、常见问题

- **软件自己带 AI 吗，要收费吗？**  
  ChemSmith 完全免费开源（MIT 协议），本身不内置大模型，连接的是你电脑里已经在用的 AI 助手。画图准确度与理解深度取决于你所接模型的强弱。
- **电脑里没装 ChemDraw 也能用吗？**  
  可以。ChemSmith 不依赖 ChemDraw 就能独立画出高清 `.png` / `.svg` 直接放进 Word 和 PPT，同时也会输出标准 `.cdx` / `.cdxml` 文件，发给装有 ChemDraw 的电脑就能双击继续改。
- **未发表的结构和实验数据会上传到服务器吗？**  
  不会。软件 100% 在本机离线运行，不包含任何作者服务器或云端采集；画图过程只经过你自己的 AI 对话。
- **画完能直接放进论文投稿吗？**  
  AI 擅长省掉重复排版和基础搭建，但复杂手性中心或少见取代基仍可能偶发画错。放进论文或答辩 PPT 前，请务必放大或在 ChemDraw 里亲眼核对一遍化学结构。
- **装完后让 AI 画图，画布没有反应怎么办？**  
  最常见的原因是装完没重启 AI 客户端。先把对应的 AI 软件彻底关闭再重新打开；如果还不行，点 ChemSmith 顶部的「连接 AI」检查状态并点一次重新连接。

---

## 开发者说明

*以下折叠内容面向开发者、命令行用户与自定义 Harness 接入者，普通同学不用展开。*

<details id="开发者安装cli-与开放协议">
<summary>开发者安装、MCP 配置、CLI 命令、Python API 与协议声明（点击展开）</summary>

### 1. 源码安装与本地测试

需要 Python 3.10+：

```bash
git clone https://github.com/WeiQiLuo-HIAS/chemsmith.git
cd chemsmith
pip install -e ".[all]"
```

本地自检：

```bash
python -X utf8 -m chemsmith mcp --selftest
python -X utf8 -m chemsmith adapter-kit
python -X utf8 -m unittest discover -s tests -p "test_*.py" -v
```

### 2. 标准 MCP 配置（支持全部 10 个工具与标准 ToolAnnotations）

如果使用独立安装包，直接用安装目录下的 `cs.exe`；源码环境使用虚拟环境 Python：

```json
{
  "mcpServers": {
    "chemsmith": {
      "command": "<PATH_TO_CS_OR_PYTHON>",
      "args": ["mcp"]
    }
  }
}
```

（源码环境下 `args` 为 `["-X", "utf8", "-m", "chemsmith", "mcp"]`。）

### 3. 常用 CLI 命令

```bash
cs studio                     # 打开桌面实时化学画板
cs integrate --status         # 检查本机常见 AI 客户端连接状态
cs adapter-kit                # 打印供第三方 Agent/Harness 自建插件壳的完整协议
cs guide                      # 打印给 Agent 看的精简操作指南
cs discover 催化循环          # 按意图查询可用原语与 JSON 范例
cs gesture - --doc rxn.csmith.json   # 通过标准动作流实时操作画布
cs app-rpc --json '{"action":"snapshot"}'  # 宿主插件薄壳 JSON 桥接接口
cs stoich --json-input '[{"name":"PhBr","smiles":"Brc1ccccc1","role":"limiting","mmol":1.0}]' --json
cs inventory import lab_reagents.xls --json      # 导入 X-MOL 库存表建本地索引
cs inventory check "Pd(PPh3)4" K2CO3 DMF --json  # 极低上下文批量查柜位与在库状态
```

### 4. 相关文档与协议

- 开放薄壳协议与参考外壳：[`shells/ADAPTER_KIT.md`](shells/ADAPTER_KIT.md) · [`shells/antigravity/`](shells/antigravity/) · [`shells/dsh/`](shells/dsh/)
- AI 接入说明与技能文档：[`AI_SETUP.md`](AI_SETUP.md) · [`SKILL.md`](SKILL.md)
- 自定义缩写与课题组样式包（内置 85 项标准缩写、含 `thesis_clean`）：[`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md)
- 常用 MCP 工具：`chem_draw`、`draw_workbench`、`chem_canvas`、`chem_stoich`、`chem_inventory`、`chem_verify`、`chem_read`、`chem_catalog`、`normalize_cdxml`
- 更新日志：[`CHANGELOG.md`](CHANGELOG.md)
- 开源协议与商标声明：本项目采用 MIT License（[LICENSE](LICENSE)）。ChemDraw® 为 Revvity Signals Software, Inc. 的注册商标；ChemSmith 与 Revvity 无任何官方关联，仅面向公开文件交换格式实现互操作。

</details>
