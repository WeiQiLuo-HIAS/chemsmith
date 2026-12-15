# ChemSmith — 用大白话就能画的化学科研作图助手

[English](README_EN.md) · [1 分钟装好](#一1-分钟装好--怎么开始用) · [纯小白避坑指南](docs/BEGINNER_GUIDE_ZH.md) · [常见问题](#四常见问题) · [更新日志](CHANGELOG.md)

ChemSmith 是一款免费开源、完全运行在自己电脑上的化学科研画图与投料计算工具。装在电脑端 [DeepSeek Harness（DSH）](https://github.com/deepseek-ai/deepseek-harness)（或 Cursor、Claude Code、Windsurf、Codex、Antigravity）里，平时像和同门聊天一样说出分子、反应条件或传一张草图，就能直接生成高清 `.png` / `.svg` 图片和 ChemDraw 双击可改的 `.cdxml` / `.cdx` 文件，还能顺手算好分子式、投料表和高分辨质谱理论值。

> 第一次用 GitHub 也能 1 分钟装好：把下面这句话直接复制发给你电脑里的 DeepSeek Harness（DSH）或桌面端 AI 助手，它会自动装完并带你画出第一张图。

```text
请帮我把 https://github.com/WeiQiLuo-HIAS/chemsmith 安装成电脑端插件，自检通过后用大白话告诉我结果，并带我画第一张化学图。
```

也可以在电脑版 DSH 里打开「设置 → 插件市场」，搜索 `chemsmith` 点一下「安装」。手机上的 DeepSeek App 或网页版聊天无法安装本地插件，也不能往电脑里存文件；如果你现在正用手机看这一页，可以把本页链接发给自己，回到电脑桌面端再安装。

---

## 装完不用翻长教程，不懂直接问对话框里的 AI

用这个工具不需要学编程，不需要背任何专业指令，电脑里没装 ChemDraw 也能正常出高清图片插进 Word 和 PPT。装好之后不管想知道怎么报结构、怎么改字号颜色、怎么把几张图调成一样大的键长，还是想把生成的图片存到桌面，直接用日常话问对话框里的 AI 就行，它会一步步带你做或者直接替你改好。

所有画图排版与化学计算全部在你自己电脑本地完成，不经过任何作者服务器，未发表的实验数据不会外传。

---

## 一、1 分钟装好 & 怎么开始用

1. 确认用对了软件：在 Windows、macOS 或 Linux 电脑上打开桌面版 DeepSeek Harness（DSH）（或者 Cursor、Claude Code、Codex、Antigravity 等支持本地插件的电脑端软件）。
2. 把上面那句安装提示发给 AI，或在 DSH 插件市场搜 `chemsmith` 点安装。第一次安装需要下载本地化学计算库，通常 1 到 5 分钟；中途如果电脑弹出允许运行脚本的提示，点同意即可。
3. 装完看到提示成功后，把电脑端 DSH 彻底关闭再重新打开一次，工具就会生效。
4. 开始画图时，不用自己硬敲化学编码，下面 4 种办法哪种顺手用哪种：
   - 从 ChemDraw 里选中结构，点顶部菜单 `Edit -> Copy As -> SMILES`，回来直接粘贴给 AI（最准）；
   - 把文献截图、师兄 PPT 里的老图，或者你在实验记录本上手画的反应路线拍照直接拖进对话框，让 AI 照着重画成干净的论文图；
   - 把课题组已有的 `.cdx` 或 `.cdxml` 文件发给 AI，让它统一字体、键长、去掉多余边框，或者接着里面的分子继续补画；
   - 直接用中文说出骨架和保护基（例如「α-D-吡喃葡萄糖，2 位是 OBz，4,6 位苄叉保护」或「1,4-溴迁移经过五元环过渡态」）。

只给出一个模糊想法也没关系（比如只说「帮我画个催化循环」或「做个条件筛选表」），AI 会用两三个纯化学问题跟你确认重点，不会甩一堆专业参数出来。

---

## 二、平时做科研能帮你省下哪些活

1. 反应路线、机理图与催化循环
   支持多步串联反应、分叉路线、平行双路径对比、虚线过渡态、单电子鱼钩弯箭头、不发生反应的叉号箭头、逆合成双线箭头，以及近圆形催化循环。前后步骤里没变的核心骨架会自动保持同一个朝向，不会画歪或乱转。

2. ChemDraw 原生矢量条件筛选表
   不用在 Word 里辛苦拼表格了。可以直接把上方的反应式和下方的条件优化表一整张画成 ChemDraw 原生可编辑矢量图，支持学术三线表和浅灰表头，超过 10 条条件会自动用竖虚线分成左右双栏，最优条件行自动加粗浅色高亮，底部脚注按表宽自动折行，双击进 ChemDraw 每个字每根线都能单独再调。

3. 统一键长比例，插进 Word 和 PPT 不变形
   不管是单个小分子的窄图，还是三四步的长反应宽图，都可以按统一的学位论文宽度或 16:9 幻灯片画幅居中加隐形白框导出。插进论文或组会 PPT 后，所有图片的印刷键长大小一致，双击进 ChemDraw 微调也不会突然缩放跑偏。

4. 复杂立体骨架、糖化学与常见缩写
   内置 37 套标准立体骨架和 81 种常见化学保护基与基团缩写，涵盖吡喃糖椅式（含真 3D 水平翻面不变构型）、双丙叉半乳糖经典平面立体六边形画法、6 类文献常见糖氧鎓离子、双环 `[3.3.0]` 呋喃氧鎓、降冰片烷、双环 `[2.2.2]` 辛烷、金刚烷、甾体四环、二糖/寡糖拼装以及对称酸酐完整画法或 `(ArCO)₂O` 括号简写。左侧基团自动镜像防倒写（如 `BnO-`、`F₃C-`、`O₂N-`），反应条件里的上下标和希腊字母直接转为 ChemDraw 原生格式不乱码。课题组有专属配体缩写或配色，也可以按 [零代码自定义扩展包指南](docs/CUSTOM_PACKS.md) 自己加。

5. 记住你们课题组的画风，越用越顺手
   画完的每张图都可以顺手存一份可随时再改的画布存档。之后你对字号、失败底物置灰、甲基标注等做的微调，都可以顺便写一句「为什么要这样改」存在自己电脑里；下次换新对话、哪怕用轻量化小模型画新图，ChemSmith 也会自动沿用你们组的习惯（所有记录只保存在你本地电脑）。

6. 旧 ChemDraw 图一键整理 & 本地算投料与高分辨质谱
   把以前画乱的老 `.cdx` / `.cdxml` 文件拖进来，可以一键去掉多余外框、统一纯黑字体和标准键长。输入底物和当量，还能在本地直接算出分子式、分子量、投料质量/体积、产率，以及精确到小数点后四位的常见高分辨质谱加合离子理论值（`[M+H]⁺`、`[M+Na]⁺`、`[M+NH₄]⁺`、`[M-H]⁻`、`[M+Cl]⁻`）。

不适合的场景：蛋白大分子晶体结构或静电势面建议继续用 PyMOL / ChimeraX；极不规则的多核金属簇和谱图自动解析目前也不在范围内。

---

## 三、实拍效果预览（以下图片均由 ChemSmith 直接生成）

<table>
  <tr>
    <td align="center" width="50%">
      <img src="examples/01_glucopyranose_chair.png" alt="α-D-吡喃葡萄糖椅式构象" width="100%"/><br/>
      <b>01 · α-D-吡喃葡萄糖椅式构象</b><br/>
      <sub>标准椅式糖环立体构型与基团自动避让</sub>
    </td>
    <td align="center" width="50%">
      <img src="examples/02_lewis_x_trisaccharide.png" alt="Lewis X 三糖结构" width="100%"/><br/>
      <b>02 · 复杂寡糖拼装（Lewis X 三糖）</b><br/>
      <sub>多糖环连接与常见糖保护基自动展开</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/03_bicyclic_330_orbital.png" alt="[3.3.0] 双环轨道与亲核进攻" width="100%"/><br/>
      <b>03 · 双环轨道与亲核进攻弯箭头</b><br/>
      <sub>支持轨道示意图及指向键或原子的弯箭头</sub>
    </td>
    <td align="center" width="50%">
      <img src="examples/04_orthoester_oxocarbenium_eq.png" alt="1,2-原酸酯与氧鎓离子平衡" width="100%"/><br/>
      <b>04 · 1,2-原酸酯 ⇌ 氧鎓离子平衡卡片</b><br/>
      <sub>双色对比卡片与清晰平衡箭头</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/05_three_line_scope_balls.png" alt="三行底物范围对比与单糖球标" width="100%"/><br/>
      <b>05 · 三行底物范围 + 单糖彩球标记</b><br/>
      <sub>支持彩色单糖球标与多行笔直对齐</sub>
    </td>
    <td align="center" width="50%">
      <img src="examples/06_catalytic_cycle.png" alt="催化循环示意图" width="100%"/><br/>
      <b>06 · 催化循环图</b><br/>
      <sub>多步循环中间体、弧形箭头与贴边进出支箭</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/07_condition_table.png" alt="反应条件筛选对比表" width="100%"/><br/>
      <b>07 · 反应条件优化对照表</b><br/>
      <sub>反应式搭配整齐的条件与产率三线表</sub>
    </td>
    <td align="center" width="50%">
      <img src="examples/08_markush_pon_divergent.png" alt="Markush 括号与分叉路线" width="100%"/><br/>
      <b>08 · 重复单元括号与分叉反应</b><br/>
      <sub>支持通用保护基括号与同底物多方向转化</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/09_halogen_migration.png" alt="1,4-溴卤素迁移虚线过渡态" width="100%"/><br/>
      <b>09 · 卤素迁移（1,4-Br 迁移机理）</b><br/>
      <sub>支持虚线部分成键/断键的五元环过渡态</sub>
    </td>
    <td align="center" width="50%">
      <img src="examples/10_amino_migration_smiles.png" alt="氨基迁移与 Smiles 重排" width="100%"/><br/>
      <b>10 · 氨基迁移（Smiles 重排过渡态）</b><br/>
      <sub>支持虚线螺环过渡态与构型反转标注</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/11_fe_cl_migration_cycle.png" alt="可见光铁催化 1,2-Cl 迁移与叠氮化循环" width="100%"/><br/>
      <b>11 · 铁催化 1,2-Cl 迁移 / 双叠氮化循环</b><br/>
      <sub>骨架自动对齐、克制配色与迁移位点单点高亮</sub>
    </td>
    <td align="center" width="50%">
      <sub>更多直接可复制修改的提问范例与新手避坑说明，见 <a href="docs/BEGINNER_GUIDE_ZH.md">纯小白图文指南</a>。</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="src/chemsmith/assets/gallery/gallery_sugar_intermediates.png" alt="内置模板视觉图鉴：通用保护基糖环、氧鎓与活性中间体" width="100%"/><br/>
      <b>内置模板图鉴 1 · 通用 `(OPG)n` 糖环、氧鎓与卡宾/自由基</b><br/>
      <sub>不用背参数名，直接看图挑骨架和单电子/电子云画法</sub>
    </td>
    <td align="center" width="50%">
      <img src="src/chemsmith/assets/gallery/gallery_templates_and_decorations.png" alt="内置模板视觉图鉴：常见单糖、有机骨架与电子云装饰" width="100%"/><br/>
      <b>内置模板图鉴 2 · 常见单糖、有机骨架与原生轨道装饰</b><br/>
      <sub>装好后在对话框里说「打开内置模板图鉴」或运行 <code>chemsmith gallery</code> 即可随时查看</sub>
    </td>
  </tr>
</table>

> 科研作图提醒：AI 很擅长把路线和表格排整齐，但复杂手性中心或少见骨架仍可能出现楔形键画反、取代基漏画的情况。放进组会 PPT 或论文投稿前，请务必双击 `.cdxml`/`.cdx` 在 ChemDraw 里或放大 `.png` 亲眼核对一遍化学结构。

---

## 四、常见问题

- 问：装完后让 AI 画图，它只在聊天框里用字符拼了个方框，没有出图？  
  答：最常见的原因是装完没重启软件。先把电脑端 DSH 彻底关掉再重开一次；如果还不行，直接对 AI 说「帮我自检一下 ChemSmith 插件并修好配置」。

- 问：电脑里没装 ChemDraw 也能用吗？  
  答：可以。ChemSmith 不依赖 ChemDraw 就能独立生成高清 `.png` 和 `.svg` 直接放进 PPT 或 Word，同时也会保存标准的 `.cdxml` 和 `.cdx` 文件，发给装有 ChemDraw 的电脑就能双击继续微改。

- 问：开着代理时安装很慢，或者打不开 GitHub 怎么办？  
  答：安装脚本会自动测速并切换国内镜像源。如果连 GitHub 页面本身下载都慢，可以点本页右上角绿色「Code → Download ZIP」下载压缩包并解压，把文件夹拖进电脑端 DSH 对话框，让 AI 照着里面的说明本地装好。

- 问：画出来的图保存在哪里，怎么找到？  
  答：直接对 AI 说「帮我打开刚才图片的文件夹」或「把这张图复制一份放到我桌面」就行。

- 问：有配套的电脑工作台或手机工具可以一起用吗？  
  答：ChemSmith 本身可以完全独立使用。如果你平时也用 [dsh-exoskeleton（DSH 桌面工作台）](https://github.com/WeiQiLuo-HIAS/dsh-exoskeleton)，安装时会自动接入它的预览验收台；如果你习惯用安卓手机 [ShellMind](https://github.com/WeiQiLuo-HIAS/ShellMind) 随手拍实验记录本草稿，也可以把照片传回电脑直接转成规范反应图与投料档案。

---

## 五、相关文档与开发者说明

- 给 AI 助手看的安装与绘图指南：[安装说明 (AI_SETUP.md)](AI_SETUP.md) · [绘图规范 (SKILL.md)](SKILL.md)
- 给同学看的新手与自定义说明：[纯小白避坑指南 (docs/BEGINNER_GUIDE_ZH.md)](docs/BEGINNER_GUIDE_ZH.md) · [课题组零代码自定义扩展包 (docs/CUSTOM_PACKS.md)](docs/CUSTOM_PACKS.md)

*以下折叠内容面向开发者、命令行用户与需要二次开发的朋友，普通同学不用展开。*

<details>
<summary>开发者安装、命令行工具、MCP 接口、Python API、架构与协议说明（点击展开）</summary>

### 1. 环境与本地安装

需要 Python 3.10+，核心及全量依赖（`rdkit`、`PyYAML`、`Pillow`、`mcp>=1.0.0,<2.0.0`）位于 `[project.optional-dependencies] all`。

```bash
git clone https://github.com/WeiQiLuo-HIAS/chemsmith.git
cd chemsmith
pip install -e ".[all]"
```

本地验证：

```bash
python -X utf8 -m chemsmith packs
python -X utf8 -m chemsmith mcp --selftest
python -X utf8 -m unittest discover -s tests -p "test_*.py" -v
```

### 2. DSH 插件包与通用 MCP 配置

- DSH 插件安装（`dsh-bundle/` 包含 `package.json`、`cordis.patch.yml`、`chemsmith-exoskeleton.mjs`、`rules/chemsmith-anti-bypass.md` 与 `README.md`；一键脚本 `install.ps1` / `install.sh` 会同步部署 `SKILL.md` 与 `AI_SETUP.md` 到 `~/.dsh/skills/chemsmith/`，卸载运行 `~/.dsh/chemsmith/uninstall.ps1` 或 `uninstall.sh`）：
  ```bash
  dsh plugin add "github:WeiQiLuo-HIAS/chemsmith#path:dsh-bundle"
  # 或在已克隆仓库根目录执行本地安装：
  dsh plugin add "./dsh-bundle"
  ```
  若安装在独立虚拟环境中，启动 DSH 前请设置 `CHEMSMITH_MCP_COMMAND` 与 `CHEMSMITH_MCP_ARGS="-X utf8 -m chemsmith mcp"`（详见 [`AI_SETUP.md`](AI_SETUP.md) 与 [`dsh-bundle/README.md`](dsh-bundle/README.md)）。
- 通用 MCP 客户端配置（Claude Code / Cursor / Codex / Antigravity）：
  ```json
  {
    "mcpServers": {
      "chemsmith": {
        "command": "<VENV_PYTHON_PATH>",
        "args": ["-X", "utf8", "-m", "chemsmith", "mcp"],
        "env": {
          "PYTHONPATH": "/path/to/chemsmith/src"
        }
      }
    }
  }
  ```

### 3. 七个核心 MCP 工具、CLI 与 Python API

- **MCP 工具**：
  - `chem_draw`：从 YAML/JSON 配方、SMILES、`sugar_spec`、`generic_haworth` 或扁平参数出图，支持 `canvas_frame_width_pt` / `white_frame` 固定宽度白框、`inherit_pose`（`PoseSeed` 反应链锁姿）、`clone` + 局部 `edits`、`transform: "rotate_180_h"`、`explicit_heteroatom_me`、`style_overrides` 与双闸门校验。
  - `draw_workbench`：执行 `Mol` + `Canvas` 活画板操作序列（`stamp` 含 `protect="TES"|"Bn"`、`anhydride_shorthand="bracket2"|"square"`、`conformer="flat_hexagon"|"diacetonide_flat"`、`oxocarbenium_conformer="bicyclic_330"`，`clone`、`markush`、`clear_site`、`attach`、`set_label`、`recolor`、`dim`、`show_terminal_me`、`decorate`、`flip_h`/`flip_v`、`rotate`、`place`、`move`、`set_text`、`set_style`、`set_role`、`remove`、`step`、`bracket`、`arrow` 含 `parallel_2`/`dashed`/`no_go`/`blocked`/`eq`/`retro`、`curved_arrow`、`text`、`divider`、`table`、`align`、`distribute`、`group`），支持 `paper` / `thesis_a4`（`1300 pt`）/ `slide_16_9`（`1056×594 pt`）预设、`.csmith.json` 可逆存档与本地偏好学习（`emit_doc`/`load_doc`/`use_local_prefs`/`feedback`）。
  - `chem_verify`：校验 `.cdxml` 的 Gate 1（3D 立体化学与 InChIKey）与 Gate 2 几何碰撞校验。
  - `chem_read`：将 `.cdxml` 解析为 `ChemIR`、SMILES、分子式与 InChIKey。
  - `chem_catalog`：列出样式包（`standard_acs`、`rsc`、`angew`、`thesis_clean`、`thesis_minimal`、`presentation`、`ppt_16_9` 及 `~/.chemsmith/packs/` 用户包）、37 套注册环模板、16 种场景布局、81 个标准缩写、`starters`、`playbooks` 与本地 `preferences`。
  - `chem_stoich`：本地 RDKit 化学计量与产率计算，输出分子式、MW、`exact_mass`、4 位小数 `hrms` 加合离子（`[M+H]+`、`[M+Na]+`、`[M+NH4]+`、`[M-H]-`、`[M+Cl]-`）、投料质量/体积与产率表。
  - `normalize_cdxml`：纯 Python 二进制 `.cdx` ↔ `.cdxml` 编解码与外部 ChemDraw 文件规范化清洗。
- **CLI**（`render` 默认同时导出 `.cdxml`、`.svg` 与 `.png`）：
  ```bash
  python -X utf8 -m chemsmith packs
  python -X utf8 -m chemsmith render examples/09_halogen_migration.yml -o out/09.cdxml
  python -X utf8 -m chemsmith workbench ops.json -o out/wb.cdxml --preset thesis_a4 --cdx --png --emit-doc
  python -X utf8 -m chemsmith feedback before.csmith.json after.csmith.json --category visual_hierarchy --scope local_lab_preference --note "..." --promote
  python -X utf8 -m chemsmith prefs brief --preset slide_16_9
  python -X utf8 -m chemsmith verify out/09.cdxml
  python -X utf8 -m chemsmith preview out/09.cdxml --png out/09_preview.png
  python -X utf8 -m chemsmith normalize input.cdx -o out/clean.cdxml --bond-length 25.2 --cdx --svg --png --json
  python -X utf8 -m chemsmith stoich --json-input '[{"name":"PhBr","smiles":"Brc1ccccc1","role":"limiting","mmol":1.0}]' --json
  python -X utf8 -m chemsmith mcp --selftest
  ```
- **Python API**：
  ```python
  from chemsmith import Canvas, Mol, normalize_external_cdxml, render_recipe, run_workbench_ops

  cv = Canvas(preset="thesis_a4")
  h1 = cv.place(Mol.stamp("diacetonide_gal_flat"), x=120, y=100)
  h2 = cv.step(h1, Mol.stamp("pyranose_4c1").markush("(OBn)n").attach("C1", "OMe", dir="eq"), above="Ph₃PAuNTf₂ (5 mol%)", below="CH₂Cl₂, -20 °C")
  rxn = cv.group([h1, h2])
  cv.table(
      headers=["Entry", "Catalyst", "Conditions", "Yield"],
      rows=[["1", "Ph₃PAuNTf₂ (5 mol%)", "CH₂Cl₂, -20 °C", "92% (12:1)"]],
      below=rxn,
      style="shaded_header",
      highlight_rows=[0],
  )
  res = cv.save("out/scheme.cdxml", emit_cdx=True, emit_png=True, emit_doc=True)
  assert res["ok"]
  ```

### 4. 架构文档、与桌面/手机伴侣协作及协议

- 架构设计与路线文档：[`docs/ARCHITECTURE_V05.md`](docs/ARCHITECTURE_V05.md) · [`docs/DESIGN_V051_HUMAN_IN_THE_LOOP.md`](docs/DESIGN_V051_HUMAN_IN_THE_LOOP.md) · [`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md)
- 与桌面工作台对接：若本机安装了 `dsh-exoskeleton`（`~/.dsh/workbench-v2`），安装脚本会自动挂载 [`dsh-bundle/chemsmith-exoskeleton.mjs`](dsh-bundle/chemsmith-exoskeleton.mjs)，卸载时自动清理。
- 开源协议与商标声明：代码与资源包采用 MIT License（[LICENSE](LICENSE)）。ChemDraw® 为 Revvity Signals Software, Inc. 的注册商标；ChemSmith 与 Revvity 无任何官方关联，仅面向公开文件交换格式实现互操作。

</details>
