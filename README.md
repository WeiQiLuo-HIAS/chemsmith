# ChemSmith — 对话式化学科研画图引擎（专为化学人设计）

**开源项目主页与一键安装包**：[https://github.com/WeiQiLuo-HIAS/chemsmith](https://github.com/WeiQiLuo-HIAS/chemsmith)
**打开能干嘛 / 怎么用**：免费开源、纯本地运行的化学科研作图与计量助手——装在电脑版 **DeepSeek Harness（DSH）**（或 Cursor / Claude Code / Windsurf / Codex / Antigravity）里，用大白话对话即可画出期刊级高清 `.png` / `.svg` 和 ChemDraw 双击可编辑的 `.cdxml` / `.cdx` 文件，还能自动算分子量、投料表与高分辨质谱（HRMS）。

> [!IMPORTANT]
> **第一次用 GitHub？20 秒看懂怎么开始：**
> 1. **这里不是网页点按钮画图工具**：GitHub 是软件的「说明书 + 安装包主页」，手机打开只看得到图文说明和样例图。
> 2. **手机版 DeepSeek App / 网页版 `chat.deepseek.com` ❌ 不能用**：聊天网页/手机端没有本地插件权限，无法把 `.cdxml` / `.cdx` 保存到你的电脑。
> 3. **如果你现在正用手机看这一页**：长按复制上面链接 → 发到微信**「文件传输助手」** → 回电脑打开 **DSH 桌面端** → 发给 AI 并说 **「帮我装 ChemSmith」**，AI 会自动装好并手把手带你画第一张图。

[English (README_EN.md)](README_EN.md) · [安装说明 (AI_SETUP.md)](AI_SETUP.md) · [纯小白避坑详细指南 (docs/BEGINNER_GUIDE_ZH.md)](docs/BEGINNER_GUIDE_ZH.md) · [课题组零代码自定义扩展包 (docs/CUSTOM_PACKS.md)](docs/CUSTOM_PACKS.md) · [Agent 绘图规范 (SKILL.md)](SKILL.md) · [更新日志 (CHANGELOG.md)](CHANGELOG.md)

> 💡 使用桌面端 AI 助手（DSH / Cursor / Claude Code / Antigravity）协助安装时，请参考 [安装说明 (AI_SETUP.md)](AI_SETUP.md) 与 [绘图规范 (SKILL.md)](SKILL.md)。

---

## 我需要提前准备什么？

| 准备项 | 需要做什么 | 小白说明 |
| :--- | :--- | :--- |
| **① 一台电脑** | Windows 或 Mac 电脑 | 手机 / iPad 装不了插件。 |
| **② 电脑端 AI 工作台** | 打开 **DeepSeek Harness（DSH）桌面端**（推荐）<br/>或 Cursor / Claude Code / Windsurf / Codex / Antigravity | 注意：**电脑 DSH 桌面端 ≠ 手机 DeepSeek App**，也不是浏览器网页版 `chat.deepseek.com`。 |
| **③ 化学软件 / 编程基础？** | **都不需要！** | **不用学 Python，不用懂代码**；哪怕电脑里**没装 ChemDraw 也能用**（照样出高清 `.png` 和 `.svg` 放 PPT）；电脑里有 ChemDraw 时，还可以双击 `.cdxml` 或 `.cdx` 继续手调微改。 |

> **免费与数据安全**：ChemSmith 采用 MIT 协议完全免费开源。所有分子计算、版面排布以及 `.cdxml` / `.cdx` / `.png` / `.svg` 生成**全部在你的本地电脑完成，不经过任何作者服务器**；未发表科研数据仅在你本地和所选 AI 工作台会话中流转。

---

## 它擅长画什么 / 暂不适合什么？

| ✅ 非常擅长（开箱即用，出图即达科研/汇报水准） | ⚠️ 暂不适合（建议换专用软件） |
| :--- | :--- |
| • **像 ChemDraw 一样活编辑的智能画板（v0.5 新特性）**：支持像在 ChemDraw 里操作一样“先盖标准骨架章 → 克隆复用 → 只换反应位点基团 → 一键 Markush 简写 → 真实 3D 水平翻面保持立体构型 → 自动测长反应箭头与中括号 → 对齐等距分布”，支持平行双路径箭头、虚线箭头、叉号不发生箭头、单电子鱼钩弯箭头、细分隔线以及 `16:9` 组会幻灯片版式，并原生导出二进制 `.cdx` 与 `.cdxml`<br/>• **可逆画布存档与课题组审美记忆（v0.5.1 新特性）**：画完的每张图都可以顺手留一份可随时打开再改的画布存档，之后你对文字字号、配色、失败产物置灰或糖环甲基标注所做的每一处微调，都可以顺便写一句**“为什么这样改”**保存在自己电脑本地；下次哪怕开启全新空白对话、甚至换用轻量化小模型画一张全新的组会图，ChemSmith 也会自动记住并沿用你们课题组的画风，越用越顺手（全部偏好只留在你本地电脑，绝不上传）<br/>• **实测细节更省心（v0.5.2 优化）**：完整画出 MNBA 等对称酸酐且自动把拥挤的邻位硝基旋向两侧防打架；反应条件里直接打 Unicode 上下标（如 `Cp₂TiMe₂`、`Ph₃PAuNTf₂`、`49%ᵃ`）自动转为 ChemDraw 原生上下标不乱码；二糖与糖内酯一键上硅醚/苄基等具体保护基（如全 `TES` 保护）不再误删糖环；β-C-糖苷与全部 4 种 `[3.3.0]` 双环呋喃氧鎓异构体零碰撞直出<br/>• **固定宽度隐形白框，一键锁死整篇论文键长比例（v0.5 新特性）**：不论是单个小分子窄图，还是三步以上的长反应路线宽图，都可按统一 A4 论文画幅（默认 `1300 pt`）或 `16:9` 幻灯片画幅加隐形纯白外框居中输出——插进 Word/PPT 后**所有配图印刷键长分毫不差**，双击进 ChemDraw 微调也不会突然缩放变形，内容超宽时还会自动提醒<br/>• **通用有机合成、催化机理与组会/论文大图**：多步合成路线（前后步骤共享骨架自动锁姿、零角度漂移）、汇聚式竖向 T 型分支路线、逆合成双线箭头（`⇒`）、反应不发生叉号箭头（`↛`）、饱满近圆形催化循环与贴边文献级进出支箭、失败底物自动置灰弱显（保持黑色 `"N.D."` 标注）、纯黑白三线条件优化表（长脚注自动折行）、多行文献综述列对齐（`+` 号、箭头与右侧文献引文笔直对齐）、2×2 反应网格同行箭头严格共线与极简纯化学论文版式（一键去掉花哨外框与汇报横幅，直出顶刊与学位论文质感）<br/>• **经典立体骨架与糖化学“天生正确”（37 套标准环模板）**：新增**降冰片烷（`exo`/`endo` 纯实线 3D 笼骨架）**与**双环 `[2.2.2]` 辛烷（如 DABCO）**，连同 **3D 金刚烷笼**、**IUPAC A-B-C-D 甾体四环**、真实 3D 水平翻面糖环（前景底边 `O5–C5` 粗体且绝对构型不变）、`4,6-O`-苄叉糖纯实线平伏苯环、环状氧鎓离子共振态自动归一、六大文献级糖氧鎓离子构象家族、Haworth 呋喃糖与严格竖直季碳 `C1` / 严格竖直 `C4` 轴向键、紧致型轴向 `O–CH₂–CF₃` 与向下舒展苯甲酰甲基侧链、按需显式标出杂原子连甲基（`-Me`）、一键环穿插 `(OR)n` 保护基、渐变立体彩球取代基与等长零交叉二糖/寡糖拼装<br/>• **74 种真化学缩写、旧 ChemDraw 图一键清洗与零代码扩展包**：内置 **74 种标准保护基与基团缩写**（新增紧致 `AuPPh₃` / `Ph₃PAu`，智能保护碳酮羰基不误折为 `Bz`/`Ac`，左侧及竖直邻近基团自动镜像防倒写如 `BnO-`、`F₃C-`、`O₂N-`、`Ph₃PAu-`）；支持直接拖入课题组老版 `.cdx`/`.cdxml` 一键去花哨外框、统一纯黑字体与标准键长；任何化学方向课题组还可在本地用零代码 JSON 文件自行扩充配体缩写、专属配色与环骨架（详见 [课题组零代码自定义扩展包指南](docs/CUSTOM_PACKS.md)）<br/>• **纯本地化学计量、HRMS 精确加合离子与实验记录本归档**：输入底物与当量即可纯本地精准计算分子式、分子量、精确质量、**小数点后四位 HRMS 常见加合离子（`[M+H]⁺`、`[M+Na]⁺`、`[M+NH₄]⁺`、`[M-H]⁻`、`[M+Cl]⁻`）**、投料质量/体积与产率；支持手机拍照或电脑拖图一键生成黑白高清配图与结构化实验记录档案 | • 蛋白大分子晶体结构、表面静电势图（建议用 PyMOL / ChimeraX）<br/>• 极不规则的多核金属簇、三维空间晶体堆积图<br/>• 全自动化谱图解析（NMR/HRMS 请先解析完再报结构画图） |

---

## 实拍效果预览（全部由 ChemSmith 直接生成）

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
      <sub>支持 p 轨道示意图及精确指向键/原子的弯箭头</sub>
    </td>
    <td align="center" width="50%">
      <img src="examples/04_orthoester_oxocarbenium_eq.png" alt="1,2-原酸酯与氧鎓离子平衡" width="100%"/><br/>
      <b>04 · 1,2-原酸酯 ⇌ 氧鎓离子平衡卡片</b><br/>
      <sub>双色机制卡片（蓝/绿框自动避让白边与清晰标注）</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/05_three_line_scope_balls.png" alt="三行底物范围对比与单糖球标" width="100%"/><br/>
      <b>05 · 三行底物范围 + 单糖彩球标记</b><br/>
      <sub>支持 SNFG 标准单糖球标（如 Man 绿球）与多行对齐</sub>
    </td>
    <td align="center" width="50%">
      <img src="examples/06_catalytic_cycle.png" alt="催化循环示意图" width="100%"/><br/>
      <b>06 · 催化循环图</b><br/>
      <sub>多步循环中间体、弧形箭头与底物进出箭头排版</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/07_condition_table.png" alt="反应条件筛选对比表" width="100%"/><br/>
      <b>07 · 反应条件优化对照表</b><br/>
      <sub>反应式搭配整齐的条件/产率表，适合汇报对比</sub>
    </td>
    <td align="center" width="50%">
      <img src="examples/08_markush_pon_divergent.png" alt="Markush 括号与分叉路线" width="100%"/><br/>
      <b>08 · Markush 聚合物括号与分叉反应</b><br/>
      <sub>支持 `(PO)n` 重复单元括号与同底物多方向转化</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/09_halogen_migration.png" alt="1,4-溴卤素迁移虚线过渡态" width="100%"/><br/>
      <b>09 · 卤素迁移（1,4-Br 迁移机理）</b><br/>
      <sub>支持虚线部分成键/断键的五元环状 `[C...Br...C]` 过渡态</sub>
    </td>
    <td align="center" width="50%">
      <img src="examples/10_amino_migration_smiles.png" alt="氨基迁移与 Smiles 重排" width="100%"/><br/>
      <b>10 · 氨基迁移（Smiles 重排过渡态）</b><br/>
      <sub>支持 `[C...N...C]` 螺环过渡态与产率/构型反转标注</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/11_fe_cl_migration_cycle.png" alt="可见光铁催化 1,2-Cl 迁移与叠氮化循环" width="100%"/><br/>
      <b>11 · 铁催化 1,2-Cl 迁移 / 双叠氮化循环</b><br/>
      <sub>核心骨架自动对齐 + JACS 克制配色 + 迁移 Cl 单点高亮</sub>
    </td>
    <td align="center" width="50%">
      <sub>内置机理、对照实验、条件优化表、底物范围与实验记录本五大顶刊画图指南，对话时按需自动调用。</sub>
    </td>
  </tr>
</table>

---

## 真实使用长什么样？（5 句对话就能出一张图）

> **你**：请帮我安装 `https://github.com/WeiQiLuo-HIAS/chemsmith`
>
> **AI**：好的！我需要下载化学作图工具，中途电脑弹窗请点「允许/同意」，大约 1～3 分钟……（自动装完并通过全部自检）✅ 已经装好啦！**请先把 DSH 关掉重开一次。** 回来后选一下你想画哪类图：① 糖化学 ② 卤素/氨基迁移 ③ 反应/条件表/催化循环 ④ 文献重绘？
>
> **你**：② 卤素迁移，这是我从 ChemDraw 复制出来的底物 SMILES：`...` ，帮我画 1,4-Br 迁移经过五元环过渡态，按学位论文统一宽度导出。
>
> **AI**：收到，我先确认结构：底物为……，五元环溴鎓虚线过渡态 `[C···Br···C]‡` 连在 C1 与 C4……（自动生成并过双关质检）画好了！预览图如下，同时给你存了高清 `.png`（直接拖进 Word/PPT，所有图键长完全一致）和 `.cdxml` / `.cdx`（双击用 ChemDraw 改），还要不要改字体颜色或加上产率？

---

## 零基础 4 步上手教程（不用写代码）

### 第 0 步：先确认用对了电脑软件

| 你用的地方 | 能不能装 ChemSmith？ | 说明 |
| :--- | :---: | :--- |
| **手机版 DeepSeek App / 网页版 DeepSeek** | ❌ **不能** | 纯聊天工具不支持本地插件，也输出不了 `.cdxml` / `.cdx` 文件 |
| **电脑版 DeepSeek Harness（DSH）桌面端** | ✅ **强烈推荐** | 最适合实验室同学使用，一句话自动装好 |
| **电脑版 Cursor / Claude Code / Windsurf / Codex / Antigravity** | ✅ **支持** | 支持本地插件的电脑端 AI 软件都能接入 |

---

### 第 1 步：一键安装 ChemSmith（两种方式任选其一，推荐方式 A）

#### 方式 A：在 DSH 插件市场直接点「安装」（最简单，一步到位）
1. 打开电脑上的 **DSH** → 进入设置里的 **「DSH 插件市场」** → 点右上角 **「刷新」**；
2. 搜索 **`chemsmith`** → 点 **「安装」**；
3. 弹窗提示将运行一键安装程序时，点 **确认执行**（全程纯本地安装，自动复用 DSH 自带运行环境，不改系统设置、不上传数据）；
4. **装完彻底关掉并重新打开一次 DSH**，直接就能用中文让 AI 画图！

#### 方式 B：把链接发给电脑 DSH 里的 AI（市场没刷新出来时用这招）

打开电脑上的 **DSH**，新建对话，把下面这句话发给 AI（无论用哪个模型都可以）：

```text
请帮我安装 ChemSmith 化学作图插件（https://github.com/WeiQiLuo-HIAS/chemsmith）：
请查看仓库里的安装说明，直接运行一键安装脚本并复用 DSH 自带环境，自检通过后用大白话告诉我结果，并带我画第一张图。
```

> **安装时遇到下面情况完全正常，不用慌：**
> - 电脑弹出「允许运行命令 / 修改文件」确认框：这是 AI 在替你装化学工具包，**点允许/同意**即可；
> - 第一次安装需要下载化学计算库（约 **1～5 分钟**），脚本自带国内镜像测速与自动切源，开着代理也能顺利下完；
> - 如果校园网访问 GitHub 太慢，点本页面右上角绿色 **`<> Code`** → **`Download ZIP`** 下载压缩包并解压，把文件夹拖进 DSH 对话框说：**「这是我下载好的 ChemSmith，请按说明帮我本地装好。」**
> - **最关键一步**：AI 说「自检全部通过」后，**务必彻底关闭并重新打开一次 DSH**，工具才能生效！

---

### 第 2 步：不用手敲 SMILES！4 种最省心的“报出分子”方法

画图时千万不要自己硬拼英文化学编码，选下面最顺手的一种告诉 AI 就行：

1. **最准确 — 从 ChemDraw 直接复制 SMILES**：在 ChemDraw 里画好底物 → 全选结构 → 点菜单 `Edit -> Copy As -> SMILES` → 回 DSH `Ctrl+V` 贴给 AI。
2. **最省事 — 直接发文献截图或手绘草图**：把文献里的机理图、师兄 PPT 的旧图、或你在纸上拍的反应路线直接拖进对话框，让 AI「照着重绘一份论文级高清图」。
3. **最统一 — 发一个现成的 `.cdx` 或 `.cdxml` 文件**：把课题组之前画好的文件发给 AI，让它一键统一字体/键长/去外框，或者沿用里面的分子继续补完。
4. **最直接 — 直接用中文描述 + 常用保护基缩写**：例如「α-D-吡喃葡萄糖，2位连 OBz，4,6位苄叉保护」、「外型（exo）降冰片醇」或「1,4-Br 迁移经过五元环溴鎓过渡态」。

---

### 智能双模式作图：极速直出 vs. 顶刊导师引导

不知道怎么写画图指令？直接按你手头的信息量开口即可，AI 会自动选择最省力的模式：

- **结构条件全齐 → 极速直出**：你已经提供了底物、条件、反应方向，AI 直接 0 追问生成 `.cdxml` / `.cdx` / `.svg` / `.png`。
- **只有一个模糊想法 → 顶刊导师引导**：如果你只说一句“帮我画个催化循环 / 自由基捕获对照实验 / 条件筛选表 / 底物范围”，AI 会按顶刊（*JACS* / *Angew. Chem.* / *Nat. Chem.*）常见排版规范，用 **2～3 个纯化学问题**（绝不问代码或像素参数）帮你厘清核心亮点、旁观基团缩写与版面结构，再一步到位成图。

---

### 第 3 步：直接抄的 10 个组会 / 论文画图指令模板

装好并重启 DSH 后，把下面任意一段改成你的分子和条件发给 AI 即可：

<details open>
<summary><b>点开查看：10 个最常用的科研画图指令（直接复制修改就能用）</b></summary>

1. **画单糖椅式/立构底物图（或降冰片烷/双环骨架）**
   > 帮我用 ChemSmith 画一张 `α-D-吡喃葡萄糖` 的标准椅式构象（或 `4,6-O-苄叉` 保护底物 / `exo-降冰片醇`），1 位是 `-OTf`，2 位是 `-OBz`，用 ACS 风格导出 `.cdxml`、`.cdx` 和 `.png`。

2. **用活画板一步步排多步反应（锁定论文统一宽度）**
   > 帮我用统一学位论文宽度（所有图键长一致、加隐形白框防 Word 变形）排一条三步糖基化反应路线：供体 → 括号括起来的氧鎓中间体 → 产物，第二根箭头画平行双路径对比（上方蓝色条件 A，下方橙色虚线条件 B），导出 `.cdxml`、`.cdx` 和 `.png`。

3. **画卤素迁移（如 1,4-Br 迁移）机理图**
   > 帮我画一张「1,4-溴迁移（halogen migration）」反应机理图：左边是我的卤代底物，中间画一个带有虚线部分键 `[C...Br...C]` 的五元环状过渡态，配上单电子鱼钩弯箭头，右边是溴迁移后的产物，导出 `.cdxml` 和 `.png`。

4. **画氨基迁移 / Smiles 重排反应图**
   > 帮我画一张「氨基迁移（Smiles rearrangement）」反应路线：底物中芳环邻位与胺基相连，经过中间 `[C...N...C]` 虚线螺环过渡态重排得到迁移产物，标上反应条件 `K2CO3, DMF, 80 °C` 和产率 `89%`，生成 `.cdxml` 和 `.png`。

5. **画原酸酯 `⇌` 氧鎓离子平衡与亲核进攻**
   > 帮我画一张双色机制对比图：左边蓝色卡片画 `1,2-原酸酯` 与 `氧鎓离子` 之间用 `⇌` 可逆平衡箭头连接；右边绿色卡片画亲核试剂从轴向/平伏向进攻的立体选择性，标明 `Major` 与 `Minor`。

6. **画多行底物范围（Scope）+ 单糖彩色球标**
   > 帮我排一张三行对齐的底物范围对比图，左边放反应通式，右边 3 行展示不同糖基供体/受体的产率与 `α/β` 比例，并在反应产物旁边标上 SNFG 单糖球标（如 `Man` 绿色圆球）。

7. **画催化循环（Catalytic Cycle）**
   > 帮我画一个 4 步顺时针催化循环图：依次是 `Cat.` -> `氧化加成中间体` -> `迁移插入中间体` -> `还原消除再生催化剂`，环外侧画上底物进入箭头与产物离开箭头。

8. **画条件筛选对照表（Condition Optimization）**
   > 上半部分画我的标准反应式（底物 A -> 产物 B），下半部分配一张整齐的 5 行黑白三线条件筛选表，列出 `Entry`、`催化剂`、`溶剂`、`温度`、`产率`，把最优条件那一行高亮标出来。

9. **算反应投料表 + 小数点后四位 HRMS 理论值**
   > 帮我按 `0.5 mmol` 规模算一下这个反应的投料表（附上底物和产物的 SMILES 或名称），给出每个物料的分子式、分子量、质量/体积，并把产物的 `[M+H]+` 和 `[M+Na]+` 高分辨质谱理论值精确到小数点后四位。

10. **一键清洗旧 ChemDraw 图（`.cdx` / `.cdxml`）**
    > 这是课题组以前画的老图（附件为 `.cdx` 或 `.cdxml`），请帮我去掉多余的汇报边框、把文字统一成纯黑 Arial、按论文标准键长重新排版，同时给出可编辑 `.cdxml`/`.cdx` 和高清 `.png`。

</details>

---

### 第 4 步：拿到图怎么用？文件保存在哪里？

- **直接插 PPT / Word**：把生成出来的 **`.png`**（或矢量 **`.svg`**）直接拖进文档里，清晰不发虚；开启学位论文/幻灯片固定白框后，整篇论文不同宽度的图插进去**键长大小完全一致**。
- **想自己微调几个字母/位置**：找到同名的 **`.cdxml`** 或 **`.cdx`** 文件，**双击用 ChemDraw 打开**即可正常修改任何一根键、字体大小、颜色和箭头。
- **找不到生成文件放在哪？**：直接对 AI 说一句 **「打开输出文件夹」** 或 **「把刚才生成的图复制一份放到我桌面」**，AI 会帮你打开或存到桌面！

---

> [!CAUTION]
> **科研作图防错红线（画完务必亲眼看一遍）：**
> AI 非常擅长把反应路线、过渡态虚线和排版画整齐，但复杂多手性中心的分子或新骨架仍有可能出现**手性楔形键画反、箭头起止原子偏移或取代基漏画**的情况。
> **放进组会/汇报 PPT 或投稿前，请务必用 ChemDraw 打开生成的 `.cdxml`/`.cdx` 或放大检查 `.png`，由你自己最后核对确认结构与化学机理无误！**

---

## 小白常见卡点 Q&A

- **Q：AI 说安装好了，但我让它画图，它只在聊天框里用文字或字符拼了个丑丑的框？**
  -> **90% 是装完忘记重启 DSH**。先彻底关闭 DSH 桌面端再重开一次；如果还不行，对 AI 说 **「请按仓库里的安装说明做一次插件自检并修复配置」**。
- **Q：开着代理/VPN 安装时卡住或下载很慢怎么办？**
  -> 新版一键安装脚本会自动测速并绕开系统代理直连国内镜像源，超时也会自动切换备用源；如果连 GitHub 本身打不开，点右上角 `Download ZIP` 解压后让 AI 本地安装即可。
- **Q：我电脑上没买/没装 ChemDraw 也能用吗？**
  -> **完全可以！** ChemSmith 不依赖 ChemDraw 就能独立画出高清 `.png` 和 `.svg` 放进 PPT，并且原生支持 `.cdx` / `.cdxml` 文件读写；同门或以后需要微调时，把文件发给装有 ChemDraw 的电脑就能双击编辑。
- **Q：更多详细避坑说明或想给课题组添加专属配体缩写？**
  -> 新手避坑请看 [纯小白避坑图文指南 (docs/BEGINNER_GUIDE_ZH.md)](docs/BEGINNER_GUIDE_ZH.md)；零代码扩充课题组专属缩写/配色/环骨架请看 [课题组自定义扩展包指南 (docs/CUSTOM_PACKS.md)](docs/CUSTOM_PACKS.md)。

---

<details>
<summary><b>开发者与高级配置（普通同学可跳过：pip / dsh plugin / MCP JSON / 7 大工具 / Workbench API / 架构 / 商标说明）</b></summary>

### 1. 环境与快速安装

需要 **Python 3.10+**，核心及可选全量依赖（`rdkit`、`PyYAML`、`Pillow`、`mcp>=1.0.0,<2.0.0`）位于 `[project.optional-dependencies] all`。

```bash
git clone https://github.com/WeiQiLuo-HIAS/chemsmith.git
cd chemsmith
pip install -e ".[all]"
```

自检验证：

```bash
python -X utf8 -m chemsmith packs
python -X utf8 -m chemsmith mcp --selftest
python -X utf8 -m unittest discover -s tests -p "test_*.py" -v
```

### 2. DSH 插件安装与通用 MCP 配置

- **DSH 插件安装**（仓库内 [`dsh-bundle/`](dsh-bundle/README.md) 包含 `package.json`、`cordis.patch.yml`、`chemsmith-exoskeleton.mjs`、`rules/chemsmith-anti-bypass.md` 与 `README.md`；一键脚本 `install.ps1` / `install.sh` 会同时将 [`SKILL.md`](SKILL.md) 与 [`AI_SETUP.md`](AI_SETUP.md) 复制到 `~/.dsh/skills/chemsmith/`，卸载运行 `~/.dsh/chemsmith/uninstall.ps1` 或 `uninstall.sh`）：
  ```bash
  dsh plugin add "github:WeiQiLuo-HIAS/chemsmith#path:dsh-bundle"
  # 或在已克隆仓库根目录执行本地安装：
  dsh plugin add "./dsh-bundle"
  ```
  > 若在独立虚拟环境中安装了 `pip install -e ".[all]"`，`chemsmith-mcp` 不在系统全局 `PATH` 上，启动 DSH 前请设置 `CHEMSMITH_MCP_COMMAND` 与 `CHEMSMITH_MCP_ARGS="-X utf8 -m chemsmith mcp"`（详见 [`AI_SETUP.md`](AI_SETUP.md) 与 [`dsh-bundle/README.md`](dsh-bundle/README.md)）。
- **通用 MCP 客户端配置（Claude Code / Cursor / Codex / Antigravity）**：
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

### 3. 七大核心 MCP 工具 / CLI / Python API

- **MCP Tools（v0.5.0 全部下拉菜单采用 `"auto"` 优先并支持 `"custom"`）**：
  - `chem_draw`：渲染 YAML/JSON 配方、SMILES、`sugar_spec`、`generic_haworth` 或扁平参数，支持 `canvas_frame_width_pt` / `white_frame` 固定宽隐形白框、`inherit_pose`（`PoseSeed` 反应链零漂移锁姿）、`clone` + 局部 `edits`、`transform: "rotate_180_h"`、`explicit_heteroatom_me`、`style_overrides`、`scaffolds`、`alkyne_dir` 及双闸门校验。
  - `draw_workbench`：直接执行 Agent-Native ChemDraw 活画板操作序列（`stamp`、`clone`、`markush`、`clear_site`、`clear_charge`、`attach`、`set_label`、`recolor`、`dim`、`show_terminal_me`、`decorate`、`flip_h`/`flip_v`、`rotate`、`place`、`step`、`bracket`、`arrow` 含 `parallel_2`/`dashed`/`no_go`/`eq`/`retro`、`curved_arrow`、`text`、`divider`、`align`、`distribute`、`group`），支持 `paper` / `thesis_a4`（`1300 pt` 白框）/ `slide_16_9`（`1056×594 pt`）预设并导出 `.cdxml` / `.cdx` / `.png` / `.svg`。
  - `chem_verify`：校验已有 `.cdxml` 文件的 Gate 1（3D 立体化学与 InChIKey，含环状 `[C+]–O` ↔ `C=[O+]` 共振态归一与纯实线 3D 骨架 `lift_3d`）与 Gate 2 几何碰撞校验。
  - `chem_read`：解析 `.cdxml` 为结构化 `ChemIR`、SMILES、分子式与 InChIKey。
  - `chem_catalog`：列出样式包（`standard_acs`、`rsc`、`angew`、`thesis_clean`、`thesis_minimal`、`presentation`、`ppt_16_9` 及 `~/.chemsmith/packs/` 用户包）、**37 套注册环模板**（含 `norbornane`、`bicyclo_222`、六大糖氧鎓构象家族等）、16 种场景布局、**74 个标准缩写**、`starters` 快捷卡与 5 大 `playbooks`。
  - `chem_stoich`：纯本地 RDKit 化学计量与产率计算引擎，自动计算分子式、MW、`exact_mass`、**4 位小数 `hrms` 加合离子（`[M+H]+`、`[M+Na]+`、`[M+NH4]+`、`[M-H]-`、`[M+Cl]-`）**、当量、`mol%`、mmol、纯度校正投料质量（mg）、液体体积（mL/uL）与产率表。
  - `normalize_cdxml`：纯 Python `VjCD0100` 二进制 `.cdx` ↔ `.cdxml` 编解码与外部 ChemDraw 文件一键规范化清洗。
  - `mcp --selftest` 同时覆盖全部 7 大工具（含 `draw_workbench`）与真实 stdio JSON-RPC 握手验证。
- **CLI**（`render` 默认同时导出 `.cdxml`、`.svg` 与 `.png`）：
  ```bash
  python -X utf8 -m chemsmith packs
  python -X utf8 -m chemsmith render examples/09_halogen_migration.yml -o out/09.cdxml
  python -X utf8 -m chemsmith workbench ops.json -o out/wb.cdxml --preset thesis_a4 --cdx --png
  python -X utf8 -m chemsmith verify out/09.cdxml
  python -X utf8 -m chemsmith preview out/09.cdxml --png out/09_preview.png
  python -X utf8 -m chemsmith normalize input.cdx -o out/clean.cdxml --bond-length 25.2 --cdx --svg --png --json
  python -X utf8 -m chemsmith stoich --json-input '[{"name":"PhBr","smiles":"Brc1ccccc1","role":"limiting","mmol":1.0}]' --json
  python -X utf8 -m chemsmith mcp --selftest
  ```
- **Python API**：
  ```python
  from chemsmith import Canvas, Mol, normalize_external_cdxml, render_recipe, run_workbench_ops

  cv = Canvas(preset="thesis_a4")  # 1300 pt invisible white locking frame
  h1 = cv.place(Mol.stamp("pyranose_4c1").markush("(OBn)n").attach("C1", "OTf", dir="ax"), x=80, y=120)
  cv.step(h1, Mol.stamp("pyranose_4c1").markush("(OBn)n").attach("C1", "OMe", dir="eq"), above="MeOH, rt")
  res = cv.save("out/scheme.cdxml", emit_cdx=True, emit_png=True)
  assert res["ok"]

  r2 = render_recipe(recipe_dict, out_cdxml="out/recipe.cdxml", canvas_frame_width_pt=1300.0)
  assert r2["ok"]
  ```

### 4. v0.5.0 四层纯净 MIT 架构

详见 [`docs/ARCHITECTURE_V05.md`](docs/ARCHITECTURE_V05.md) 与 [`docs/CUSTOM_PACKS.md`](docs/CUSTOM_PACKS.md)：
1. **Layer 0 单一画布真值 (`core/label_truth.py`)**：统一 `resolve_chem_label` 与 `VisualFrame(core_anchor, ink_extents)`，保证 CDXML、VectorDoc/SVG/PNG、布局间距与 Gate 2 零偏差。
2. **分子、骨架与活画板 (`scaffolds/`、`layout/`、`workbench/`)**：37 套注册环模板（含 `norbornane`、`bicyclo_222`、真实 3D `y_flip`、纯实线 `4,6-O-benzylidene`、`AuPPh3`）、74 种多跳缩写、`PoseSeed` 反应链继承、`Mol` + `Canvas` + `run_workbench_ops` 活编辑原语与固定宽隐形白框。
3. **统一矢量画布层 (`canvas/` & `render/`)**：单一 `VectorDoc` 导出纯标准库 `.svg` 与 Pillow 2× 超采样 `.png`。
4. **严格 CDXML / CDX 读写与入口层 (`io/` & `mcp_server.py` & `cli.py`)**：严格 DTD `.cdxml` 与纯 Python `VjCD0100` `.cdx` 编解码，不依赖任何专有二进制库。

### 5. 开源协议与商标声明

- 代码与资源包采用 **MIT License** 开源（详见 [LICENSE](LICENSE)）。
- ChemDraw® 为 Revvity Signals Software, Inc. 的注册商标；ChemSmith 与 Revvity 无任何官方关联，本仓库仅面向公开文本/交换格式实现互操作。

</details>

---

## 🧩 开源生态矩阵（Ecosystem Matrix）

以下三个开源项目彼此完全解耦、均可独立使用，组合起来形成**「实验台手机采集 → 桌面多智能体工作台 → 纯本地化学作图与计量归档」**闭环：

| 项目 | 定位与核心职责 | 独立可用 / 联动方式 |
| :--- | :--- | :--- |
| **[`ChemSmith`](https://github.com/WeiQiLuo-HIAS/chemsmith)** | **纯本地化学作图与 RDKit 化学计量引擎**（`.cdxml` / `.cdx` / `.svg` / `.png` + `chem_stoich` 含 4 位小数 HRMS + `draw_workbench` 活画板） | 在单窗口 DSH、Cursor、Claude Code、Codex、Antigravity 中 100% 独立运行 |
| **[`dsh-exoskeleton`](https://github.com/WeiQiLuo-HIAS/dsh-exoskeleton)** | **桌面端多智能体工作台与共享 `/preview` 沙盘**（`workbench-v2`，[在线文档](https://weiqiluo-hias.github.io/dsh-exoskeleton/)） | 本机存在 `~/.dsh/workbench-v2` 时，安装脚本自动挂载 [`dsh-bundle/chemsmith-exoskeleton.mjs`](dsh-bundle/chemsmith-exoskeleton.mjs)，激活化学画师工位、双阀灯箱检验与实验记录本一键归档；卸载脚本自动清理 |
| **[`ShellMind`](https://github.com/WeiQiLuo-HIAS/ShellMind)** | **免 Root Android 手机伴侣**（随手拍实验台/记录本草稿、采集文献分享链接、排队任务回传电脑） | 拍摄手写实验草稿照片经桌面工作台投喂或直接拖入桌面 AI 客户端，即可一键产出计量表与高清黑白反应档案 |
