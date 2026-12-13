# ChemSmith — 对话式化学科研画图引擎（专为化学人设计）

> [!IMPORTANT]
> **第一次用 GitHub？20 秒看懂这是什么：**
> 1. **这里不是直接点按钮画图的网页**：GitHub 相当于软件的**「说明书 + 安装包主页」**，所以手机或浏览器点进来只看得到文字和效果图。
> 2. **手机版 DeepSeek App / 网页版 `chat.deepseek.com` ❌ 不能用**：聊天软件网页/手机版没有插件权限，也没法把 `.cdxml` 文件保存到你的电脑里。
> 3. **✅ 正确用法**：ChemSmith 是一个**免费开源、纯本地运行**的化学作图插件，装在**电脑版 DeepSeek Harness（DSH）桌面端**（或 Cursor / Claude Code / Windsurf / Codex / Antigravity）里，用大白话直接指挥 AI 出图。
> 4. **如果你现在正用手机看这一页**：长按复制下面的仓库网址 → 发到微信**「文件传输助手」** → 回电脑打开 **DSH** → 把这串网址发给 AI 并说一句 **「帮我装」**，AI 就会自动接管完成安装并手把手带你画第一张图：
>    `https://github.com/WeiQiLuo-HIAS/chemsmith`

[English (README_EN.md)](README_EN.md) · [安装说明 (AI_SETUP.md)](AI_SETUP.md) · [纯小白避坑详细指南 (docs/BEGINNER_GUIDE_ZH.md)](docs/BEGINNER_GUIDE_ZH.md) · [Agent 绘图规范 (SKILL.md)](SKILL.md) · [更新日志 (CHANGELOG.md)](CHANGELOG.md)

> 💡 使用桌面端 AI 助手（DSH / Cursor / Claude Code / Antigravity）协助安装时，请参考 [安装说明 (AI_SETUP.md)](AI_SETUP.md) 与 [绘图规范 (SKILL.md)](SKILL.md)。

---

## 我需要提前准备什么？

| 准备项 | 需要做什么 | 小白说明 |
| :--- | :--- | :--- |
| **① 一台电脑** | Windows 或 Mac 电脑 | 手机 / iPad 装不了插件。 |
| **② 电脑端 AI 工作台** | 打开 **DeepSeek Harness（DSH）桌面端**（推荐）<br/>或 Cursor / Claude Code / Windsurf / Codex / Antigravity | 注意：**电脑 DSH 桌面端 ≠ 手机 DeepSeek App**，也不是浏览器网页版 `chat.deepseek.com`。 |
| **③ 化学软件 / 编程基础？** | **都不需要！** | **不用学 Python，不用懂代码**；哪怕电脑里**没装 ChemDraw 也能用**（照样出高清 `.png` 和 `.svg` 放 PPT）；电脑里有 ChemDraw 时，还可以双击 `.cdxml` 继续手调微改。 |

> **免费与数据安全**：ChemSmith 采用 MIT 协议完全免费开源。所有分子计算、版面排布以及 `.cdxml` / `.png` / `.svg` 生成**全部在你的本地电脑完成，不经过任何作者服务器**；未发表科研数据仅在你本地和所选 AI 工作台会话中流转。

---

## 它擅长画什么 / 暂不适合什么？

| ✅ 非常擅长（开箱即用，出图即达科研/汇报水准） | ⚠️ 暂不适合（建议换专用软件） |
| :--- | :--- |
| • **通用有机合成、催化机理、自由画布与组会/论文大图**：多步合成路线、**汇聚式竖向 T 型分支路线**（侧支制备与主箭头竖直交汇且自动避让试剂文字）、逆合成双线箭头（`⇒`）、反应不发生叉号箭头（`↛`，自动避让上方试剂如 `+ H₂O` 不压线）、**饱满近圆形催化循环与左右对称贴边文献级进出支箭**（仅进入底物采用无箭头平滑汇入弧、仅离去产物采用顺向切线离开弧、同一步同时进出自动合并为单条切线吻合弧，左右成对进出底物自动等高对齐，长催化剂方框自动换行不撑宽，所有文字标注与进出分子均严密贴边不压线，且支持**公共母核自动锁定对齐**）、机理对照实验与**失败底物灰化弱显**（自动将未反应底物置灰并保持黑色 `"N.D."` 标注）、条件优化筛选表（顶部自动生成总反应式、**长脚注自动折行不溢出页面**）、三行对齐底物范围（Scope）与网格**糖环行列对齐 + 末行自动居中 + 渐变彩球取代基与统一等效图例框**、**自由画布灵活摆位与自定义文字/连线/方框/箭头标注**（支持按需微调键长与字号、或临时切换平面 2D 构型）、纵向多面板 `(a)/(b)` 自动左对齐、NOESY 相关性弧线外侧清晰标注、`16:9` 组会汇报嵌顶标题框与**大字号组会汇报样式（`presentation`）**<br/>• **学术论文 / 毕业论文 Word 紧致无框与极简纯化学版式（`thesis_clean` / `thesis_minimal`）**：提供纯 Arial 字体、紧致按内容裁剪画布（无多余海报留白）、纯黑白三线条件筛选表（所有列与表头默认居中对齐，自动与宽顶部反应式齐平，长脚注自动折行）、多步合成路线自动折行续箭（**单糖与二糖多环质心中心线与底下标标题自动齐平**）、**多行文献综述列对齐**（多行单步反应自动锁定 `+` 号与箭头起止竖列、多步级联行齐左排布，右侧文献引文统一左对齐，产物下方支持常规字重产率备注）、**2×2 反应面板网格同行箭头严格共线、水平子面板加粗多字符抬头（如 `i)`/`ii)`/`iii)`）与极简模式下按需开启纯黑细分隔线**（在极简论文模式下完整保留不误删）、极简底物范围（顶部总反应式 + 超宽底物自动跨列混排 + 行内圆角图例与波浪断键 + 虚线分隔失败底物与左对齐自动折行脚注）与饱满圆弧催化循环；选用**纯化学极简论文模式（`thesis_minimal`）**还可一键去掉全部汇报装饰彩框与大横幅，自动简化多面板编号为干练的 `a)`/`b)`，催化循环默认去框、去中心大字、全黑纯线条（也可按需为单个节点单独开框或加中心标题），直出顶刊与学位论文质感<br/>• **旧 ChemDraw 图（`.cdx` / `.cdxml`）一键规范化清洗**：直接拖入课题组或师兄留下的老版桌面 ChemDraw `.cdx` / `.cdxml` 文件（内置纯本地二进制 `.cdx` 读写支持，无需安装 ChemDraw），一键剥离花哨汇报外框与顶底横幅（同时智能保留内部小图例/催化剂框）、统一彩字为纯黑、英文字体统一为 Arial（完整保留 Symbol 希腊字母与中文标注）、按目标键长等比缩放（如 `14.4 → 25.2 pt`）并紧致裁边，**原生精确渲染外部交叉断键白边遮罩、外部基团文字竖直居中与键端避让、以及桌面 ChemDraw 化学式下标与电荷上标**（如 `NH₂`、`CH₂Cl₂`、`BF₃·OEt₂`、`(OR)₂`、`BF₄⁻`、`CCl₃`、`CF₃`、`NO₂`、`CO₂Me`）与无箭头辅助线段，同步导出 `.cdxml`/`.cdx`/`.svg`/`.png`<br/>• **纯本地 RDKit 化学计量核算与双通道实验记录本归档**：**手写/实验台草稿照片 → 标准记录本档案与高清黑白配图**——支持手机端 `ShellMind` 拍照直传或电脑拖图，自动精准核算分子式、分子量、当量、`mol%`、质量/体积与产率，再按日期与实验编号归档整套 `.cdxml`/`.cdx`/`.png`/`.svg`、计量数据与实验记录<br/>• **环内双键严格锁内、对称酸酐正 120° 羰基与迁移过渡态**：全面对齐桌面版 ChemDraw 环双键内侧规则，五/六元芳环、稠环（如萘环、异香豆素、MNBA）与氧鎓双键始终严密锁在环内不翻出；**对称酸酐 `(R–C(=O))₂O` 弯括号自动折叠**（如 `MNBA`、`Bz₂O`、`Boc₂O`，采用标准 `120°` 羰基键角与正立正六边形苯环，桥氧与右括号留足清爽间距）；卤素迁移（`[C···Br···C]‡` / `[C···Cl···C]‡` 等五元/三元虚线过渡态）、氨基迁移/Smiles 重排（`[C···N···C]‡`）、氢原子转移 HAT（`[C···H···N]‡`）、对称 `Ph₂P(O)H` 与严格 `180°` 共线内炔<br/>• **经典立体骨架与糖化学专长**：自动识别并绘制 **ChemDraw 尖底 3D 金刚烷椅式笼骨架**（含断键深度，自动兼容冗余桥头手性标记）与 **IUPAC A-B-C-D 标准甾体四环骨架**；舒展优雅的椅式糖构象（`⁴C₁` / `L-Rhap` 与 `L-Fucp` 自动匹配 `¹C₄`，`D-Manp` `C2` 竖直轴向键清爽越过环氧不碰字）与**六大文献级糖氧鎓离子构象家族**（取代氧鎓直画椅式、`⁴E` 信封、通用 `⁴H₃`/`³H₄` 半椅、立体电子侧面 `⁴H₃`/`³H₄` 半椅、配 `4,6-O`-苄叉的 `B₂,₅` 船式、通用截断式五/六元 Haworth 供体与氧鎓框架，叠加 `⁴H₅`/`⁵H₄` 糖烯半椅与 `E₃`/`³E`/`[3.3.0]` 紧凑呋喃氧鎓信封共 **29 套注册环模板**）；**`C1` 轴向键严格竖直不歪斜、`C2` 平伏取代基统一向左下舒展**，大体积 `C1`-芳基酮苷、`TCAI`、`PTFAI`（亚胺酯 `-OC(=NPh)CF₃` 默认外展反式构象不顶回糖环）、`ABz`（支持按需指定邻位炔基向上或向下舒展）、外环糖烯、`3°` 异头自由基与 `2-O`-重氮乙酸酯显式异头 `C1-H` 均清晰不碰字；**未指定 `α/β` 构型的异头碳自动绘制波浪键并自动避让杂原子字形**（含 `P=(O)` 竖向双键与显式杂原子标签精准留白防穿字、折叠伪环末端烯烃双键自动偏内），兼容未指定 `E/Z` 的 `C=N` 肟或亚胺；紧凑 `1,2:3,4-` 二缩丙酮半乳糖、`Neu5Ac` 与 `Kdo` 甘油侧链、糖基甲酰胺、`Decoyinine` 外指双键、对称 Haworth 半缩酮与外侧 `-CH₂-X` 支链自然舒展；紧凑零交叉 `[3.3.0]` 双环及单环 `³E` 呋喃氧鎓信封 + 轨道与弯箭头、**Haworth 五元呋喃糖（木糖/核糖/阿拉伯糖及瑞德西韦类季碳 `C1` 核苷/半缩酮——`C1` 双取代键严格竖直不歪斜、`C2` 向下 `BnO` 自动左对齐避让与自动断键遮罩）**、**一键环穿插 `(OR)n` Markush 保护基（裸六元氧环/糖内酯带 `markush_protect` 或显式椅式构象亦可自动渲染为标准 `⁴C₁` 椅式，且自动留足箭头安全间距）**、**ChemDraw 原生渐变立体彩球取代基与配套圆角等效图例框**（如粉色 `Man` 球配紫色粗体糖苷键与 `[球] ≡ [完整糖基 + 粗键 + 波浪断线]` 图例，且自动翻转 `C5–C6` 侧链避让）、**均一等长糖苷键与直立 `0°` 零交叉二糖/寡糖拼装**（乳糖、`(1→6)` 及 `(S)-CHF` 模拟物）、抗共线紧凑 `1,2`-原酸酯 `⇌` 氧鎓离子<br/>• **74 种真化学缩写与 ChemDraw 原生互操作**：内置 **74 种标准保护基与基团缩写**（支持多跳自动折叠：`CCl₃`、`=N₂`、`NO₂`、`NHBoc`、`CF₃`、`Ac`, `Bz`, `Bn`, `TBS`, `TIPS`, `TES`, `OTES`, `OTIPS`, `PMB`, `Boc`, `Fmoc`, `Tf`, `OTf`, `NHTs`, `Bpin`, `OMe` 等，且智能保护苯乙酮、苯甲酰甲基 *C*-糖苷等**碳酮羰基绝不误折为 `Bz`/`Ac`**，同时正常折叠酯/酰胺 `OBz`/`NHBz`/`NHAc`）；导出严格 `.cdxml`（并原生支持 `.cdx` 互转）双击直开、真 Superatom 识别分子式、希腊字母自动映射 Symbol 字体与脚标规范排版不乱码、**左侧及竖直邻近碰撞取代基自动镜像翻转**（如 `BnO-`、`F₃C-`、`O₂N-`、`MeO₂C-`、`Ph₃PAu-`、`Ph₃P-` 及无环多苄基二醇 `C3-BnO` 自动防倒写与防撞字）、双闸门防撞字压键与防环双键外翻/文字越界，且支持读入旧 `.cdx`/`.cdxml` 一键清洗并切换 `ACS` / `RSC` / `Angew` / 极简论文黑白 / `presentation` 大字号汇报样式 | • 蛋白大分子晶体结构、表面静电势图（建议用 PyMOL / ChimeraX）<br/>• 极不规则的多核金属簇、三维空间晶体堆积图<br/>• 全自动化谱图解析（NMR/HRMS 请先解析完再报结构画图） |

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
      <sub>核心骨架自动对齐（`align_common_core`）+ JACS 克制配色 + 迁移 Cl 单点高亮</sub>
    </td>
    <td align="center" width="50%">
      <sub>更多配方与四大顶刊绘图设计规范（Playbooks：`mechanism` / `control_experiments` / `condition_screening` / `substrate_scope`）可通过 `chem_catalog(section="playbooks")` 直接调用。</sub>
    </td>
  </tr>
</table>

---

## 真实使用长什么样？（5 句对话就能出一张图）

> **你**：请帮我安装 `https://github.com/WeiQiLuo-HIAS/chemsmith`
>
> **AI**：好的！我需要下载化学作图工具，中途电脑弹窗请点「允许/同意」，大约 1～3 分钟……（自动装完并通过 3 项自检）✅ 已经装好啦！**请先把 DSH 关掉重开一次。** 回来后选一下你想画哪类图：① 糖化学 ② 卤素/氨基迁移 ③ 反应/条件表/催化循环 ④ 文献重绘？
>
> **你**：② 卤素迁移，这是我从 ChemDraw 复制出来的底物 SMILES：`...` ，帮我画 1,4-Br 迁移经过五元环过渡态，ACS 风格。
>
> **AI**：收到，我先确认结构：底物为……，五元环溴鎓虚线过渡态 `[C···Br···C]‡` 连在 C1 与 C4……（自动生成并过质检）画好了！预览图如下，同时给你存了高清 `.png`（直接拖进 PPT）和 `.cdxml`（双击用 ChemDraw 改），还要不要改字体颜色或加上产率？

---

## 零基础 4 步上手教程（不用写代码）

### 第 0 步：先确认用对了电脑软件

| 你用的地方 | 能不能装 ChemSmith？ | 说明 |
| :--- | :---: | :--- |
| **手机版 DeepSeek App / 网页版 DeepSeek** | ❌ **不能** | 纯聊天工具不支持本地插件，也输出不了 `.cdxml` 文件 |
| **电脑版 DeepSeek Harness（DSH）桌面端** | ✅ **强烈推荐** | 最适合实验室同学使用，一句话自动装好 |
| **电脑版 Cursor / Claude Code / Windsurf / Codex / Antigravity** | ✅ **支持** | 支持 MCP 工具的电脑端 AI 软件都能接入 |

---

### 第 1 步：一键安装 ChemSmith（两种方式任选其一，推荐方式 A）

#### 方式 A：在 DSH 插件市场直接点「安装」（最简单，一步到位）
1. 打开电脑上的 **DSH** → 进入设置里的 **「DSH 插件市场」** → 点右上角 **「刷新」**；
2. 搜索 **`chemsmith`** → 点 **「安装」**；
3. 弹窗提示将运行安装脚本（`install.ps1` / `install.sh` v2）时，点 **确认执行**：
   - 脚本只做 4 件纯本地的事：在 `~/.dsh/chemsmith/venv` 新建独立 Python 环境（找不到系统 Python 时会自动复用 DSH 自带 Python 3.12）、安装 `chemsmith[all]`（含 `mcp>=1.0.0,<2.0.0` 兼容锁定，先 1.5 秒测速并在国内镜像自动设 `NO_PROXY="*"` 直连，180 秒总超时自动切源）、同时复制 `SKILL.md` 与 `AI_SETUP.md` 到 `~/.dsh/skills/chemsmith/`（并复制示例配方至 `~/.dsh/chemsmith/examples/`）、并把 `chemsmith` 注册进 DSH 配置（不改系统 PATH、不上传任何数据）；
   - 如需卸载：Windows 运行 `powershell -NoProfile -ExecutionPolicy Bypass -File ~/.dsh/chemsmith/uninstall.ps1`，macOS/Linux 运行 `bash ~/.dsh/chemsmith/uninstall.sh` 即可清理干净。
4. **装完彻底关掉并重新打开一次 DSH**，直接就能用中文让 AI 画图！

#### 方式 B：把链接发给电脑 DSH 里的 AI（市场没刷新出来时用这招）

打开电脑上的 **DSH**，新建对话，把下面这段话发给 AI（无论用哪个模型都可以）：

- **极简一句话版**：
  ```text
  请帮我安装 https://github.com/WeiQiLuo-HIAS/chemsmith ：克隆后直接运行根目录的 install.ps1（Mac/Linux 运行 install.sh），复用 DSH 自带 Python 即可，不要重新下载 Python；装好后告诉我怎么画第一张图。
  ```
- **完整版（推荐）**：
  ```text
  请帮我安装 ChemSmith 化学作图插件（https://github.com/WeiQiLuo-HIAS/chemsmith）：
  请查看仓库里的 AI_SETUP.md，优先直接运行根目录一键脚本 install.ps1（Mac/Linux 运行 install.sh）并复用 DSH 自带 Python 3.12。自检通过后用大白话告诉我结果，并带我画第一张图。
  ```

> **安装时遇到下面情况完全正常，不用慌：**
> - 电脑弹出「允许运行命令 / 修改文件」确认框：这是 AI 在替你装化学工具包，**点允许/同意**即可；
> - 第一次安装需要下载 `RDKit` 化学库（约 **1～5 分钟**），新版脚本自带 1.5 秒镜像测速、`NO_PROXY="*"` 直连国内镜像与 180 秒总超时自动切源；
> - 如果校园网/公司网访问 GitHub 太慢，点本页面右上角绿色 **`<> Code`** → **`Download ZIP`** 下载压缩包并解压，把解压后的文件夹拖进 DSH 对话框说：**「这是我下载好的 ChemSmith，直接运行里面的 `install.ps1`（Mac/Linux 用 `install.sh`）帮我装好。」**
> - **最关键一步**：AI 说「自检全部通过」后，**务必彻底关闭并重新打开一次 DSH**，工具才能挂载生效！

---

### 第 2 步：不用手敲 SMILES！4 种最省心的“报出分子”方法

画图时千万不要自己硬拼英文化学编码，选下面最顺手的一种告诉 AI 就行：

1. **最准确 — 从 ChemDraw 直接复制 SMILES**：在 ChemDraw 里画好底物 → 全选结构 → 点菜单 `Edit -> Copy As -> SMILES` → 回 DSH `Ctrl+V` 贴给 AI。
2. **最省事 — 直接发文献截图或手绘草图**：把文献里的机理图、师兄 PPT 的旧图、或你在纸上拍的反应路线直接拖进对话框，让 AI「照着重绘一份 ACS 风格高清图」。
3. **最统一 — 发一个现成的 `.cdxml` 文件**：把课题组之前画好的 `.cdxml` 发给 AI，让它沿用里面的分子或布局继续补完。
4. **最直接 — 直接用中文描述 + 常用保护基缩写**：例如「α-D-吡喃葡萄糖，2位连 OBz，4,6位苄叉保护」或「1,4-Br 迁移经过五元环溴鎓过渡态」。

---

### 智能双模式作图：极速直出（Fast-Lane） vs. 顶刊导师引导（Grill-Me）

不知道怎么写画图指令？直接按你手头的信息量开口即可，AI 会自动选择最省力的模式：

- **结构条件全齐 → 极速直出（Fast-Lane）**：你已经提供了底物、条件、反应方向，AI 直接 0 追问生成 `.cdxml` / `.svg` / `.png`。
- **只有一个模糊想法 → 顶刊导师引导（Grill-Me）**：如果你只说一句“帮我画个催化循环 / 自由基捕获对照实验 / 条件筛选表 / 底物范围”，AI 会调用内置 **4 大顶刊作图剧本**（*JACS* / *Angew. Chem.* / *Nat. Chem.*：**机理与催化循环、机理对照实验、条件优化表、底物范围**），用 **2～3 个纯化学问题**（不问任何代码、坐标或像素参数）帮你厘清核心亮点、旁观基团缩写与版面结构，再一步到位成图。

---

### 第 3 步：直接抄的 10 个组会 / 论文画图指令模板

装好并重启 DSH 后，把下面任意一段改成你的分子和条件发给 AI 即可：

<details open>
<summary><b>点开查看：10 个最常用的科研画图指令（直接复制修改就能用）</b></summary>

1. **画单糖椅式/立构底物图**
   > 帮我用 ChemSmith 画一张 `α-D-吡喃葡萄糖` 的标准椅式构象（或按我下面从 ChemDraw 复制的 SMILES），1 位是 `-OTf`，2 位是 `-OBz`，用 ACS 风格导出 `.cdxml` 和 `.png`。

2. **画卤素迁移（如 1,4-Br 迁移）机理图**
   > 帮我画一张「1,4-溴迁移（halogen migration）」反应机理图：左边是我的卤代底物，中间画一个带有虚线部分键 `[C...Br...C]` 的五元环状过渡态，配上电子转移弯箭头，右边是溴迁移后的产物，导出 `.cdxml` 和 `.png`。

3. **画氨基迁移 / Smiles 重排反应图**
   > 帮我画一张「氨基迁移（Smiles rearrangement）」反应路线：底物中芳环邻位与胺基相连，经过中间 `[C...N...C]` 虚线螺环过渡态重排得到迁移产物，标上反应条件 `K2CO3, DMF, 80 °C` 和产率 `89%`，生成 `.cdxml` 和 `.png`。

4. **画原酸酯 `⇌` 氧鎓离子平衡与亲核进攻**
   > 帮我画一张双色机制对比图：左边蓝色卡片画 `1,2-原酸酯` 与 `氧鎓离子` 之间用 `⇌` 可逆平衡箭头连接；右边绿色卡片画亲核试剂从轴向/平伏向进攻的立体选择性，标明 `Major` 与 `Minor`。

5. **画多行底物范围（Scope）+ 单糖彩色球标**
   > 帮我排一张三行对齐的底物范围对比图，左边放反应通式，右边 3 行展示不同糖基供体/受体的产率与 `α/β` 比例，并在反应产物旁边标上 SNFG 单糖球标（如 `Man` 绿色圆球）。

6. **画催化循环（Catalytic Cycle）**
   > 帮我画一个 4 步顺时针催化循环图：依次是 `Cat.` -> `氧化加成中间体` -> `迁移插入中间体` -> `还原消除再生催化剂`，环外侧画上底物进入箭头与产物离开箭头。

7. **画条件筛选对照表（Condition Optimization）**
   > 上半部分画我的标准反应式（底物 A -> 产物 B），下半部分配一张整齐的 5 行条件筛选表，列出 `Entry`、`催化剂`、`溶剂`、`温度`、`产率`，把最优条件那一行高亮标出来。

8. **按期刊风格统一重绘旧图（ACS / RSC / Angew）**
   > 这是我以前自己画的老图（附件为 `.png` 或 `.cdxml`），请帮我用 ChemSmith 按 `ACS`（或 `RSC` / `Angew`）标准键长和字号重新排版重绘一遍，同时给出可编辑 `.cdxml` 和高清 `.png`。

9. **画机理对照实验拼版（TEMPO 自由基捕获 + 交叉实验双色对照）**
   > 帮我画一张机理对照实验双色对比卡片（`equal_width` / `equal_height` 等宽等高对齐）：左边浅蓝卡片画「TEMPO 自由基捕获实验」（底物 + `TEMPO (2.0 equiv)`，标准条件反应被抑制用 `no_go` `↛` 双斜杠箭头表示 `Trace` 产物，并列出捕获加合物）；右边浅绿卡片画「交叉实验」（等当量氘代/取代底物对照，标明无交叉产物或分子内迁移结论），按 `ACS` 风格导出 `.cdxml` 和 `.png`。

10. **只有初步课题想法时，一句话触发顶刊导师引导**
    > 我准备在组会 PPT 里放一张双功能催化自由基迁移的**催化循环**（或**机理对照实验**），现在只有大致思路还没排过版，请先用纯化学问题引导我理清骨架简化、催化剂盒子和主线信息，再帮我画出 *JACS* 风格大图。

</details>

---

### 第 4 步：拿到图怎么用？文件保存在哪里？

- **直接插 PPT / Word**：把生成出来的 **`.png`**（或矢量 **`.svg`**）文件直接拖进幻灯片里，清晰不发虚。
- **想自己微调几个字母/位置**：找到同名的 **`.cdxml`** 文件，**双击用 ChemDraw 打开**即可正常修改任何一根键、字体大小、颜色和箭头。
- **找不到生成文件放在哪？**：直接对 AI 说一句 **「打开输出文件夹」** 或 **「把刚才生成的 .png 和 .cdxml 复制一份放到我桌面」**，AI 会帮你打开或存到桌面！

---

> [!CAUTION]
> **科研作图防错红线（画完务必亲眼看一遍）：**
> AI 非常擅长把反应路线、过渡态虚线和排版画整齐，但复杂多手性中心的分子或新骨架仍有可能出现**手性楔形键画反、箭头起止原子偏移或取代基漏画**的情况。
> **放进组会/汇报 PPT 或投稿前，请务必用 ChemDraw 打开生成的 `.cdxml` 或放大检查 `.png`，由你自己最后核对确认结构与化学机理无误！**

---

## 小白常见卡点 Q&A

- **Q：AI 说安装好了，但我让它画图，它只在聊天框里用文字或字符拼了个丑丑的框？**
  -> **90% 是装完忘记重启 DSH**，或插件用虚拟环境安装后未配置路径。先彻底关闭 DSH 桌面端再重开一次；如果还不行，对 AI 说 **「请按 `AI_SETUP.md` 检查 `mcp --selftest` 和 `CHEMSMITH_MCP_COMMAND` 配置，实在不行直接用 CLI 帮我出图」**。
- **Q：开着 VPN 安装时卡在清华/阿里云镜像站，或电脑下载太慢怎么办？**
  -> 最新版一键脚本 `install.ps1` / `install.sh`（v2）会在安装前先做 **1.5 秒镜像测速**，并在访问清华源/阿里云源时自动设置 **`NO_PROXY="*"`** 彻底绕开 Windows 系统注册表代理（否则 `pip` 仍会偷偷走代理节点绕圈下载 60 MB 的 `rdkit`），同时保留实时进度条与 **180 秒总时长超时自动切源**；Windows 请用 `powershell -NoProfile -ExecutionPolicy Bypass -File .\install.ps1` 执行；如果你电脑里已有装好 `rdkit` 的 Python 环境，还可以追加 `-PythonExe <路径>` 离线秒装。如果 GitHub 克隆慢，用右上角 `Download ZIP` 解压后让 AI 运行脚本即可。
- **Q：我电脑上没买/没装 ChemDraw 也能用吗？**
  -> **完全可以！** ChemSmith 不依赖 ChemDraw 就能独立画出高清 `.png` 和 `.svg` 放进 PPT；同门或以后需要微调时，把同时生成的 `.cdxml` 发给装有 ChemDraw 的电脑就能打开编辑。
- **Q：能直接读写老版 `.cdx` 二进制文件吗？**
  -> **可以！** ChemSmith 已内置纯本地 `.cdx` ↔ `.cdxml` 读写与清洗支持，无需安装 ChemDraw 即可直接清洗老版 `.cdx` 并同步导出 `.cdxml`、`.cdx`、`.svg` 与高清 `.png`。
- **更多详细避坑说明**：请点开 [纯小白避坑图文指南 (docs/BEGINNER_GUIDE_ZH.md)](docs/BEGINNER_GUIDE_ZH.md)。

---

<details>
<summary><b>开发者与高级配置（普通同学可跳过：pip / dsh plugin / MCP JSON / 架构 / 商标说明）</b></summary>

### 1. 环境与快速安装

需要 **Python 3.10+**，核心及可选全量依赖（`rdkit`、`PyYAML`、`Pillow`、`mcp`）位于 `[project.optional-dependencies] all`。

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

- **DSH 插件安装**（仓库内 [`dsh-bundle/`](dsh-bundle/README.md) 包含 `package.json`、`cordis.patch.yml`、`README.md`；一键脚本 `install.ps1` / `install.sh` 会同时将 [`SKILL.md`](SKILL.md) 与 [`AI_SETUP.md`](AI_SETUP.md) 复制到 `~/.dsh/skills/chemsmith/`）：
  ```bash
  dsh plugin add "github:WeiQiLuo-HIAS/chemsmith#path:dsh-bundle"
  # 或在已克隆仓库根目录执行本地安装：
  dsh plugin add "./dsh-bundle"
  ```
  > 若在独立虚拟环境中安装了 `pip install -e ".[all]"`，`chemsmith-mcp` 不在系统全局 `PATH` 上，启动 DSH 前请设置 `CHEMSMITH_MCP_COMMAND`（Windows PowerShell / CMD 或 macOS / Linux `export`，详见 [`AI_SETUP.md`](AI_SETUP.md) 与 [`dsh-bundle/README.md`](dsh-bundle/README.md)）：
  > ```powershell
  > $env:CHEMSMITH_MCP_COMMAND = "C:\path\to\.chemsmith-venv\Scripts\python.exe"
  > $env:CHEMSMITH_MCP_ARGS = "-X utf8 -m chemsmith mcp"
  > ```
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

### 3. 六大核心 MCP 工具 / CLI / Python API

- **MCP Tools**：
  - `chem_draw`：将结构化 YAML/JSON 配方、SMILES、糖化学规格、`generic_haworth` 或扁平化填空参数（`title`、`kind`、`style_pack`、`reactants`、`products`、`reagent`、`condition`、`yield`、`style_overrides`、`scaffolds`、`alkyne_dir`）渲染为 `.cdxml` + `.svg` + `.png`（可选 `.cdx`）并执行双闸门质检；支持严格未知参数纠偏提示、`row` / `col` / `grid` 自动子图排布，以及自由画布 `canvas` 与通用 `text`/`line`/`box`/`arrow` 标注。
  - `chem_verify`：校验已有 `.cdxml` 文件的 DTD 标签结构与立体几何合法性（Gate 1 + Gate 2），可选同步生成预览图。
  - `chem_read`：解析并读取已有 `.cdxml` 文件中的分子与文本对象，便于续画或风格改造。
  - `chem_catalog`：列出已安装样式包（`standard_acs`、`rsc`、`angew`、`thesis_clean`、`thesis_minimal`、`presentation` 等）、29 套糖环模板（涵盖六大文献氧鎓构象家族、`60°` 侧壁 `4H3`/`3H4`/`4H5`/`5H4` 半椅、五元环 `E3`/`3E` 与双环 `envelope_330` / `bicyclic_330`）、全部场景布局、全部 74 个内置缩写，以及 **`playbooks` 五大设计剧本**（`mechanism`、`control_experiments`、`condition_screening`、`substrate_scope`、`lab_notebook`，配合 Fast-Lane 极速直出与 Mentor 提问梳理模式）。
  - `chem_stoich`：纯本地 RDKit 化学计量与产率计算引擎，自动根据 SMILES（或显式分子量）计算分子式、精确分子量、当量、`mol%`、mmol、纯度校正投料质量（mg）、溶剂/液体体积（mL / uL）、理论产量与实际收率，并输出整洁 Markdown 投料表。
  - `normalize_cdxml`：一键规范化清洗外部桌面 ChemDraw `.cdx` / `.cdxml` 文件（内置纯 Python `VjCD0100` 二进制 `.cdx` 编解码），剥离装饰外框与横幅同时保留内部小框、统一纯黑文字、统一拉丁字体为 Arial 并保留 Symbol 希腊字母与中文字体、按目标键长等比缩放、紧致裁边并可选导出 `.cdx`/`.svg`/`.png`。
  - `mcp --selftest` 自检同时包含 6 大工具全链路测试（含 `stoich_ok`、`playbooks_ok`、`normalize_ok`）与真实 stdio JSON-RPC（`initialize` + `tools/list`）握手验证。
- **CLI**（`render` 默认同时导出 `.cdxml`、`.svg` 与 `.png`，无需传 `--png`；如只需部分格式可加 `--no-svg` / `--no-png`）：
  ```bash
  python -X utf8 -m chemsmith packs
  python -X utf8 -m chemsmith render examples/09_halogen_migration.yml -o out/09.cdxml
  python -X utf8 -m chemsmith verify out/09.cdxml
  python -X utf8 -m chemsmith preview out/09.cdxml --png out/09_preview.png
  python -X utf8 -m chemsmith normalize input.cdx -o out/clean.cdxml --bond-length 25.2 --cdx --svg --png --json
  python -X utf8 -m chemsmith stoich --json-input '[{"name":"PhBr","smiles":"Brc1ccccc1","role":"limiting","mmol":1.0}]' --json
  python -X utf8 -m chemsmith mcp --selftest
  ```
- **Python API**：
  ```python
  from chemsmith import normalize_external_cdxml, render_recipe

  result = render_recipe(recipe_dict, out_cdxml="out/scheme.cdxml", emit_svg=True, emit_png=True)
  assert result["ok"]

  norm = normalize_external_cdxml("legacy.cdx", "out/clean.cdxml", target_bond_length=25.2, write_cdx=True, write_png=True)
  assert norm["ok"]
  ```

### 4. 四层纯净 MIT 架构

1. **核心层 (`core/`)**：样式预设（ACS/RSC/Angew）、单位换算、双闸门（Gate 1 DTD/Schema + Gate 2 立体几何重叠/长度校验）。
2. **分子与场景布局层 (`scaffolds/` & `layout/`)**：基于 RDKit / CoordGen 坐标生成、74 种可展开多跳缩写与对称酸酐 `(R–C(=O))₂O` 弯括号、部分虚线键（`partial` / `hbond`）迁移过渡态、`BondIR.display`（`wavy`/`wedge`/`hash`/`plain`/`bold`）、`SceneGraph` 无碰撞排布（支持 `align_common_core`、`equal_width`/`equal_height`、子块级 `orientations` 与跨分子 `fur_1`/`fur_2` 顺序朝向映射、`slide_frame.title`、`"retro"` 逆合成箭头与 `"no_go"` 叉号箭头自动避让试剂标注）与弯箭头连接。
3. **统一矢量画布层 (`canvas/`)**：从单一 `VectorDoc` 中间表示同时导出纯标准库 `.svg` 与 Pillow 2 倍超采样 `.png`（含方向性键端避让裁剪，避免彩色卡片白框问题）；可选通过环境变量 `CHEMSMITH_CDX_CMD` 调用外部命令输出 `.cdx`。
4. **严格 CDXML 读写与入口层 (`io/` & `mcp_server.py` & `cli.py`)**：严格生成与解析符合 ChemDraw DTD 规范的 `.cdxml`，不依赖任何专有逆向代码或第三方二进制库。

### 5. 开源协议与商标声明

- 代码与资源包采用 **MIT License** 开源（详见 [LICENSE](LICENSE)）。
- ChemDraw® 为 Revvity Signals Software, Inc. 的注册商标；ChemSmith 与 Revvity 无任何官方关联，本仓库仅面向公开文本文件格式 `.cdxml` 实现互操作。

</details>

---

## 🧩 开源生态矩阵（Ecosystem Matrix）

以下三个开源项目彼此完全解耦、均可独立使用，组合起来形成**「实验台手机采集 → 桌面多智能体工作台 → 纯本地化学作图与计量归档」**闭环：

| 项目 | 定位与核心职责 | 独立可用 / 联动方式 |
| :--- | :--- | :--- |
| **[`ChemSmith`](https://github.com/WeiQiLuo-HIAS/chemsmith)** | **纯本地化学作图与 RDKit 化学计量引擎**（`.cdxml` / `.svg` / `.png` + `chem_stoich` 计量表 + `lab_notebook` 归档剧本） | 在单窗口 DSH、Cursor、Claude Code、Codex、Antigravity 中 100% 独立运行 |
| **[`dsh-exoskeleton`](https://github.com/WeiQiLuo-HIAS/dsh-exoskeleton)** | **桌面端多智能体工作台与共享 `/preview` 沙盘**（`workbench-v2`，[在线文档](https://weiqiluo-hias.github.io/dsh-exoskeleton/)） | 本机存在 `~/.dsh/workbench-v2` 时，安装脚本自动挂载 [`dsh-bundle/chemsmith-exoskeleton.mjs`](dsh-bundle/chemsmith-exoskeleton.mjs) 至 `workbench-v2/parts/chemsmith.mjs`，激活 **`worker.chem`** 工位（含 `mcp__chemsmith__chem_stoich` 权限）、**`wb_chem_verify`** 双阀/灯箱检验与 **`wb_chem_notebook_archive`**（按 `lab_notebook/<YYYY-MM-DD>_<EXP_ID>/` 一键归档并挂载 `/preview` 卡片）；卸载脚本自动清理 |
| **[`ShellMind`](https://github.com/WeiQiLuo-HIAS/ShellMind)** | **免 Root Android 手机伴侣**（随手拍实验台/记录本草稿、采集文献分享链接、排队任务回传电脑） | 拍摄手写实验草稿照片经 `dsh-exoskeleton` `/preview` `mobile.artifact` 投喂给 `worker.chem`，也可将图片直接拖入任意桌面 AI 客户端走通道 B 完成 `chem_stoich` + `thesis_clean` 高清黑白配图归档 |
