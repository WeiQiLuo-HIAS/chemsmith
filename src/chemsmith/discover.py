"""ChemSmith Pro v0.8.5: Zero-Manual Self-Describing Capability Discovery & Error Self-Healing.

Ensures any AI Agent (even completely cold-started with zero manual reading) can:
1. Query `discover_capabilities(query="...")` with natural Chinese/English intent words
   (e.g., "电池", "polymer", "MOF", "缩写", "当量", "对齐", "周期表", "立体") and get back
   ONLY the top compact self-contained recipes (op + 1-line summary + copy-pasteable example JSON).
2. Receive instant actionable suggestions + ready-to-run JSON examples whenever it guesses an
   unknown op name (`suggest_for_unknown_op`).
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple

__all__ = [
    "CAPABILITY_CARDS",
    "discover_capabilities",
    "suggest_for_unknown_op",
]

# Compact self-contained cards: (op, domain, keywords, one_liner, example_payload)
CAPABILITY_CARDS: Tuple[Dict[str, Any], ...] = (
    # 1. Reaction & Structure Workflow
    {
        "op": "derive_step",
        "domain": "reaction",
        "keywords": "reaction step derive clone product arrow 反应 派生 产物 克隆 箭头 多步合成",
        "one_liner": "锁姿克隆原料、原地改基团并自动按字宽插入标准反应箭头与条件",
        "example": {"op": "derive_step", "source": "sm", "as": "prod", "replace": {"Br": "Ph"}, "above": "Pd(PPh3)4 (5 mol%), K2CO3 (2 eq)", "below": "THF (0.1 M), 80 °C", "highlight_color": "#1D4ED8", "bold_new": True},
    },
    {
        "op": "cleanup_reaction",
        "domain": "reaction",
        "keywords": "cleanup reaction align row arrow stretch 规整 反应式 整行 拉伸箭头 排版",
        "one_liner": "一键识别整条反应式，自动按条件字宽伸缩箭头、主环对齐与净间距均分",
        "example": {"op": "cleanup_reaction", "gap_bl": 0.75},
    },
    {
        "op": "reaction_table",
        "domain": "stoichiometry",
        "keywords": "stoichiometry equiv mmol mass volume density solvent yield eln 当量 投料 分子量 密度 溶剂 产率 实验记录",
        "one_liner": "全展开缩写+解析箭头试剂/催化剂/碱/液体密度/溶剂浓度(M)，严格校验绑定当量与未解析基团，绝不静默凑默认值",
        "example": {"op": "reaction_table", "limiting_mmol": 0.5, "place_on_canvas": True},
    },
    {
        "op": "set_stoich",
        "domain": "stoichiometry",
        "keywords": "equiv mmol density purity cas location bind stoich 当量 绑定 反应物 属性 密度 柜号",
        "one_liner": "将当量、毫摩尔、密度、CAS 与库存柜位直接绑定到反应物对象，可选自动同步生成下方当量标注",
        "example": {"op": "set_stoich", "mol": "r", "equiv": 4.0, "show_label": True},
    },
    {
        "op": "inventory",
        "domain": "inventory",
        "keywords": "inventory xmol excel xls xlsx csv cas cabinet location reagent stock 库存 试剂 药品 柜号 冰箱 盘点",
        "one_liner": "导入或极低上下文检索课题组本地 X-MOL 试剂库存（查 CAS、常用缩写、在库瓶数与存放柜位，盘点画布反应）",
        "example": {"op": "inventory", "action": "check", "reagents": ["Pd(PPh3)4", "K2CO3", "Selectfluor"]},
    },
    {
        "op": "place_named",
        "domain": "structure",
        "keywords": "name structure iupac smiles chinese drug ligand 化学名 命名 生成结构 俗名 中文名",
        "one_liner": "输入中英文化学名/俗名/配体/药名/IUPAC直接生成标准分子放入画布",
        "example": {"op": "place_named", "name": "aspirin", "mol_name": "drug1"},
    },
    {
        "op": "structure_to_name",
        "domain": "structure",
        "keywords": "structure to name iupac reverse 反查 命名 IUPAC",
        "one_liner": "把画布上的分子（含缩写基团）反查为标准化学名/IUPAC名称",
        "example": {"op": "structure_to_name", "mol": "drug1"},
    },
    # 2. Custom Nicknames, Periodic Table & Stereochemistry
    {
        "op": "nickname_register",
        "domain": "extensibility",
        "keywords": "nickname abbr abbreviation custom protecting group ligand stol abz 缩写 官能团 自定义 保护基 分子量",
        "one_liner": "注册个人/课题组自定义化学缩写（自动支持O/S/NH前缀与左翻写法），实时参与原地展开与HRMS/投料精确计算",
        "example": {"op": "nickname_register", "abbr": "ABz", "smiles": "[*]C(=O)c1ccccc1C#CC2CC2", "note": "Yu glycosylation o-alkynylbenzoyl"},
    },
    {
        "op": "periodic_table",
        "domain": "reference",
        "keywords": "periodic table element atomic weight metal lanthanide 周期表 元素 原子量 过渡金属 稀土 价态 电负性",
        "one_liner": "查询 118 号元素中英文、IUPAC原子量、同位素质量、常见价态与电负性",
        "example": {"op": "periodic_table", "element": "Pd"},
    },
    {
        "op": "depth_fade",
        "domain": "stereo_3d",
        "keywords": "3d perspective depth fade fog chair cage 雾化 透视 纵深 立体 椅式 笼状",
        "one_liner": "一键开启可控3D深度雾化透视（自动区分前景浓黑与后景淡灰，或手动指定后景原子/环）",
        "example": {"op": "depth_fade", "mol": "cage1", "mode": "auto"},
    },
    {
        "op": "stereo_group",
        "domain": "stereo_3d",
        "keywords": "stereo abs and or rac racemic v3000 chiral 立体 外消旋 绝对构型 相对构型 手性",
        "one_liner": "为手性中心或分子添加 abs / &1 / or1 / (±) 增强立体化学标注，并在V3000导出时严格写入集合块",
        "example": {"op": "stereo_group", "mol": "prod", "group_type": "rac"},
    },
    {
        "op": "enantiomer",
        "domain": "stereo_3d",
        "keywords": "enantiomer mirror invert chiral r s 对映体 镜像 翻转",
        "one_liner": "生成经RDKit严格校验(R)↔(S)的对映体（支持原地楔虚翻转或水平镜像克隆）",
        "example": {"op": "enantiomer", "mol": "prod", "mode": "mirror", "as": "ent_prod"},
    },
    # 3. Magnetic Snapping & ChemDraw Alignment
    {
        "op": "align_substructure",
        "domain": "layout",
        "keywords": "align substructure mcs ring core scaffold 局部对齐 母核 公共骨架 环对齐",
        "one_liner": "跨分子按指定局部环(R1)、原子或自动最大公共骨架(MCS)质心严格拉齐",
        "example": {"op": "align_substructure", "targets": ["m1", "m2", "m3"], "anchor": "mcs", "axis": "y"},
    },
    {
        "op": "snap_attach",
        "domain": "layout",
        "keywords": "snap anchor vertex attach magnet link 磁吸 吸附 顶点 锚点 连接",
        "one_liner": "把任意两个对象（分子/电池/电极/抗体/透明抠图轮廓）按命名锚点精准磁吸贴合或拉键连接",
        "example": {"op": "snap_attach", "source": "mol1:atom_left", "target": "cell1:cathode", "mode": "connect_bond"},
    },
    {
        "op": "align_items",
        "domain": "layout",
        "keywords": "align distribute grid baseline 对齐 分布 网格 居中 排版",
        "one_liner": "10种ChemDraw级精准对齐（左/右/顶/底/居中/主环质心/箭头基线/文字基线）",
        "example": {"op": "align_items", "names": ["m1", "m2", "m3"], "mode": "ring_center_y"},
    },
    # 4. Battery, Inorganic/Materials, Polymer & Biomed Vector Motifs
    {
        "op": "materials_motif",
        "domain": "materials",
        "keywords": "battery electrochemistry electrode sei cathode anode inorganic octahedron tetrahedron mof graphene nanoparticle polymer block copolymer hydrogel micelle 电池 电化学 电极 隔膜 电解池 无机 晶格 八面体 四面体 纳米颗粒 石墨烯 高分子 嵌段共聚物 交联 胶束 材料",
        "one_liner": "一键放置电池/电极/电解池/八面体/四面体/核壳纳米粒/二维片层/MOF笼/高分子链/嵌段共聚物/交联网络/胶束等纯矢量积木（含磁吸锚点）",
        "example": {"op": "materials_motif", "kind": "battery_cell", "label": "Li-ion Cell", "name": "cell1"},
    },
    {
        "op": "motif_register",
        "domain": "extensibility",
        "keywords": "custom motif vector register component template 自定义 矢量 积木 组件 扩展",
        "one_liner": "向个人开放矢量积木库注册带命名磁吸锚点的新组件，注册后即可像内置组件一样调用与磁吸",
        "example": {"op": "motif_register", "kind": "solid_state_cell", "summary": "固态电池压片", "spec": {"rects": [{"x0": -0.5, "y0": -0.3, "x1": 0.5, "y1": 0.3, "fill": "#DBEAFE", "stroke": "#1D4ED8"}]}, "anchors": {"top_port": [0, -0.3]}},
    },
    {
        "op": "biomed_motif",
        "domain": "biomed",
        "keywords": "biomed pill tablet antibody adc receptor protac membrane dna liposome cell mitochondria bullseye 药丸 药片 抗体 受体 细胞膜 脂质体 线粒体 生化 药化",
        "one_liner": "一键放置小药丸/药片/Y型抗体(ADC)/受体蛋白(PROTAC)/细胞膜/DNA/脂质体/线粒体/靶心纯矢量积木",
        "example": {"op": "biomed_motif", "kind": "antibody", "target": "drug1", "side": "left", "label": "mAb"},
    },
    {
        "op": "spatial_shape",
        "domain": "visuals",
        "keywords": "pocket steric wall cone surface cloud highlight glow cut sphere cap 口袋 位阻墙 锥角 表面 云团 高亮 斩切 彩球",
        "one_liner": "放置手性口袋/位阻墙/立体锥角/固体载体表面/柔边有机云等顶刊立体空间原语",
        "example": {"op": "spatial_shape", "kind": "pocket", "target": "cat1", "side": "bottom", "color": "#0D9488"},
    },
    {
        "op": "style_substructure",
        "domain": "visuals",
        "keywords": "style substructure color bold hero bond glow highlight 局部改色 加粗 高亮 光带",
        "one_liner": "按基团名(CF3/OMe)/环号(R1)/SMARTS原地给局部改色、单键加粗与加底层柔光高亮带",
        "example": {"op": "style_substructure", "mol": "prod", "target": "CF3", "color": "#1D4ED8", "bold": True, "glow": "#DBEAFE"},
    },
    {
        "op": "vault_add",
        "domain": "extensibility",
        "keywords": "vault asset png svg image cutout import library 素材库 抠图 网图 图片",
        "one_liner": "把网上截图/透明PNG抠图/SVG/CDX/PPT一键收入个人素材库（自动识别透明边缘轮廓磁吸顶点）",
        "example": {"op": "vault_add", "source": "cutout.png", "alias": "my_probe", "category": "自定义素材", "remove_white_bg": True},
    },
    # 5. Analysis, Scope, Office & Publication
    {
        "op": "enumerate_r_groups",
        "domain": "scope",
        "keywords": "markush r group scope grid table 通式 底物表 批量衍生",
        "one_liner": "按模板分子锁姿批量替换R基团，一键排布带加粗编号和产率的顶刊底物表",
        "example": {"op": "enumerate_r_groups", "template_mol": "tpl", "variants": [{"R": "OMe", "label": "3a", "yield": "94%"}, {"R": "CF3", "label": "3b", "yield": "89%"}]},
    },
    {
        "op": "check_structure",
        "domain": "analysis",
        "keywords": "check structure valence clash audit 体检 化合价 碰撞 检查",
        "one_liner": "全项化学与几何体检（化合价、异常键长、原子重叠、炔/腈弯曲、未定手性中心）",
        "example": {"op": "check_structure"},
    },
    {
        "op": "chem_properties",
        "domain": "analysis",
        "keywords": "properties mw hrms clogp tpsa lipinski formula inchi 理化性质 分子量 质谱 元素分析",
        "one_liner": "离线计算精准分子式、MW、4位小数HRMS、元素分析SI句、cLogP/tPSA/Lipinski/InChIKey（自动展开缩写）",
        "example": {"op": "chem_properties", "mol": "prod"},
    },
    {
        "op": "apply_stylesheet",
        "domain": "publishing",
        "keywords": "stylesheet journal acs jacs nature angewandte rsc 样式表 期刊 缩放 规范",
        "one_liner": "一键按14套官方期刊/论文/PPT样式表全画布等比缩放",
        "example": {"op": "apply_stylesheet", "style": "acs_jacs"},
    },
    {
        "op": "office_export_pptx",
        "domain": "publishing",
        "keywords": "pptx docx word ppt ole export tiff pdf eps 导出 可编辑",
        "one_liner": "离线导出双击可在ChemDraw中编辑的原生OLE PPTX/DOCX或600dpi TIFF/PDF/EPS",
        "example": {"op": "office_export_pptx", "out_path": "slide.pptx"},
    },
    # 6. Ring Fusion, Spiro, Fragment Join, Batch Replace, Mass Frag, Isotope & Multi-Step Schemes
    {
        "op": "fuse_ring",
        "domain": "structure",
        "keywords": "fuse ring benzene pyridine furan naphthalene indole 并环 稠环 苯环 杂环 融合",
        "one_liner": "在分子任意化学键外侧零畸变并环（自动配平芳环双键，支持苯/环己烷/吡啶/呋喃/噻吩/吡咯等）",
        "example": {"op": "fuse_ring", "mol": "m1", "bond_ref": "1-2", "ring_kind": "benzene"},
    },
    {
        "op": "spiro_ring",
        "domain": "structure",
        "keywords": "spiro ring cyclopentane oxetane 螺环 原位长环",
        "one_liner": "在指定原子最开阔方向原位生长标准螺环（环丙烷/氧杂环丁烷/环戊烷/环己烷）",
        "example": {"op": "spiro_ring", "mol": "m1", "atom_ref": "1", "ring_kind": "cyclopentane"},
    },
    {
        "op": "join_molecules",
        "domain": "structure",
        "keywords": "join merge stitch fragments couple molecules 合并 拼接 片段 缩合 偶联",
        "one_liner": "把画布上两个独立分子按指定原子对齐拼合成一个大分子（支持删去离去基缩合偶联）",
        "example": {"op": "join_molecules", "mol_a": "frag1", "atom_a": "Br", "mol_b": "frag2", "atom_b": "1", "replace_leaving": True},
    },
    {
        "op": "batch_replace",
        "domain": "reaction",
        "keywords": "find replace batch global canvas group protecting condition 批量替换 全局查找 保护基 统一修改",
        "one_liner": "整张画布化学结构与反应条件全局查找替换（自动兼容左翻写法如 OBn/BnO -> OBz/BzO）",
        "example": {"op": "batch_replace", "old": "OBn", "new": "OBz", "scope": "all"},
    },
    {
        "op": "mass_fragment",
        "domain": "analysis",
        "keywords": "mass fragmentation cleavage exact mass mz ms cut 质谱 裂解 切片 精确质量 断键",
        "one_liner": "ChemDraw质谱裂解切片：切开任意化学键，自动计算两侧碎片分子式与精确质量并画标准斜切双箭",
        "example": {"op": "mass_fragment", "mol": "m1", "bond_ref": "3-4", "decimals": 2},
    },
    {
        "op": "isotope",
        "domain": "analysis",
        "keywords": "isotope 13c deuterium 15n 18o kie tracer label hrms 同位素 标记 氘代 碳13 示踪",
        "one_liner": "给指定原子添加规范左上标同位素标记(13C/D/15N/18O)，自动同步更新HRMS精确质量与分子量",
        "example": {"op": "isotope", "mol": "m1", "atom_ref": "1", "isotope": "13C", "color": "#DC2626"},
    },
    {
        "op": "synthesis_scheme",
        "domain": "reaction",
        "keywords": "synthesis scheme multi step route snake total synthesis legend reagents conditions 多步合成 路线 蛇形 折行 图注",
        "one_liner": "一行自动编排多步合成路线（蛇形折行+锁姿派生+顶刊(a)(b)(c)短标与底部Reagents and conditions图注）",
        "example": {"op": "synthesis_scheme", "layout": "snake", "max_per_row": 3, "compact_legend": True, "steps": [{"smiles": "Brc1ccccc1", "label": "1"}, {"derive_replace": {"Br": "Ph"}, "above": "Pd(PPh3)4, K2CO3", "yield": "94%", "label": "2"}]},
    },
    {
        "op": "chem_arrow",
        "domain": "reaction",
        "keywords": "arrow equilibrium biased resonance retro no reaction hv delta mechanism symbol 箭头 平衡 偏向 共振 逆合成 不反应 机理符号",
        "one_liner": "插入ChemDraw全套反应箭头（含右偏/左偏不对称平衡箭 eq_right/eq_left、共振、逆合成、不反应箭）",
        "example": {"op": "chem_arrow", "source": "m1", "target": "m2", "kind": "eq_right", "above": "K > 100"},
    },
    {
        "op": "mech_symbol",
        "domain": "reaction",
        "keywords": "mechanism symbol hv heat delta dagger radical electron 光照 加热 过渡态 符号",
        "one_liner": "一键放置机理/反应常用符号（hν / Δ / ‡ / e⁻ / ⊕ / ⊖ / [O] / [H] / cat. / r.t.）",
        "example": {"op": "mech_symbol", "kind": "hv", "target": "arr1", "side": "top"},
    },
    # 7. Stereo Projections, Offline Chem3D, TLC Plate, Labware, Fragment Flip, Homolysis & Measure
    {
        "op": "chair_flip",
        "domain": "stereo_3d",
        "keywords": "chair flip 4c1 1c4 axial equatorial ring conformer 椅式 翻转 环翻转 直立键 平伏键 糖环",
        "one_liner": "6元环真实椅式翻转(4C1↔1C4)，自动互换直立/平伏键并严格保持手性，可选右侧生成平衡克隆",
        "example": {"op": "chair_flip", "mol": "sugar1", "as": "sugar1_1c4", "add_equilibrium": True},
    },
    {
        "op": "newman",
        "domain": "stereo_3d",
        "keywords": "newman projection staggered eclipsed dihedral conformer 纽曼 投影 交叉式 重叠式 二面角",
        "one_liner": "一键生成出版级Newman纽曼投影（支持交叉/重叠式、自由二面角与相对定位）",
        "example": {"op": "newman", "front": ["Ph", "H", "Me"], "back": ["OH", "H", "H"], "conformation": "staggered", "label": "anti"},
    },
    {
        "op": "fischer",
        "domain": "stereo_3d",
        "keywords": "fischer projection sugar amino acid d-glucose l-alanine 费歇尔 投影 糖 氨基酸",
        "one_liner": "一键生成Fischer费歇尔十字投影（内置D/L糖与氨基酸预设，也支持自定义手性或从SMILES自动转换）",
        "example": {"op": "fischer", "preset": "D-glucose"},
    },
    {
        "op": "haworth",
        "domain": "stereo_3d",
        "keywords": "haworth projection furanose pyranose sugar ring 哈沃斯 投影 吡喃糖 呋喃糖",
        "one_liner": "一键生成5元/6元通用Haworth哈沃斯投影（带加粗前缘与上下垂直基团）",
        "example": {"op": "haworth", "ring_size": 6, "up": {"C1": "OH", "C3": "OH", "C5": "CH2OH"}, "down": {"C2": "OH", "C4": "OH"}},
    },
    {
        "op": "zt_ts",
        "domain": "stereo_3d",
        "keywords": "zimmerman traxler transition state aldol chair ts 过渡态 椅式 羟醛",
        "one_liner": "一键生成6元椅式Zimmerman-Traxler过渡态模型（带金属中心、红虚线成断键与[ ]‡括号）",
        "example": {"op": "zt_ts", "metal": "Li", "r_enol": "Ph", "r_alpha": "Me", "r_ald": "iPr"},
    },
    {
        "op": "project_3d",
        "domain": "stereo_3d",
        "keywords": "3d chem3d conformer mmff94 optimize projection xyz gaussian orca 三维 构象 优化 投影 量化",
        "one_liner": "离线Chem3D：ETKDGv3+MMFF94优化3D构象，自动挑最优主轴视角投影回2D画布（带3D断口与Z深度雾化），可顺手导出.xyz",
        "example": {"op": "project_3d", "target": "adamantane", "view": "auto", "depth_fade": True, "name": "adam_3d"},
    },
    {
        "op": "tlc_plate",
        "domain": "analysis",
        "keywords": "tlc plate chromatography rf spot lane eluent 薄层色谱 点板 爬板 斑点",
        "one_liner": "ChemDraw经典TLC薄层色谱板工具：按泳道与Rf值(0-1)精确成图，带基线、溶剂前沿与Rf刻度",
        "example": {"op": "tlc_plate", "lanes": [{"label": "SM", "spots": [0.72]}, {"label": "Rxn", "spots": [{"rf": 0.34, "color": "#2563EB"}]}], "eluent": "PE/EA = 4:1"},
    },
    {
        "op": "labware",
        "domain": "materials",
        "keywords": "labware glassware flask condenser column funnel schlenk autoclave syringe glovebox hotplate rotavap 实验仪器 烧瓶 冷凝管 层析柱 分液漏斗 抽滤 手套箱 加热台 旋蒸",
        "one_liner": "12种纯矢量实验玻璃器皿与装置（全部自带随动磁吸锚点，如冷凝管底口直吸烧瓶颈口）",
        "example": {"op": "labware", "kind": "rbf", "label": "50 mL RBF", "name": "flask1"},
    },
    {
        "op": "flip_fragment",
        "domain": "structure",
        "keywords": "flip rotate fragment single bond conformation cis trans 单键翻转 旋转片段 构象",
        "one_liner": "沿任意非环单键把较小一侧取代基原地180°翻转（自动同步翻转楔/虚键保持手性）",
        "example": {"op": "flip_fragment", "mol": "m1", "bond_ref": "2-3", "side": "smaller"},
    },
    {
        "op": "homolysis",
        "domain": "reaction",
        "keywords": "homolysis radical fishhook single barbed cleavage 均裂 自由基 鱼钩箭 单电子",
        "one_liner": "在化学键中点自动向开阔侧画出一对相背的单头自由基均裂鱼钩箭(1e-)",
        "example": {"op": "homolysis", "mol": "m1", "bond_ref": "1-2"},
    },
    {
        "op": "measure",
        "domain": "analysis",
        "keywords": "measure distance angle geometry length angstrom 测量 距离 键长 键角",
        "one_liner": "精确测量分子内2原子距离(BL与估算Å)或3原子键角(度)，可选在画布绘出虚线标尺",
        "example": {"op": "measure", "mol": "m1", "atoms": ["1", "2"], "annotate": True},
    },
    # 8. Catalytic Cycle, Pericyclic Arrows, Reaction Balance Audit, Patent Query Atom/Bond, Copolymer & Electrochem/Thermo
    {
        "op": "catalytic_cycle",
        "domain": "reaction",
        "keywords": "catalytic cycle mechanism pd organometallic arc loop branch 催化循环 机理 循环 过渡金属",
        "one_liner": "一行绘制克制单圆心出版级催化循环（支持文字或SMILES中间体、平滑同心弧箭与切线进出原料/产物分支）",
        "example": {"op": "catalytic_cycle", "intermediates": ["Pd(0)Ln", "Ar-Pd(II)-Br", "Ar-Pd(II)-R"], "steps": [{"label": "OA", "in": "Ar-Br"}, {"label": "TM", "in": "R-B(OH)2"}, {"label": "RE", "out": "Ar-R"}]},
    },
    {
        "op": "pericyclic_arrows",
        "domain": "reaction",
        "keywords": "pericyclic diels alder claisen cope electrocyclization concerted curved arrows 周环 协同 闭环 弯箭 重排",
        "one_liner": "一行在周环反应环系上批量生成同步闭环双电子协同弯箭（Diels-Alder / Claisen / Cope）",
        "example": {"op": "pericyclic_arrows", "mol": "m1", "ring_id": "R1", "clockwise": True},
    },
    {
        "op": "audit_reaction",
        "domain": "analysis",
        "keywords": "audit balance mass conservation atom economy byproduct check 质量守恒 原子经济性 副产物 反应审计 核验",
        "one_liner": "反应质量守恒与原子经济性(AE%)自动审计：自动展开缩写、逐元素核对差值并智能推断未写出副产物(H2O/HBr/CO2等)",
        "example": {"op": "audit_reaction"},
    },
    {
        "op": "query_atom",
        "domain": "structure",
        "keywords": "query atom markush patent generic a q x m ar het ewg edg 查询原子 马库什 专利 通式",
        "one_liner": "ChemDraw专利/药化Markush查询原子标记（A/Q/X/M/Ar/Het/R1-R4/EWG/EDG/*），带彩色渲染与结构化元数据",
        "example": {"op": "query_atom", "mol": "m1", "atom_ref": "1", "query_kind": "Het"},
    },
    {
        "op": "query_bond",
        "domain": "structure",
        "keywords": "query bond markush patent single_or_double single_or_aromatic any 查询键 单双键 芳香键 专利",
        "one_liner": "ChemDraw专利查询键型（single_or_double S/D、single_or_aromatic S/A、double_or_aromatic D/A、any），绘制标准实虚并行键",
        "example": {"op": "query_bond", "mol": "m1", "bond_ref": "1-2", "query_kind": "single_or_double"},
    },
    {
        "op": "copolymer_brackets",
        "domain": "materials",
        "keywords": "copolymer polymer bracket block random stat alternating graft crosslinked 共聚物 高分子 嵌段 无规 交替 接枝 交联 括号",
        "one_liner": "进阶高分子与共聚物重复括号（homopolymer/block/random/stat/alternating/graft/crosslinked），支持双单体与端基标注",
        "example": {"op": "copolymer_brackets", "mol": "poly1", "style": "block", "repeat_a": "m", "repeat_b": "n", "head": "H", "tail": "OH"},
    },
    {
        "op": "cv_curve",
        "domain": "materials",
        "keywords": "cv cyclic voltammetry electrochemistry redox duck peak e1/2 循环伏安 电化学 氧化还原 曲线",
        "one_liner": "纯矢量出版级电化学循环伏安(CV)鸭子曲线（含真实扩散尾峰、Epa/Epc/E1/2虚线与扫速方向箭）",
        "example": {"op": "cv_curve", "e_ox": 0.45, "e_red": 0.35, "reversible": True, "title": "CV (100 mV/s)"},
    },
    {
        "op": "gcd_curve",
        "domain": "materials",
        "keywords": "gcd galvanostatic charge discharge battery plateau capacity voltage 电池 充放电 恒流 平台 比容量 曲线",
        "one_liner": "纯矢量出版级电池恒流充放电(GCD)平台曲线（红充蓝放、平台电压标注、库仑效率与清晰刻度）",
        "example": {"op": "gcd_curve", "charge_plateau": 3.85, "discharge_plateau": 3.65, "capacity_max": 190, "title": "LiFePO4 0.5C"},
    },
    {
        "op": "thermo_cycle",
        "domain": "analysis",
        "keywords": "thermodynamic square cycle pcet born haber hess pka bde redox 热力学 方框循环 质子耦合电子转移 玻恩哈伯",
        "one_liner": "一行构建物理有机/无机热力学方框循环（PCET/Born-Haber/Hess，四角支持化学式或SMILES，可选对角BDE/ΔG虚箭）",
        "example": {"op": "thermo_cycle", "top_left": "ArOH", "top_right": "ArO^- + H^+", "bottom_left": "ArOH^{.+}", "bottom_right": "ArO^.", "top_label": "pKa", "left_label": "E°1", "right_label": "E°2", "bottom_label": "pKa'", "diag_label": "BDE"},
    },
    # 9. Single-Crystal CIF/PDB, HRMS Isotope, Chiral HPLC, UV-Vis/IR Spectra, 2D LigPlot & Cyclic/HELM Peptides
    {
        "op": "import_cif",
        "domain": "stereo_3d",
        "keywords": "cif crystal xray single crystal ortep ellipsoid unit cell 单晶 晶体 衍射 热椭球 球棍",
        "one_liner": "离线解析单晶.cif文件并按最佳主轴视角投影为出版级ORTEP热椭球/球棍/可编辑线框图（自动标关键键长Å与晶胞参数）",
        "example": {"op": "import_cif", "path": "complex.cif", "style": "ortep", "annotate_bonds": True},
    },
    {
        "op": "import_pdb",
        "domain": "stereo_3d",
        "keywords": "pdb protein ligand hetatm crystal structure 蛋白 配体 晶体结构 导入",
        "one_liner": "离线解析.pdb文件中的小分子配体(HETATM)并按最优视角投影回画布",
        "example": {"op": "import_pdb", "path": "pocket.pdb", "style": "ball_stick"},
    },
    {
        "op": "hrms_plot",
        "domain": "analysis",
        "keywords": "hrms mass spectrum isotope cluster pattern envelope ppm 高分辨质谱 同位素 峰簇 模拟 误差",
        "one_liner": "离线模拟任意分子(含Cl/Br/Pd/Pt/Ru)高分辨质谱HRMS同位素峰簇，支持叠加实测m/z自动算ppm误差",
        "example": {"op": "hrms_plot", "mol": "prod", "adduct": "M+H", "measured_mz": 312.1421},
    },
    {
        "op": "chiral_hplc",
        "domain": "analysis",
        "keywords": "hplc gc chiral ee chromatogram retention time racemic 手性 液相 色谱 保留时间 消旋体",
        "one_liner": "生成出版级手性HPLC/GC色谱双峰图（支持直接给保留时间与ee%或读实测CSV/TXT数据文件）",
        "example": {"op": "chiral_hplc", "rt_major": 12.4, "rt_minor": 15.8, "ee_pct": 94.0, "title": "Chiralcel OD-H"},
    },
    {
        "op": "spectrum_plot",
        "domain": "analysis",
        "keywords": "uv vis ir ftir infrared fluorescence emission absorption csv 光谱 紫外 红外 荧光 透射率",
        "one_liner": "纯矢量绘制UV-Vis/IR(4000→400倒序透射率)/荧光光谱图（支持峰表或直接导入实测CSV数据）",
        "example": {"op": "spectrum_plot", "kind": "ir", "peaks": [{"pos": 1715, "intensity": 0.9, "label": "C=O"}]},
    },
    {
        "op": "ligand_interaction",
        "domain": "materials",
        "keywords": "ligplot moe protein ligand interaction hbond hydrophobic pocket docking 蛋白 配体 相互作用 氢键 疏水 对接",
        "one_liner": "一键生成LigPlot/MOE风格2D蛋白-小分子相互作用图（残基自动按方位排布防交叉、氢键虚线/π-π/疏水睫毛弧）",
        "example": {"op": "ligand_interaction", "mol": "aspirin", "interactions": [{"residue": "Asp189", "kind": "hbond", "dist": "2.8 Å"}, {"residue": "Val213", "kind": "hydrophobic"}]},
    },
    {
        "op": "cyclic_peptide",
        "domain": "materials",
        "keywords": "cyclic peptide disulfide helm stapled macrocycle non-natural amino acid 环肽 二硫键 非天然氨基酸 多肽",
        "one_liner": "支持HELM记法、非天然氨基酸(D-Ala/Aib/PEG4/MMAE等)、大环环肽排布与S-S二硫键跨链桥连",
        "example": {"op": "cyclic_peptide", "sequence": "PEPTIDE1{A.G.C.F.W.C.K}$PEPTIDE1,PEPTIDE1,3:R3-6:R3$$$", "cyclic": True},
    },
    # 10. Anti-Hallucination Chemistry Grounding, Team Pack, ELN Reverse Bridge, CDX Roundtrip & Batch Audit
    {
        "op": "ground_knowledge",
        "domain": "analysis",
        "keywords": "ground knowledge facts anti hallucination flash verify hrms formula stereo si 知识库 零幻觉 核验 事实卡 确证 精确",
        "one_liner": "弱模型零幻觉化学知识库：离线提取画布全部分子与反应的确定性真值(分子式/MW/4位HRMS/同位素特征/手性/守恒/SI引文与防编造提醒)",
        "example": {"op": "ground_knowledge", "scale_mmol": 0.5, "adduct": "M+H"},
    },
    {
        "op": "export_team_pack",
        "domain": "publishing",
        "keywords": "team pack share lab export bundle csmith-pack 课题组 分享包 导出 同步 缩写 素材",
        "one_liner": "把本机自定义化学缩写、素材库、自定义矢量积木和AI画风习惯一键打包为单个.csmith-pack分享给同门",
        "example": {"op": "export_team_pack", "out_path": "lab_group.csmith-pack", "pack_name": "课题组通用配置包"},
    },
    {
        "op": "import_team_pack",
        "domain": "publishing",
        "keywords": "team pack import merge lab csmith-pack 课题组 分享包 导入 合并 同步",
        "one_liner": "一键无损合并导入同门分享的.csmith-pack（自动增量合并缩写词典、素材库与画风习惯）",
        "example": {"op": "import_team_pack", "pack_path": "lab_group.csmith-pack"},
    },
    {
        "op": "eln_record",
        "domain": "reaction",
        "keywords": "eln notebook experimental section si procedure draft yield stoich 实验记录 投料 实验步骤 草稿 论文",
        "one_liner": "从实验记录一键反向生成规整反应图+质量守恒审计+实测投料表+JACS/OL规范英文Experimental Section草稿",
        "example": {"op": "eln_record", "reactants": ["Brc1ccccc1", "OB(O)c1ccccc1"], "products": ["c1ccc(-c2ccccc2)cc1"], "reagents": ["Pd(PPh3)4 (5 mol%)", "K2CO3 (2.0 eq)"], "solvent": "THF (0.1 M)", "temp": "80 °C", "scale_mmol": 0.5, "yield_pct": 92},
    },
    {
        "op": "verify_cdx_roundtrip",
        "domain": "publishing",
        "keywords": "cdx cdxml roundtrip fidelity lossless verify chemdraw 无损 往返 兼容 校验",
        "one_liner": "将当前复杂画布实测导出为.cdxml和二进制.cdx再回读校验分子/原子/键保真度",
        "example": {"op": "verify_cdx_roundtrip"},
    },
    {
        "op": "batch_audit",
        "domain": "analysis",
        "keywords": "batch pdf ocr literature grid audit flag validate 批量 文献 整页 网格 体检 标红",
        "one_liner": "整页文献批量结构网格排布+逐个确定性分子式/HRMS核验+可疑缺陷结构自动红框标出",
        "example": {"op": "batch_audit", "cols": 4, "entries": [{"smiles": "c1ccccc1O", "label": "3a", "yield": "91%"}, {"smiles": "COc1ccccc1", "label": "3b", "yield": "88%"}]},
    },
    # 11. Multi-Page Documents, Semantic Layers & Offline White-Matte Cutout
    {
        "op": "pages",
        "domain": "publishing",
        "keywords": "page multipage pdf a4 letter si document switch add 多页 分页 导出PDF 文档",
        "one_liner": "多页文档管理（增删切换重命名A4/Letter/16:9多页画布，并支持一键合成多页出版级PDF）",
        "example": {"op": "pages", "action": "add", "title": "Scheme 2"},
    },
    {
        "op": "layers",
        "domain": "layout",
        "keywords": "layer hide show lock visibility structures annotations highlights 图层 隐藏 显示 锁定 分层",
        "one_liner": "语义图层显隐与批量锁定（structures/annotations/highlights/diagrams或自定义层，隐藏后所有导出格式同步生效）",
        "example": {"op": "layers", "action": "set_visible", "layer": "highlights", "visible": False},
    },
    {
        "op": "remove_bg",
        "domain": "materials",
        "keywords": "remove background cutout transparent png white matte alpha 去白底 抠图 透明底 素材",
        "one_liner": "纯离线边缘防误抠一键去白底转透明PNG（不抠穿内部白色药丸/烧瓶），可选直接收录素材库享轮廓磁吸",
        "example": {"op": "remove_bg", "image_path": "pill.png", "vault_alias": "my_pill"},
    },
    # 12. Core Editing, Mechanisms, Stereochemistry, Layout & Reference (Full Legacy Coverage)
    {
        "op": "grow",
        "domain": "structure",
        "keywords": "grow attach substituent add group atom 生长 接基团 添加 取代基",
        "one_liner": "按自然键角在指定原子位点生长常见官能团或SMARTS/SMILES片段",
        "example": {"op": "grow", "mol": "m1", "atom_ref": 1, "group": "OBn", "stereo": "wedge"},
    },
    {
        "op": "expand",
        "domain": "structure",
        "keywords": "expand abbreviation group full structure 展开 缩写 基团 完整结构",
        "one_liner": "把画布上的基团缩写（含自定义缩写如STol/ABz）原地展开为全原子化学结构",
        "example": {"op": "expand", "mol": "m1", "atom_ref": "STol"},
    },
    {
        "op": "contract",
        "domain": "structure",
        "keywords": "contract collapse abbreviation group 折叠 缩写 基团 简写",
        "one_liner": "把画布上已展开的基团片段折叠回干净化学缩写标签",
        "example": {"op": "contract", "mol": "m1", "label": "Ph"},
    },
    {
        "op": "batch_modify",
        "domain": "structure",
        "keywords": "protect protecting group replace modify site bn bz ac tbs boc 保护基 改基团 替换 取代基",
        "one_liner": "按位点批量修改分子上的官能团、保护基（Bn/Bz/Ac/TBS/Boc等）或键型",
        "example": {"op": "batch_modify", "mol": "m1", "edits": [{"atom_ref": "O", "group": "OTBS"}]},
    },
    {
        "op": "electronic",
        "domain": "mechanism",
        "keywords": "charge radical lone pair formal charge 电荷 自由基 孤对电子",
        "one_liner": "在指定原子上标注电荷（+/-）、自由基单电子点或孤对电子",
        "example": {"op": "electronic", "mol": "m1", "atom_ref": "O", "feature": "lone_pair"},
    },
    {
        "op": "special_bond",
        "domain": "structure",
        "keywords": "bond wedge hash dashed bold wavy coordinate 楔键 虚键 虚线键 加粗键 波浪键 配位键",
        "one_liner": "修改任意两原子间化学键为楔键、虚键、虚线、加粗、波浪、配位或空心楔键",
        "example": {"op": "special_bond", "mol": "m1", "u_ref": 1, "v_ref": 2, "kind": "wedge"},
    },
    {
        "op": "cip",
        "domain": "stereo_3d",
        "keywords": "cip r s e z stereocenter chiral annotate 手性 构型 标注",
        "one_liner": "自动计算并在分子旁标注所有(R)/(S)手性中心与(E)/(Z)构型",
        "example": {"op": "cip", "mol": "m1", "annotate": True},
    },
    {
        "op": "push_arrow",
        "domain": "mechanism",
        "keywords": "curved arrow electron push mechanism fishhook 弯箭头 电子转移 机理 单电子 鱼钩箭头",
        "one_liner": "按原子/孤对电子/化学键位置自动画电子转移弯箭头（支持双电子和单电子鱼钩）",
        "example": {"op": "push_arrow", "source": "m1:O", "target": "m1:2", "electrons": 2},
    },
    {
        "op": "ts_bond",
        "domain": "mechanism",
        "keywords": "transition state partial bond dagger bracket 过渡态 虚线成键 断键 方括号",
        "one_liner": "画过渡态虚线成键/断键，并可加上 ‡ 符号或过渡态方括号",
        "example": {"op": "ts_bond", "mol": "m_ts", "u_ref": 1, "v_ref": 3, "add_brackets": True},
    },
    {
        "op": "chain",
        "domain": "structure",
        "keywords": "acyclic chain zigzag carbon alkane 碳链 锯齿链 长链 烷基",
        "one_liner": "画任意长度标准120°锯齿碳链，支持从指定原子继续延伸与末端挂官能团",
        "example": {"op": "chain", "length": 8, "terminal_group": "CO2Me"},
    },
    {
        "op": "invert_stereo",
        "domain": "stereo_3d",
        "keywords": "invert stereocenter chiral wedge hash 翻转手性 构型反转 手性中心",
        "one_liner": "翻转指定手性中心构型（R<->S）并自动校验CIP结果",
        "example": {"op": "invert_stereo", "mol": "m1", "atom_ref": 2},
    },
    {
        "op": "flip_ez",
        "domain": "stereo_3d",
        "keywords": "flip double bond e z cis trans alkene 顺反 异构 双键翻转",
        "one_liner": "沿双键轴无畸变镜像翻转一侧取代基实现(E)<->(Z)构型切换（可省bond_ref自动找首条双键）",
        "example": {"op": "flip_ez", "mol": "alkene1", "bond_ref": "2-3"},
    },
    {
        "op": "orbital",
        "domain": "mechanism",
        "keywords": "orbital p sp3 lobe phase homo lumo 轨道 p轨道 电子云 相位",
        "one_liner": "在指定原子绘制带正负相位填充的p/sp3/s电子云轨道",
        "example": {"op": "orbital", "mol": "m1", "atom_ref": 1, "kind": "p", "angle_deg": 90},
    },
    {
        "op": "delocalized_ring",
        "domain": "structure",
        "keywords": "aromatic circle delocalized ring benzene 芳香圆环 离域环 苯环画圈",
        "one_liner": "为指定芳香环添加标准离域内切圆环或虚线弧",
        "example": {"op": "delocalized_ring", "mol": "m1", "ring_id": "R1", "style": "circle"},
    },
    {
        "op": "polymer",
        "domain": "materials",
        "keywords": "polymer repeat bracket n homopolymer 高分子 聚合物 重复单元 方括号",
        "one_liner": "为分子添加标准高分子重复单元括号与角标n",
        "example": {"op": "polymer", "mol": "monomer", "repeat_label": "n"},
    },
    {
        "op": "biopolymer",
        "domain": "medchem",
        "keywords": "peptide dna rna sequence amino acid 多肽 序列 核酸 珠串",
        "one_liner": "把多肽/DNA/RNA序列画成标准全化学结构或彩色圆珠链示意图",
        "example": {"op": "biopolymer", "sequence": "Ala-Gly-Phe-Ser", "mode": "beads"},
    },
    {
        "op": "bond_cut",
        "domain": "mechanism",
        "keywords": "bond cut wavy retrosynthesis disconnection cleavage 断键 波浪截断 逆合成 切断",
        "one_liner": "在指定化学键中点画红色波浪或斜线断键标记（用于逆合成/代谢裂解示意）",
        "example": {"op": "bond_cut", "mol": "m1", "bond_ref": "1-2", "style": "wavy", "label": "C-N cleavage"},
    },
    {
        "op": "spatial_shape",
        "domain": "medchem",
        "keywords": "pocket enzyme active site highlight cloud shading 口袋 酶活性位点 背景色块 阴影",
        "one_liner": "在分子周围或底层添加酶口袋、光晕或半透明空间区域标注",
        "example": {"op": "spatial_shape", "kind": "pocket", "target": "m1", "label": "Hydrophobic pocket"},
    },
    {
        "op": "sphere_cap",
        "domain": "structure",
        "keywords": "sphere cap ball sugar solid support resin 小球 缩写球 固相载体 糖球",
        "one_liner": "在指定原子端接上3D质感彩色小球缩写或固相树脂微球",
        "example": {"op": "sphere_cap", "mol": "m1", "atom_ref": 1, "label": "Bn", "color": "#2563EB"},
    },
    {
        "op": "enumerate_r_groups",
        "domain": "layout",
        "keywords": "r group markush enumerate scope library 取代基枚举 底物库 批量生成",
        "one_liner": "基于母核模板和R基列表一键批量衍生出整齐对齐的底物网格",
        "example": {"op": "enumerate_r_groups", "template_mol": "core", "variants": [{"label": "2a", "replace": {"R": "Me"}}, {"label": "2b", "replace": {"R": "OMe"}}], "cols": 3},
    },
    {
        "op": "variable_attach",
        "domain": "structure",
        "keywords": "variable attachment markush ring unspecified position 可变连接 环中心伸出 马库什",
        "one_liner": "从芳香环中心向外引出可变位点取代键（Markush通用结构）",
        "example": {"op": "variable_attach", "mol": "m1", "group": "R", "ring_id": "R1"},
    },
    {
        "op": "eta_coord",
        "domain": "materials",
        "keywords": "eta coordination ferrocene metallocene organometallic 配位 二茂铁 金属有机",
        "one_liner": "从环中心引出金属有机η-配位键（支持二茂铁/芳烃-Pd/Ru配合物）",
        "example": {"op": "eta_coord", "mol": "cp1", "metal": "Pd", "hapticity": "η5"},
    },
    {
        "op": "atom_numbers",
        "domain": "structure",
        "keywords": "atom number numbering label index 原子编号 序号 标号",
        "one_liner": "一键开启或隐藏分子的原子编号（可设前缀与仅碳原子编号）",
        "example": {"op": "atom_numbers", "mol": "m1", "show": True, "prefix": "C"},
    },
    {
        "op": "energy_profile",
        "domain": "mechanism",
        "keywords": "dft energy profile pes barrier reaction coordinate 能量面 能垒图 自由能 势能面",
        "one_liner": "绘制出版级DFT自由能阶梯图（支持多条竞争路径、ΔG‡标注与单路径states简写）",
        "example": {"op": "energy_profile", "states": [{"label": "SM", "energy": 0.0}, {"label": "TS1", "energy": 18.4, "is_ts": True}, {"label": "Prod", "energy": -12.6}], "title": "DFT Profile"},
    },
    {
        "op": "scale_axis",
        "domain": "analysis",
        "keywords": "scale axis pka redox bde rrv timeline 标尺 氧化还原电位 键解离能 时间轴",
        "one_liner": "绘制横向或纵向数值标尺/渐变色条（pKa、氧化还原电位、BDE、RRV或历史时间轴）",
        "example": {"op": "scale_axis", "entries": [{"value": -0.5, "label": "A"}, {"value": 0.8, "label": "B"}], "unit": "V vs SCE", "title": "Redox Scale"},
    },
    {
        "op": "screening_table",
        "domain": "layout",
        "keywords": "table screening optimization condition yield 表格 筛选表 条件优化 产率表",
        "one_liner": "直接生成顶刊三线式条件筛选表格并支持高亮最优条目",
        "example": {"op": "screening_table", "headers": ["Entry", "Cat.", "Yield"], "rows": [["1", "Pd(OAc)2", "45%"], ["2", "Pd(PPh3)4", "92%"]], "highlight_rows": [1]},
    },
    {
        "op": "scientific_icon",
        "domain": "materials",
        "keywords": "icon led sun flame ice balloon flow coil electrodes flask photo_lamp screw_bulb wave_bundle bulb light waves 图标 光催化 灯泡 螺口灯 光波 正弦波 加热 冰浴 气球 流动化学",
        "one_liner": "插入光催化螺口蓝灯泡+6条光波(screw_bulb)、现代柔光球灯+5条光波(photo_lamp)、LED、太阳、火焰、冰浴、气球、盘管、电极等矢量实验图标",
        "example": {"op": "scientific_icon", "kind": "screw_bulb", "size_bl": 2.75, "at_bl": [0, 0]},
    },
    {
        "op": "noncovalent",
        "domain": "mechanism",
        "keywords": "hbond hydrogen bond steric clash noe noesy hmbc 氢键 非共价 空间位阻 相互作用",
        "one_liner": "绘制氢键虚线、空间位阻红折线、双头弯弧NOESY/HMBC相互作用箭头",
        "example": {"op": "noncovalent", "source": "m1:O", "target": "m2:N", "kind": "hbond", "label": "2.8 Å"},
    },
    {
        "op": "fork_arrow",
        "domain": "reaction",
        "keywords": "fork branch divergent arrow 分叉箭头 发散合成 多分支反应",
        "one_liner": "从一个原料分叉引出多条带各自反应条件的发散合成箭头",
        "example": {"op": "fork_arrow", "source": "sm", "targets": ["p1", "p2"], "labels": ["Path A", "Path B"]},
    },
    {
        "op": "align_items",
        "domain": "layout",
        "keywords": "align left right top bottom center ring 对齐 居中 顶对齐 底对齐 主环对齐",
        "one_liner": "按ChemDraw手感的10种对齐模式（含主环中心对齐）整齐对齐多个对象",
        "example": {"op": "align_items", "names": ["m1", "m2", "m3"], "mode": "ring_center_y"},
    },
    {
        "op": "distribute_items",
        "domain": "layout",
        "keywords": "distribute spacing gap horizontal vertical 均分 间距 等距排列 排版",
        "one_liner": "一键按净间距或中心距等距横向/纵向均分多个对象",
        "example": {"op": "distribute_items", "names": ["m1", "m2", "m3"], "mode": "horiz_gaps", "gap_bl": 1.8},
    },
    {
        "op": "align_grid",
        "domain": "layout",
        "keywords": "grid layout matrix rows cols 网格 排版 矩阵 多列",
        "one_liner": "把多个分子或底物一键规整排布成指定列数的出版级网格",
        "example": {"op": "align_grid", "names": ["m1", "m2", "m3", "m4"], "cols": 2, "col_gap_bl": 2.0},
    },
    {
        "op": "snap_attach",
        "domain": "layout",
        "keywords": "snap attach magnetic anchor connect 磁吸 吸附 拼接 锚点",
        "one_liner": "把任意仪器、分子或素材按语义锚点精准磁吸拼接在一起",
        "example": {"op": "snap_attach", "source": "condenser:bottom", "target": "rbf:neck"},
    },
    {
        "op": "vault_save_selection",
        "domain": "extensibility",
        "keywords": "vault save asset library component 素材库 保存 组件 收藏",
        "one_liner": "把当前画布选中的组合图形存入本地素材库供日后一键复用",
        "example": {"op": "vault_save_selection", "names": ["m1"], "alias": "my_core", "category": "课题组母核"},
    },
    {
        "op": "vault_place",
        "domain": "extensibility",
        "keywords": "vault place insert asset 素材库 插入 复用 贴图",
        "one_liner": "从本地素材库按名称取出图形或透明抠图素材并放到画布指定位置",
        "example": {"op": "vault_place", "alias": "my_core", "at_bl": [0, 0]},
    },
    {
        "op": "book_bind_style",
        "domain": "publishing",
        "keywords": "book thesis style journal acs unified 论文 模板 统一样式 期刊格式",
        "one_liner": "为论文或整套配图绑定统一的期刊/学位论文格式模板",
        "example": {"op": "book_bind_style", "style_id": "acs_1996"},
    },
    {
        "op": "book_audit",
        "domain": "publishing",
        "keywords": "book audit consistency check thesis 论文 体检 统稿 查错 一致性",
        "one_liner": "批量检查整套论文配图的字体、键长、线宽和化合物编号是否统一",
        "example": {"op": "book_audit"},
    },
    {
        "op": "add_mol",
        "domain": "structure",
        "keywords": "add mol place smiles molecule structure right below 放分子 加分子 画结构 相对排版",
        "one_liner": "用 SMILES 或化学名直接把分子放到画布上，支持 right_of/below/align_cx 相对排版",
        "example": {"op": "add_mol", "smiles": "c1ccccc1O", "as": "m1", "at_bl": [0, 0]},
    },
    {
        "op": "add_text",
        "domain": "layout",
        "keywords": "text title caption label note 文字 标题 注释 编号 脚注",
        "one_liner": "在画布任意位置或指定对象上下左右添加标题、编号或说明文字",
        "example": {"op": "add_text", "content": "a) Classical reaction", "at_bl": [0, 0], "bold": True},
    },
    {
        "op": "add_box",
        "domain": "layout",
        "keywords": "box frame dashed border this work highlight 边框 虚线框 外框 分组框",
        "one_liner": "给一组画布对象套实线框、虚线框或带标题缺口的框（如 THIS WORK）",
        "example": {"op": "add_box", "targets": ["m1", "m2"], "shape": "broken_frame", "dashed": True, "label": "THIS WORK"},
    },
    {
        "op": "add_arrow",
        "domain": "reaction",
        "keywords": "arrow reaction condition above below 箭头 反应箭头 条件",
        "one_liner": "在两个分子或坐标之间画反应箭头并填写上下反应条件",
        "example": {"op": "add_arrow", "source": "sm", "target": "prod", "above": "Pd cat.", "below": "THF, rt"},
    },
    {
        "op": "set_label",
        "domain": "structure",
        "keywords": "set label rename atom group color 改基团 改标签 换原子 着色",
        "one_liner": "把分子上指定编号或元素的原子改成任意基团标签并可单独着色",
        "example": {"op": "set_label", "mol": "m1", "target": "Br", "label": "[O]", "color": "#DC2626"},
    },
    {
        "op": "atom_dot",
        "domain": "mechanism",
        "keywords": "dot marker carbon tracking highlight atom 圆点 追踪点 标点 位点标记",
        "one_liner": "在分子指定原子顶点打彩色实心或空心小圆点（追踪迁移碳或反应位点）",
        "example": {"op": "atom_dot", "mol": "m1", "atoms": [1, 2], "color": "#D97706"},
    },
    {
        "op": "coord_complex",
        "domain": "structure",
        "keywords": "metal complex coordination octahedral dative fe pd ir ru ligand bracket hbond 配合物 过渡金属 铁 钯 配位键 配位箭头 氢键桥 方括号",
        "one_liner": "通用过渡金属配合物搭积木：中心金属 + 任意方位配体（配位箭头/楔键/虚楔/三键）+ 氢键桥 + 单层电荷方括号与图题，全原生 ChemDraw 可编辑",
        "example": {
            "op": "coord_complex",
            "center": "Fe(III)",
            "ligands": [
                {"id": "L1", "dir": "up", "bond": "single", "spec": "OC(=O)CF3"},
                {"id": "L2", "dir": "right", "bond": "dative", "spec": "N#C-CH3"},
            ],
            "bracket": {"charge": "+"},
            "caption": "Photoactive species",
        },
    },
    {
        "op": "cycle_badge",
        "domain": "reaction",
        "keywords": "cycle badge catalysis ring emblem toc iron copper photo 催化循环 催化徽章 单环 环箭头 toc",
        "one_liner": "画出顶刊 TOC 风格的单环催化循环徽章（开口平滑圆弧箭头 + 居中多行粗体标题）",
        "example": {"op": "cycle_badge", "label": "Iron\nCatalysis", "radius_bl": 1.65, "color": "#7E0066"},
    },
    {
        "op": "block_arrow",
        "domain": "reaction",
        "keywords": "block arrow thick flow toc modern rounded 粗箭头 实心箭头 圆头箭头 流程箭头 toc",
        "one_liner": "画出顶刊 TOC 风格的圆头实心粗流程箭头，支持自动居中与相对排版",
        "example": {"op": "block_arrow", "length_bl": 1.5, "color": "#4B6F94", "right_of": "m1", "align_y": "m1"},
    },
    {
        "op": "set_palette",
        "domain": "style",
        "keywords": "palette color theme toc restraint navy plum nature jacs 配色 色盘 双色 克制 顶刊配色",
        "one_liner": "在画布上锁定克制双色/三色顶刊色盘（如 navy_plum / slate_crimson / teal_coral），避免元素配色杂乱",
        "example": {"op": "set_palette", "palette": "navy_plum"},
    },
    {
        "op": "look",
        "domain": "layout",
        "keywords": "look inspect perceive canvas preview minimap collision 看画布 感知 体检 碰撞 占位图 预览",
        "one_liner": "实时查看当前画布（视觉模式直出图片，纯文本模式返回固定画布触觉感知、碰撞提醒与微型占位图）",
        "example": {"op": "look", "perceive": "vision"},
    },
    {
        "op": "reaction_row",
        "domain": "reaction",
        "keywords": "reaction row scheme line reactants products arrow box notes 反应行 反应式 顺着画 整行 接续",
        "one_liner": "一笔顺着画一整条中线对齐的反应行（反应物→自适应条件箭头→产物，可自带虚线包框和右侧注释，零猜坐标）",
        "example": {"op": "reaction_row", "reactants": [{"query": "C1=CCCCC1", "name": "sm", "orient": "double_top"}], "products": [{"query": "O=C1CCCC1", "name": "prod"}], "arrow": {"above": "O3, DMS"}},
    },
    {
        "op": "wrap_box",
        "domain": "layout",
        "keywords": "wrap box frame dashed broken_frame this work avoid overlap 包框 虚线框 标题缺口 框选 自动防撞",
        "one_liner": "框选画布上已有对象自动紧贴包框（支持实线/虚线/顶部缺口标题框，同名自动更新，可自动推开撞边邻居）",
        "example": {"op": "wrap_box", "targets": ["sm", "arr", "prod"], "name": "work_box", "label": "THIS WORK", "style": "broken_frame", "avoid_overlap": True},
    },
    {
        "op": "clear_overlap",
        "domain": "layout",
        "keywords": "clear overlap push away collision separate 推开 让开 避让 去重叠 解决碰撞",
        "one_liner": "把撞到邻居的对象（或整组）沿指定或最近方向一把推开到安全间距，无需手算坐标",
        "example": {"op": "clear_overlap", "target": "notes_1", "from": "work_box", "side": "right"},
    },
    {
        "op": "nudge",
        "domain": "layout",
        "keywords": "nudge move shift direction arrow key 微移 挪动 方向键 平移",
        "one_liner": "像按方向键一样相对微调单个或一组对象位置（上/下/左/右）",
        "example": {"op": "nudge", "target": "cap_1", "direction": "up", "distance_bl": 0.5},
    },
    {
        "op": "match_width",
        "domain": "layout",
        "keywords": "match width fit table divider span align 贴宽 贴合宽度 拉齐表格 匹配宽度",
        "one_liner": "让表格、分割线或边框自动贴合参考对象组的左右宽度并居中对齐，彻底杜绝越界",
        "example": {"op": "match_width", "target": "t1_table", "to": ["t1_1a", "t1_3a"]},
    },
    {
        "op": "rotate",
        "domain": "structure",
        "keywords": "rotate turn spin angle 旋转 转动 摆正 角度",
        "one_liner": "将画布上已有分子原地顺时针旋转指定角度（如 90° / -90° / 180°）",
        "example": {"op": "rotate", "mol": "m1", "deg": 90},
    },
    {
        "op": "flip_h",
        "domain": "structure",
        "keywords": "flip horizontal mirror left right 水平翻转 左右镜像 翻面",
        "one_liner": "将画布上已有分子原地左右镜像翻转（默认自动保手性互换楔虚键）",
        "example": {"op": "flip_h", "mol": "m1"},
    },
    {
        "op": "flip_v",
        "domain": "structure",
        "keywords": "flip vertical mirror top bottom 垂直翻转 上下镜像 倒转",
        "one_liner": "将画布上已有分子原地上下翻转（默认自动保手性互换楔虚键）",
        "example": {"op": "flip_v", "mol": "m1"},
    },
    {
        "op": "orient",
        "domain": "structure",
        "keywords": "orient pose lock align double_top double_right carbonyl_right 摆正 朝向 锁骨架",
        "one_liner": "一键把已有分子按化学语义摆正（双键置顶/置右、羰基朝右）或锁骨架对齐到参考分子",
        "example": {"op": "orient", "mol": "prod", "align_pose_to": "sm"},
    },
    {
        "op": "delete",
        "domain": "layout",
        "keywords": "delete remove erase clear 删除 移除 擦掉",
        "one_liner": "从画布原地删除一个或多个指定名称的对象",
        "example": {"op": "delete", "target": "old_box"},
    },
    {
        "op": "demo_step",
        "domain": "mechanism",
        "keywords": "demo step mechanism playback explain animation frame_step 演示 分步 机理 讲解 播放 动画 教学",
        "one_liner": "给反应机理各阶段标出第 1..N 步及每步通俗解说词，供桌面端与右侧画板上一步/下一步/自动播放演示机理",
        "example": {"op": "demo_step", "step": 1, "targets": ["sm", "arr1", "int1"], "title": "第1步：氧化加成", "explanation": "Pd(0) 插入 C-Br 键形成四配位 Pd(II) 中间体。", "focus": True},
    },
    {
        "op": "transform_item",
        "domain": "layout",
        "keywords": "transform scale resize stretch width height rotate flip mirror 高矮 宽窄 缩放 拉伸 旋转 翻转 变形 自由缩放",
        "one_liner": "对画布上任意元素（分子/箭头/弯箭头/括号/方框/图谱/仪器/矢量图形）自由等比或独立宽高缩放、旋转与镜像",
        "example": {"op": "transform_item", "target": "my_box", "scale_x": 1.4, "scale_y": 0.75, "anchor": "center"},
    },
    {
        "op": "style_item",
        "domain": "style",
        "keywords": "style line_width head_size head_width bend monochrome bw grayscale color fill stroke opacity dashed 粗细 箭头大小 箭身粗细 弧度 弯曲度 黑白 灰度 颜色 填充 透明度 虚线",
        "one_liner": "对任意元素独立调节线宽粗细、箭头大小与胖瘦、箭长与弯曲弧度、描边/填充色、虚线以及一键纯黑白/灰度发表态",
        "example": {"op": "style_item", "target": "arr1", "line_width": 2.4, "head_size": 360, "head_width": 180, "monochrome": True},
    },
    {
        "op": "edit_bond",
        "domain": "structure",
        "keywords": "bond properties line_width bold_width spacing double_position length angle swap dash opacity 单键 粗细 双键间距 拉长键 扳键角 虚线 翻边",
        "one_liner": "单独调节分子内任意一根键的粗细、双键间距、双键左右偏移、虚线节奏、透明度、独立长度和键角（不动母核）",
        "example": {"op": "edit_bond", "mol": "m1", "bond": "b1", "line_width": 1.8, "double_position": "Right", "length_scale": 1.35},
    },
    {
        "op": "edit_atom",
        "domain": "structure",
        "keywords": "atom properties show_h ch3 ch2 move nudge font size bold italic charge radical isotope 单原子 显式氢 移动原子 字体 电荷 同位素",
        "one_liner": "单独移动任意原子坐标、显示/隐藏骨架碳的显式氢（CH3/CH2/CH）、改局部字体字号粗斜体、电荷/自由基/同位素",
        "example": {"op": "edit_atom", "mol": "m1", "atom": 1, "show_h": True, "color": "#B83227", "bold": True},
    },
    {
        "op": "doc_settings",
        "domain": "style",
        "keywords": "document settings bond_length line_width bold_width bond_spacing hash_spacing font 文档设置 全局键长 线宽 双键间距 字体",
        "one_liner": "自由修改文档级全局键长、线宽、粗键宽、双键间距、虚线间距、字体与字号（等价 ChemDraw Document Settings）",
        "example": {"op": "doc_settings", "bond_length": 16.0, "line_width": 0.75, "bond_spacing": 20.0, "font_family": "Helvetica"},
    },
    {
        "op": "copy_style",
        "domain": "style",
        "keywords": "eyedropper copy paste style match format 样式吸管 格式刷 复制样式 批量统一",
        "one_liner": "像格式刷/样式吸管一样，把源对象的整套粗细、颜色、字体、箭头头身尺寸一键同步给任意目标或同类全部元素",
        "example": {"op": "copy_style", "source": "arr1", "targets": "all:arrow"},
    },
    {
        "op": "draw_primitive",
        "domain": "graphics",
        "keywords": "draw primitive line bezier curve polygon rect oval gradient arrow freeform 自由矢量 贝塞尔 曲线 多边形 渐变 任意形状",
        "one_liner": "在活画布直接绘制任意参数的自由矢量图元（线条/贝塞尔曲线/渐变矩形/椭圆/多边形/自定义头身箭头），免写外挂脚本",
        "example": {"op": "draw_primitive", "kind": "rect", "at_bl": [0, 0], "width_bl": 4, "height_bl": 2, "fill_gradient": ["#DBEAFE", "#FFFFFF"], "corner_radius": 6},
    },
    {
        "op": "edit_vertices",
        "domain": "graphics",
        "keywords": "vertex vertices edit control point polygon curve reshape 顶点 控制点 增删顶点 改形状",
        "one_liner": "对任意多边形、贝塞尔曲线或复合图子部件直接逐顶点移动、插入、删除控制点",
        "example": {"op": "edit_vertices", "target": "poly1", "move": {"0": [0.4, -0.3]}},
    },
    {
        "op": "inspect_parts",
        "domain": "layout",
        "keywords": "inspect parts subelement children breakdown 查看子元素 部件 拆解",
        "one_liner": "列出任意复合图形内部所有可单独编辑的子部件编号（线条/多边形/箭头/圆/矩形/文字）",
        "example": {"op": "inspect_parts", "target": "cat_cycle_arcs"},
    },
    {
        "op": "edit_part",
        "domain": "style",
        "keywords": "edit part subelement arrowhead line text partial 局部修改 子部件 单改箭头 单改线条 改文字 删部件",
        "one_liner": "免拆散直接点射修改复合图形里的单个或某类子元素（如 all_arrowheads 缩箭头、all_lines 加粗、改单个文字或删除某线条）",
        "example": {"op": "edit_part", "target": "cat_cycle_arcs", "part": "all_arrowheads", "scale": 0.65, "color": "#000000"},
    },
    {
        "op": "explode_item",
        "domain": "layout",
        "keywords": "explode ungroup break apart decompose 拆散 解组 拆分元素",
        "one_liner": "把任意复合矢量图形一键拆散为画布上各自独立的线条、多边形、圆与文字对象，像 ChemDraw 解组一样逐个自由拖改",
        "example": {"op": "explode_item", "target": "zt_ts"},
    },
    {
        "op": "ui_layout",
        "domain": "extensibility",
        "keywords": "toolbar panel floating dock pin unpin custom ui 工具栏 浮窗 面板 自定义 固定 常用工具 分子信息",
        "one_liner": "把常用功能放到桌面「常用工具」面板，或打开/拖出「分子信息」「对齐与微调」独立浮窗",
        "example": {"op": "ui_layout", "action": "pin", "tool": "tlc_plate"},
    },
    {
        "op": "wave_bundle",
        "domain": "graphics",
        "keywords": "wave waves photon irradiation hv light laser sine 波浪 光波 光照 激光 辐射 正弦波",
        "one_liner": "在任意位置/角度绘制参数完全自由的纯矢量光波/辐射正弦波束（条数、宽高、周期、振幅、颜色、线宽与末端箭头均可调）",
        "example": {"op": "wave_bundle", "count": 6, "width_bl": 1.35, "height_bl": 1.95, "cycles": 5.0, "color": "#0281FF", "right_of": "bulb", "align_y": "bulb"},
    },
    {
        "op": "add_mol",
        "domain": "structures",
        "keywords": "3d cage bridged bicyclic adamantane norbornene cubane bcp quinuclidine selectfluor perspective crossing 3D桥环 笼状 金刚烷 降冰片烯 立方烷 透视投影 自动交叉",
        "one_liner": "给任意 SMILES 传 view_3d=true（或指定 azimuth_deg/elevation_deg/perspective），自动做 3D 构象投影并注入 CrossingBonds 白色断口",
        "example": {"op": "add_mol", "smiles": "C12CC3CC(C1)CC(C2)C3", "as": "adamantane", "view_3d": True, "at_bl": [0, 0]},
    },
    {
        "op": "dual_cycle",
        "domain": "reactions",
        "keywords": "dual cycle interlocked figure8 figure-8 LMCT HAT XAT SET catalytic photoredox 双催化循环 8字形 互锁循环 双环机理",
        "one_liner": "一键搭建 8 字形连续交叉（mode=figure8_badge）或切线桥接双催化循环，支持扁平/3D彩球节点、分子节点、圆角黑块徽章与多路切线支路",
        "example": {"op": "dual_cycle", "mode": "figure8_badge", "shared": "A", "left": {"radius_bl": 3.4, "cw": True, "nodes": [{"text": "Fe^II", "sphere": True, "flat": True, "fill": "#B91C1C", "label_color": "#FFFFFF"}]}, "right": {"radius_bl": 3.4, "cw": False, "nodes": [{"text": "S^•", "sphere": True, "flat": True, "fill": "#4C63E6", "label_color": "#FFFFFF"}]}},
    },
    {
        "op": "branch_at",
        "domain": "reactions",
        "keywords": "branch tangent arc exit enter catalytic cycle fork 切线分支 催化循环进出箭 弧上分叉",
        "one_liner": "在任意催化循环圆弧或样条曲线的 t 位置（0~1）以严格 0° 切线平滑引出或汇入弯箭，大偏转角自动升级为 Bézier 零折角曲线",
        "example": {"op": "branch_at", "arc": "arc_1", "t": 0.5, "to": "prod1", "direction": "exit", "badge": {"text": "C", "style": "round_square", "fill": "#000000"}},
    },
    {
        "op": "spline_arrow",
        "domain": "reactions",
        "keywords": "spline bezier curve s-curve c2 smooth arrow merge fork badge 样条曲线 贝塞尔弯箭 S形曲线 平滑绕行 催化路径",
        "one_liner": "绘制一等原生 ChemDraw 三次样条/贝塞尔弯箭（全局 C2 最小弯曲能量），支持途经对象侧边绕行、贴合已有曲线切向、挂条件文字与圆角徽章",
        "example": {"op": "spline_arrow", "points": ["sub", {"item": "badge_B", "side": "right", "offset_bl": 0.4}, "prod"], "badge": {"text": "C", "style": "round_square"}},
    },
    {
        "op": "reaction_junction",
        "domain": "reactions",
        "keywords": "reaction junction merge fork convergent divergent dual pathway competitive hat xat 反应汇合 分叉枢纽 多底物合流 竞争路径 平行分叉 双路径机理",
        "one_liner": "一键构建零交叉、0° 切向平滑的多进多出反应汇合/分叉枢纽（覆盖多进单出合流、单进多出分叉、多进多出竞争机理），自动求解枢纽位置、主干流向与曲线张力",
        "example": {"op": "reaction_junction", "inputs": ["alkene", "radical"], "outputs": [{"to": "cycle_node", "arrowhead": "None"}, {"to": "prod_X", "badge": {"text": "C", "style": "round_square"}}]},
    },
    {
        "op": "swap_substituents",
        "domain": "structures",
        "keywords": "swap substituents flip branch conformation isomer orientation 互换取代基 交换分支 构象翻转 调整支链方向",
        "one_liner": "围绕同一母原子直接互换两个非环取代基子树的空间朝向（连同球体帽标与终端标签方向一并翻转），不破坏键长键角与手性拓扑",
        "example": {"op": "swap_substituents", "mol": "prod", "a": ":4", "b": ":1"},
    },
    {
        "op": "atom_highlight",
        "domain": "style",
        "keywords": "highlight halo atom circle ring capsule stroke 原子圆晕 描边圆圈 沿键胶囊 局部高亮",
        "one_liner": "给分子中指定原子加淡色填色+可选细边框圆晕（如淡蓝底蓝圈 H/X）、沿键胶囊或芳环淡彩填色",
        "example": {"op": "atom_highlight", "mol": "prod", "match": "H", "color": "#BFDBFE", "opacity": 0.45, "stroke": "#60A5FA", "radius_bl": 0.48},
    },
    {
        "op": "sphere_node",
        "domain": "graphics",
        "keywords": "sphere flat circle node catalyst metal ball 扁平圆球 3D彩球 催化节点",
        "one_liner": "在画布任意位置放置扁平纯色（flat=true）或 3D 高光渐变圆球物种节点（如 Fe^II、S•、Pd(0)）",
        "example": {"op": "sphere_node", "label": "Fe^II", "flat": True, "color": "#C00028", "label_color": "#FFFFFF", "radius_bl": 0.72, "at_bl": [0, 0]},
    },
)


def _score_card(card: Dict[str, Any], q_tokens: Sequence[str], raw_q: str) -> int:
    hay = f"{card['op']} {card['domain']} {card['keywords']} {card['one_liner']}".lower()
    score = 0
    if raw_q in card["op"].lower():
        score += 12
    if raw_q in hay:
        score += 8
    for tk in q_tokens:
        if tk in card["op"].lower():
            score += 6
        elif tk in hay:
            score += 3
    return score


def discover_capabilities(
    query: str = "",
    *,
    domain: str = "",
    limit: int = 8,
    home: Optional[Any] = None,
) -> Dict[str, Any]:
    """Self-describing zero-manual capability discovery for any AI Agent.

    - Empty query: returns a compact domain overview + top universal entry points.
    - Natural Chinese/English intent query: returns Top-K copy-pasteable JSON recipes + matching custom assets/motifs.
    """
    q = str(query or "").strip().lower()
    dom = str(domain or "").strip().lower()
    max_n = max(1, min(20, int(limit)))

    pool = [c for c in CAPABILITY_CARDS if not dom or c["domain"] == dom]
    if not q:
        domains: Dict[str, List[str]] = {}
        for c in pool:
            domains.setdefault(c["domain"], []).append(c["op"])
        # Also report any user/Agent custom extensions so Agent knows what's already installed locally
        custom_summary = _collect_local_extensions(home=home)
        return {
            "ok": True,
            "hint": "Pass query='<intent>' (e.g. '电池', 'polymer', '缩写', '当量', '对齐', 'MOF') to get copy-pasteable 1-line JSON recipes.",
            "domains": domains,
            "local_extensions": custom_summary,
            "featured": [
                {"op": c["op"], "one_liner": c["one_liner"], "example": c["example"]}
                for c in pool[:max_n]
            ],
        }

    q_tokens = [t for t in q.replace(",", " ").replace("，", " ").replace("_", " ").replace("-", " ").split() if t]
    scored: List[Tuple[int, Dict[str, Any]]] = []
    for c in pool:
        sc = _score_card(c, q_tokens, q)
        if sc > 0:
            scored.append((sc, c))
    scored.sort(key=lambda x: x[0], reverse=True)
    matches = [
        {"op": c["op"], "domain": c["domain"], "one_liner": c["one_liner"], "example": c["example"]}
        for _, c in scored[:max_n]
    ]

    # Include matching built-in materials/biomed kinds & user custom motifs/nicknames inline!
    extra_hints: Dict[str, Any] = {}
    try:
        from .materials_motifs import MATERIALS_MOTIF_CATALOG, list_custom_motifs

        mat_hits = [
            {"kind": k, "zh": v["zh"], "anchors": v["anchors"]}
            for k, v in MATERIALS_MOTIF_CATALOG.items()
            if q in f"{k} {v['domain']} {v['zh']} {v['summary']}".lower()
            or any(tk in f"{k} {v['domain']} {v['zh']} {v['summary']}".lower() for tk in q_tokens)
        ]
        if mat_hits:
            extra_hints["materials_motif_kinds"] = mat_hits
        cm = list_custom_motifs(query=q, home=home).get("motifs") or []
        if cm:
            extra_hints["custom_motifs"] = cm
    except Exception:
        pass
    try:
        from .chem_polish import list_custom_nicknames

        cn = list_custom_nicknames(query=q, home=home).get("entries") or []
        if cn:
            extra_hints["custom_nicknames"] = [{"abbr": e["abbr"], "smiles": e["smiles"]} for e in cn[:6]]
    except Exception:
        pass

    return {
        "ok": True,
        "query": query,
        "match_count": len(matches),
        "matches": matches,
        **extra_hints,
    }


def _collect_local_extensions(*, home: Optional[Any] = None) -> Dict[str, int]:
    counts = {"custom_nicknames": 0, "custom_motifs": 0, "vault_assets": 0}
    try:
        from .chem_polish import list_custom_nicknames

        counts["custom_nicknames"] = int(list_custom_nicknames(home=home).get("count", 0))
    except Exception:
        pass
    try:
        from .materials_motifs import list_custom_motifs

        counts["custom_motifs"] = int(list_custom_motifs(home=home).get("count", 0))
    except Exception:
        pass
    try:
        from .container_bridge import list_vault_assets

        counts["vault_assets"] = len(list_vault_assets(home=home))
    except Exception:
        pass
    return counts


def suggest_for_unknown_op(bad_op: str) -> str:
    """Return a concise self-healing hint with nearest op & ready-to-run example when an Agent guesses an op."""
    res = discover_capabilities(bad_op, limit=3)
    matches = res.get("matches") or []
    if not matches:
        return (
            f"Unknown op '{bad_op}'. Call {{'op': 'discover', 'query': '<your intent>'}} "
            f"(e.g. 'battery', 'polymer', 'stoich', 'nickname', 'align') to get exact copy-pasteable recipes."
        )
    hints = "; ".join(f"{m['op']} ({m['one_liner']}) e.g. {m['example']}" for m in matches)
    return f"Unknown op '{bad_op}'. Did you mean: {hints}"
