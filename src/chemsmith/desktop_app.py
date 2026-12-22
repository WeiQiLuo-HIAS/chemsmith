"""ChemSmith Native Desktop Application (Pure PySide6 / Qt6 Vector Workstation).

Commercial general-purpose chemistry desktop workstation:
- Zero browser, zero web page, zero HTTP exposure; pure Qt6 native process + system tray.
- Familiar ChemDraw-class professional layout:
  * Full native menu bar (File / Edit / View / Object / Structure / Templates / AI Coaching).
  * Two-row command & formatting toolbar (SMILES/Peptide generator, 4-decimal HRMS analysis,
    stoichiometry calculator, ACS/Nature/Thesis/Slide presets, alignment/distribution, rotation/flip,
    Copy/Paste with desktop ChemDraw & PPT, and live connected AI-session switcher pill).
  * Classic 2-column left chemical tool palette (single/double/triple/wedge/hash/wavy bonds,
    direct benzene/cyclohexane/cyclopentane stamps, atom editor, reaction/eq/retro/no-go arrows,
    mechanism arcs, text, TS brackets, frames, dim/halo brushes, red-pen coaching).
  * Equal-footing multi-discipline template gallery (collapsed by default for clean canvas;
    defaults to General Rings & Heterocycles, with Peptides & Amino Acids, Catalysis & Ligands,
    MedChem 3D Scaffolds, Protecting Groups, Carbohydrates, and Cycles & Charts).
  * Live ChemDraw-style bottom chemical analysis bar (Formula, MW, 4-decimal [M+Na]+ HRMS)
    and 60fps native AI virtual ghost cursor over local authenticated IPC.
"""

from __future__ import annotations

import argparse
import ctypes
import math
import os
import sys
import threading
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from PySide6 import QtCore, QtGui, QtSvg, QtSvgWidgets, QtWidgets
from PySide6.QtCore import (
    QBuffer,
    QEasingCurve,
    QIODevice,
    QMimeData,
    QPoint,
    QPointF,
    QRectF,
    Qt,
    QTimer,
    QUrl,
    QVariantAnimation,
    Signal,
)
from PySide6.QtGui import (
    QAction,
    QBrush,
    QColor,
    QDrag,
    QIcon,
    QKeySequence,
    QPainter,
    QPainterPath,
    QPen,
    QPixmap,
    QPolygonF,
)
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtSvgWidgets import QGraphicsSvgItem
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDockWidget,
    QDoubleSpinBox,
    QFileDialog,
    QFrame,
    QGraphicsEllipseItem,
    QGraphicsItem,
    QGraphicsLineItem,
    QGraphicsPixmapItem,
    QGraphicsPolygonItem,
    QGraphicsRectItem,
    QGraphicsScene,
    QGraphicsSimpleTextItem,
    QGraphicsView,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QRadioButton,
    QScrollArea,
    QSizePolicy,
    QSlider,
    QSpinBox,
    QSystemTrayIcon,
    QTableWidget,
    QTableWidgetItem,
    QTextEdit,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .desktop_ipc import (
    DesktopIPCServer,
    _derive_session_label,
    list_live_docs,
    remove_live_doc,
    send_ipc_command,
    set_doc_display_title,
    summarize_doc_for_human,
)
from .studio import StudioState

__all__ = ["ChemSmithMainWindow", "run_desktop_app", "make_app_icon", "DEMO_BANNER_PREFIX"]

DEMO_BANNER_PREFIX = "演示动画 · 实际绘画效果取决于你所接入的 AI 智能程度"

# ---------------------------------------------------------------------------
# General-Purpose Multi-Discipline Chemical Template Library
# (General Organic first; Peptides, Catalysis, MedChem 3D, Sugars, PG, Diagrams all equal)
# ---------------------------------------------------------------------------

TEMPLATE_DISCIPLINES: List[Tuple[str, str, List[Dict[str, Any]]]] = [
    (
        "general",
        "通用环与杂环（默认）",
        [
            {"title": "苯环", "tags": "benzene phenyl ph 苯", "kind": "mol", "spec": "c1ccccc1", "ring_kind": "benzene"},
            {"title": "环己烷", "tags": "cyclohexane 环己烷", "kind": "mol", "spec": "C1CCCCC1", "ring_kind": "cyclohexane"},
            {"title": "环戊烷", "tags": "cyclopentane 环戊烷", "kind": "mol", "spec": "C1CCCC1", "ring_kind": "cyclopentane"},
            {"title": "萘环", "tags": "naphthalene 萘", "kind": "mol", "spec": "c1ccc2ccccc2c1"},
            {"title": "吡啶", "tags": "pyridine 吡啶", "kind": "mol", "spec": "c1ccncc1"},
            {"title": "嘧啶", "tags": "pyrimidine 嘧啶", "kind": "mol", "spec": "c1cncnc1"},
            {"title": "呋喃", "tags": "furan 呋喃", "kind": "mol", "spec": "c1ccoc1"},
            {"title": "噻吩", "tags": "thiophene 噻吩", "kind": "mol", "spec": "c1ccsc1"},
            {"title": "咪唑", "tags": "imidazole 咪唑", "kind": "mol", "spec": "c1c[nH]cn1"},
            {"title": "吲哚", "tags": "indole 吲哚", "kind": "mol", "spec": "c1ccc2[nH]ccc2c1"},
            {"title": "喹啉", "tags": "quinoline 喹啉", "kind": "mol", "spec": "c1ccc2ncccc2c1"},
            {"title": "哌啶", "tags": "piperidine 哌啶", "kind": "mol", "spec": "C1CCNCC1"},
            {"title": "吗啉", "tags": "morpholine 吗啉", "kind": "mol", "spec": "C1COCCN1"},
            {"title": "四氢呋喃", "tags": "thf 四氢呋喃", "kind": "mol", "spec": "C1CCOC1"},
        ],
    ),
    (
        "peptides",
        "多肽与氨基酸",
        [
            {"title": "甘氨酸 Gly", "tags": "gly glycine 甘氨酸 氨基酸", "kind": "mol", "spec": "NCC(=O)O"},
            {"title": "丙氨酸 L-Ala", "tags": "ala alanine 丙氨酸", "kind": "mol", "spec": "C[C@H](N)C(=O)O"},
            {"title": "缬氨酸 L-Val", "tags": "val valine 缬氨酸", "kind": "mol", "spec": "CC(C)[C@H](N)C(=O)O"},
            {"title": "亮氨酸 L-Leu", "tags": "leu leucine 亮氨酸", "kind": "mol", "spec": "CC(C)C[C@H](N)C(=O)O"},
            {"title": "苯丙氨酸 L-Phe", "tags": "phe phenylalanine 苯丙氨酸", "kind": "mol", "spec": "N[C@@H](Cc1ccccc1)C(=O)O"},
            {"title": "酪氨酸 L-Tyr", "tags": "tyr tyrosine 酪氨酸", "kind": "mol", "spec": "N[C@@H](Cc1ccc(O)cc1)C(=O)O"},
            {"title": "色氨酸 L-Trp", "tags": "trp tryptophan 色氨酸", "kind": "mol", "spec": "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O"},
            {"title": "丝氨酸 L-Ser", "tags": "ser serine 丝氨酸", "kind": "mol", "spec": "N[C@@H](CO)C(=O)O"},
            {"title": "半胱氨酸 L-Cys", "tags": "cys cysteine 半胱氨酸", "kind": "mol", "spec": "N[C@@H](CS)C(=O)O"},
            {"title": "脯氨酸 L-Pro", "tags": "pro proline 脯氨酸", "kind": "mol", "spec": "O=C(O)[C@@H]1CCCN1"},
            {"title": "天冬氨酸 L-Asp", "tags": "asp aspartic 天冬氨酸", "kind": "mol", "spec": "N[C@@H](CC(=O)O)C(=O)O"},
            {"title": "赖氨酸 L-Lys", "tags": "lys lysine 赖氨酸", "kind": "mol", "spec": "NCCCC[C@H](N)C(=O)O"},
            {"title": "精氨酸 L-Arg", "tags": "arg arginine 精氨酸", "kind": "mol", "spec": "N=C(N)NCCC[C@H](N)C(=O)O"},
            {"title": "组氨酸 L-His", "tags": "his histidine 组氨酸", "kind": "mol", "spec": "N[C@@H](Cc1cnc[nH]1)C(=O)O"},
            {"title": "Fmoc 保护基", "tags": "fmoc 保护基 多肽", "kind": "mol", "spec": "O=C(Cl)OCC1c2ccccc2-c2ccccc21"},
            {"title": "Boc2O 试剂", "tags": "boc boc2o 保护基", "kind": "mol", "spec": "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"},
        ],
    ),
    (
        "catalysis",
        "金属催化与配体",
        [
            {"title": "联吡啶 bpy", "tags": "bpy bipyridine 配体", "kind": "mol", "spec": "c1ccnc(-c2ccccn2)c1"},
            {"title": "邻菲罗啉 phen", "tags": "phen phenanthroline 邻菲罗啉", "kind": "mol", "spec": "c1cnc2c(c1)ccc1cccnc12"},
            {"title": "三苯基膦 PPh3", "tags": "pph3 phosphine 膦配体", "kind": "mol", "spec": "c1ccc(P(c2ccccc2)c2ccccc2)cc1"},
            {"title": "BINAP 骨架", "tags": "binap chiral 手性 配体", "kind": "mol", "spec": "c1ccc2c(c1)ccc(-c1ccc3ccccc3c1P(c1ccccc1)c1ccccc1)c2P(c1ccccc1)c1ccccc1"},
            {"title": "二茂钛 Cp2TiCl2", "tags": "cp2ticl2 ti 二茂钛", "kind": "mol", "spec": "cp2ticl2"},
            {"title": "光催化 Ir(ppy)3", "tags": "ir ppy3 photocatalyst 光催化", "kind": "mol", "spec": "ir_ppy3"},
            {"title": "Ru(bpy)3", "tags": "ru bpy3 photocatalyst 光催化", "kind": "mol", "spec": "ru_bpy3"},
            {"title": "双铑桨轮 Rh2", "tags": "rh2 paddlewheel 双铑", "kind": "mol", "spec": "rh2_paddlewheel"},
            {"title": "金属卟啉", "tags": "porphyrin 卟啉", "kind": "mol", "spec": "metalloporphyrin"},
        ],
    ),
    (
        "medchem",
        "药物化学与 3D 骨架",
        [
            {"title": "金刚烷笼", "tags": "adamantane 3d 金刚烷", "kind": "mol", "spec": "adamantane"},
            {"title": "降冰片烷", "tags": "norbornane 降冰片烷", "kind": "mol", "spec": "norbornane"},
            {"title": "BCP [1.1.1]", "tags": "bcp 111 3d 药物", "kind": "mol", "spec": "bcp_111"},
            {"title": "BCH [3.1.1]", "tags": "bch 311 3d", "kind": "mol", "spec": "bch_311"},
            {"title": "立方烷", "tags": "cubane 3d 立方烷", "kind": "mol", "spec": "cubane"},
            {"title": "雌甾烷", "tags": "estrane steroid 甾体", "kind": "mol", "spec": "estrane"},
            {"title": "螺[4.5]癸烷", "tags": "spiro 螺环", "kind": "mol", "spec": "C1CCC2(C1)CCCCC2"},
            {"title": "苯并咪唑", "tags": "benzimidazole 药物杂环", "kind": "mol", "spec": "c1ccc2[nH]cnc2c1"},
        ],
    ),
    (
        "pg",
        "保护基快换",
        [
            {"title": "OBn", "sub": "苄基保护", "tags": "bn obn benzyl 苄基", "kind": "pg", "spec": "OBn"},
            {"title": "OAc", "sub": "乙酰基保护", "tags": "ac oac acetyl 乙酰", "kind": "pg", "spec": "OAc"},
            {"title": "OBz", "sub": "苯甲酰保护", "tags": "bz obz benzoyl 苯甲酰", "kind": "pg", "spec": "OBz"},
            {"title": "OTBS", "sub": "硅醚保护", "tags": "tbs otbs 硅醚", "kind": "pg", "spec": "OTBS"},
            {"title": "OMe", "sub": "甲基保护", "tags": "me ome methyl 甲基", "kind": "pg", "spec": "OMe"},
            {"title": "OPiv", "sub": "新戊酰保护", "tags": "piv opiv 新戊酰", "kind": "pg", "spec": "OPiv"},
            {"title": "OTs", "sub": "对甲苯磺酰", "tags": "ts ots tosyl", "kind": "pg", "spec": "OTs"},
            {"title": "(OPG)n", "sub": "通用保护基", "tags": "opg opgn 通用", "kind": "pg", "spec": "(OPG)n"},
        ],
    ),
    (
        "carbohydrates",
        "碳水化合物 / 糖化学",
        [
            {"title": "α-D-Glcp (4C1)", "tags": "glc glucose 葡萄糖 糖", "kind": "mol", "spec": "a-D-Glcp", "protect": "Bn"},
            {"title": "β-D-Glcp (4C1)", "tags": "glc glucose 葡萄糖 糖", "kind": "mol", "spec": "b-D-Glcp", "protect": "Bn"},
            {"title": "α-D-Galp", "tags": "gal 半乳糖 糖", "kind": "mol", "spec": "a-D-Galp", "protect": "Bn"},
            {"title": "α-D-Manp", "tags": "man 甘露糖 糖", "kind": "mol", "spec": "a-D-Manp", "protect": "Bn"},
            {"title": "α-L-Rhap (1C4)", "tags": "rha 鼠李糖 糖", "kind": "mol", "spec": "a-L-Rhap", "protect": "Ac"},
            {"title": "β-D-Ribf", "tags": "rib 呋喃核糖 糖", "kind": "mol", "spec": "b-D-Ribf", "protect": "Bz"},
            {"title": "α-D-Neu5Ac", "tags": "sialic neu5ac 唾液酸", "kind": "mol", "spec": "a-D-Neu5Ac"},
            {"title": "通用供体 (OPG)n", "tags": "donor generic 糖供体", "kind": "mol", "spec": "generic_pyranose_4c1", "c1": "OABz:wavy"},
            {"title": "外环烯糖", "tags": "exo glycal 烯糖", "kind": "mol", "spec": "generic_exo_glycal"},
            {"title": "4H3 半椅氧鎓", "tags": "oxo 4h3 氧鎓", "kind": "mol", "spec": "generic_4h3_oxo"},
            {"title": "[3.3.0] 折叠氧鎓", "tags": "330 bicyclic oxo 折叠 氧鎓", "kind": "mol", "spec": "CC(C)(O[C@H]1[C@H]2O[C@H](C=[O+]2)[C@@H]1O[C@@H]3COC(C)(C)O3)C"},
            {"title": "[4.5]-螺缩酮", "tags": "spiroketal 螺缩酮", "kind": "mol", "spec": "generic_spiroketal"},
        ],
    ),
    (
        "diagrams",
        "催化循环、多肽与图表",
        [
            {"title": "单催化循环", "sub": "素净白纸主环", "tags": "cycle catalytic 催化循环", "kind": "cycle", "spec": "cycle"},
            {"title": "双催化联环", "sub": "共享金属双环", "tags": "dual cycle 双循环", "kind": "dual_cycle", "spec": "dual_cycle"},
            {"title": "三线筛选表", "sub": "反应条件优化表", "tags": "table 表格 筛选", "kind": "table", "spec": "table"},
            {"title": "DFT 自由能图", "sub": "反应能垒曲线", "tags": "energy pes dft 自由能", "kind": "energy", "spec": "energy"},
            {"title": "SNFG 糖链", "sub": "国际标准糖符号", "tags": "snfg glycan 糖链", "kind": "snfg", "spec": "GlcNAc(b1-4)GlcNAc(b1-4)Man"},
        ],
    ),
]

PRESET_CHOICES: List[Tuple[str, str]] = [
    ("ACS 1996 期刊", "acs"),
    ("Nature / JACS", "nature"),
    ("标准论文版面", "paper"),
    ("学位论文 A4", "thesis"),
    ("16:9 演示 PPT", "slide"),
]

COLOR_SWATCHES: List[Tuple[str, str]] = [
    ("黑色", "#000000"),
    ("灰色（失败）", "#8A8F99"),
    ("主题蓝", "#1D4ED8"),
    ("警示红", "#B91C1C"),
    ("标注绿", "#15803D"),
    ("高亮紫", "#6D28D9"),
]

_PRO_QSS = """
QMainWindow { background: #f1f5f9; }
QWidget { font-family: "Microsoft YaHei", "PingFang SC", "Segoe UI", sans-serif; }

/* Native Menubar */
QMenuBar { background: #ffffff; border-bottom: 1px solid #eef2f6; padding: 2px 6px; font-size: 12px; color: #1e293b; }
QMenuBar::item { padding: 4px 10px; border-radius: 5px; }
QMenuBar::item:selected { background: #eff6ff; color: #1d4ed8; }

/* Dual Professional Top Bars */
QFrame#topRow1 { background: #ffffff; border-bottom: 1px solid #f1f5f9; }
QFrame#topRow2 { background: #fafbfd; border-bottom: 1px solid #e2e8f0; }

QPushButton#sessionPill {
    background: #f0fdf4; border: 1px solid #bbf7d0; border-radius: 14px;
    padding: 4px 11px; color: #166534; font-size: 12px; font-weight: 600;
}
QPushButton#sessionPill:hover { background: #dcfce7; border-color: #86efac; }
QPushButton#topGhost {
    background: transparent; border: 1px solid transparent; border-radius: 6px;
    padding: 4px 8px; color: #334155; font-size: 12px;
}
QPushButton#topGhost:hover { background: #eef2f6; color: #0f172a; }
QPushButton#topGhost:checked { background: #eff6ff; border-color: #bfdbfe; color: #1d4ed8; font-weight: 600; }
QPushButton#topGhost:disabled { color: #cbd5e1; }
QPushButton#topOutline {
    background: #ffffff; border: 1px solid #dbe3ee; border-radius: 6px;
    padding: 4px 10px; color: #1e293b; font-size: 12px;
}
QPushButton#topOutline:hover { background: #f8fafc; border-color: #94a3b8; }
QPushButton#topPrimary {
    background: #1d4ed8; border: 1px solid #1d4ed8; border-radius: 6px;
    padding: 4px 12px; color: #ffffff; font-size: 12px; font-weight: 600;
}
QPushButton#topPrimary:hover { background: #1e40af; }
QComboBox#topCombo {
    background: #ffffff; border: 1px solid #dbe3ee; border-radius: 6px;
    padding: 3px 8px; font-size: 12px; color: #1e293b; min-width: 112px;
}

/* Classic ChemDraw 2-Column Left Palette (clean modern styling with crisp labels) */
QFrame#toolPalette { background: #ffffff; border-right: 1px solid #e2e8f0; }
QToolButton#palBtn {
    background: transparent; border: 1px solid transparent; border-radius: 7px;
    padding: 3px 2px; color: #334155; font-size: 10px;
}
QToolButton#palBtn:hover { background: #f1f5f9; color: #0f172a; }
QToolButton#palBtn:checked { background: #eff6ff; border: 1px solid #93c5fd; color: #1d4ed8; font-weight: 600; }
QToolButton#palRedBtn {
    background: transparent; border: 1px solid transparent; border-radius: 7px;
    padding: 3px 2px; color: #b91c1c; font-size: 10px;
}
QToolButton#palRedBtn:hover { background: #fef2f2; }
QToolButton#palRedBtn:checked { background: #fef2f2; border: 1px solid #fca5a5; color: #b91c1c; font-weight: 600; }
QPushButton#drawerTabBtn {
    background: #f1f5f9; border: 1px solid transparent; border-radius: 6px;
    padding: 5px 10px; color: #475569; font-size: 12px; font-weight: 600;
}
QPushButton#drawerTabBtn:hover { background: #e2e8f0; color: #0f172a; }
QPushButton#drawerTabBtn:checked { background: #eff6ff; border: 1px solid #93c5fd; color: #1d4ed8; }

/* Collapsible Multi-Discipline Template Drawer */
QFrame#galleryPanel { background: #fafbfd; border-right: 1px solid #e2e8f0; }
QLineEdit#gallerySearch {
    background: #ffffff; border: 1px solid #dbe3ee; border-radius: 7px;
    padding: 5px 9px; font-size: 12px; color: #0f172a;
}
QLineEdit#gallerySearch:focus { border-color: #3b82f6; }
QFrame#tplCard { background: #ffffff; border: 1px solid #e5e7eb; border-radius: 9px; }
QFrame#tplCard:hover { border-color: #3b82f6; background: #f8fbff; }

/* Right Drawer & Menus */
QFrame#rightDrawer { background: #ffffff; border-left: 1px solid #e2e8f0; }
QListWidget {
    border: 1px solid #e2e8f0; border-radius: 8px; background: #fafbfd;
    padding: 4px; font-size: 12px; outline: none;
}
QListWidget::item { padding: 7px 8px; border-radius: 6px; margin-bottom: 3px; background: #ffffff; border: 1px solid #f1f5f9; }
QListWidget::item:selected { background: #eff6ff; border-color: #bfdbfe; color: #0f172a; }
QMenu { background: #ffffff; border: 1px solid #e2e8f0; border-radius: 8px; padding: 4px; font-size: 12px; color: #0f172a; }
QMenu::item { padding: 6px 14px; border-radius: 5px; }
QMenu::item:selected { background: #eff6ff; color: #1d4ed8; }
QMenu::separator { height: 1px; background: #f1f5f9; margin: 4px 8px; }
QPushButton { border: 1px solid #cbd5e1; border-radius: 6px; padding: 5px 11px; background: #ffffff; color: #0f172a; font-size: 12px; }
QPushButton:hover { background: #f8fafc; border-color: #94a3b8; }
QPushButton#primaryBtn { background: #1d4ed8; border-color: #1d4ed8; color: #ffffff; font-weight: 600; }
QPushButton#primaryBtn:hover { background: #1e40af; }
QStatusBar { background: #ffffff; border-top: 1px solid #e2e8f0; color: #475569; font-size: 12px; }
QScrollBar:vertical { width: 7px; background: transparent; margin: 2px; }
QScrollBar::handle:vertical { background: #cbd5e1; border-radius: 3px; min-height: 24px; }
QScrollBar::handle:vertical:hover { background: #94a3b8; }
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical { height: 0; }
"""


# ---------------------------------------------------------------------------
# Crisp Procedural Vector Icons
# ---------------------------------------------------------------------------


def make_app_icon() -> QIcon:
    icon = QIcon()
    for sz in (20, 24, 32, 48, 64):
        pm = QPixmap(sz, sz)
        pm.fill(Qt.GlobalColor.transparent)
        p = QPainter(pm)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        grad = QtGui.QLinearGradient(0, 0, sz, sz)
        grad.setColorAt(0.0, QColor("#2563eb"))
        grad.setColorAt(1.0, QColor("#1e40af"))
        p.setBrush(grad)
        p.setPen(Qt.PenStyle.NoPen)
        p.drawRoundedRect(1, 1, sz - 2, sz - 2, sz * 0.24, sz * 0.24)
        cx, cy = sz * 0.5, sz * 0.52
        r = sz * 0.30
        poly = QPolygonF()
        for k in range(6):
            ang = math.radians(60 * k - 90)
            poly.append(QPointF(cx + r * math.cos(ang), cy + r * math.sin(ang)))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.setPen(QPen(QColor("#ffffff"), max(1.5, sz * 0.068), Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin))
        p.drawPolygon(poly)
        p.drawEllipse(QPointF(cx, cy), r * 0.44, r * 0.44)
        p.setBrush(QColor("#fbbf24"))
        p.setPen(Qt.PenStyle.NoPen)
        p.drawEllipse(QPointF(cx + r * 0.72, cy - r * 0.72), sz * 0.11, sz * 0.11)
        p.end()
        icon.addPixmap(pm)
    return icon


def make_tool_icon(kind: str, size: int = 22) -> QIcon:
    pm = QPixmap(size, size)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    ink = QColor("#1e293b")
    accent = QColor("#1d4ed8")
    red = QColor("#dc2626")
    pen = QPen(ink, 1.75, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin)

    if kind == "select":
        path = QPainterPath()
        path.moveTo(5.5, 3)
        path.lineTo(17, 11)
        path.lineTo(11.6, 12.5)
        path.lineTo(9.2, 18.5)
        path.closeSubpath()
        p.setBrush(ink)
        p.setPen(Qt.PenStyle.NoPen)
        p.drawPath(path)
    elif kind == "redpen":
        p.setPen(QPen(red, 1.9, Qt.PenStyle.DashLine))
        p.drawRoundedRect(3, 5, 15.5, 12, 3.5, 3.5)
        p.setBrush(red)
        p.setPen(Qt.PenStyle.NoPen)
        p.drawEllipse(14.5, 2.5, 5, 5)
    elif kind == "bond_single":
        p.setPen(pen)
        p.drawLine(4.5, 17, 17.5, 5)
    elif kind == "bond_double":
        p.setPen(pen)
        p.drawLine(3.5, 14.5, 15.5, 4)
        p.drawLine(6.5, 18, 18.5, 7.5)
    elif kind == "bond_triple":
        p.setPen(QPen(ink, 1.45, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
        p.drawLine(3, 13.5, 14.5, 3.5)
        p.drawLine(5, 16, 16.5, 6)
        p.drawLine(7, 18.5, 18.5, 8.5)
    elif kind == "bond_wedge":
        p.setBrush(ink)
        p.setPen(Qt.PenStyle.NoPen)
        p.drawPolygon(QPolygonF([QPointF(4, 17.5), QPointF(14.5, 4.5), QPointF(18.5, 8.5)]))
    elif kind == "bond_hash":
        p.setPen(QPen(ink, 1.45, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
        for i in range(1, 6):
            t = i / 5.0
            cx, cy = 4 + t * 12.5, 17.5 - t * 12
            hw = 1.1 + t * 2.8
            p.drawLine(QPointF(cx - hw * 0.65, cy - hw * 0.65), QPointF(cx + hw * 0.65, cy + hw * 0.65))
    elif kind == "bond_wavy":
        p.setPen(pen)
        path = QPainterPath(QPointF(3.5, 13))
        for i in range(4):
            x0 = 3.5 + i * 3.6
            path.quadTo(x0 + 1.8, 7.5 if i % 2 == 0 else 18.5, x0 + 3.6, 13)
        p.drawPath(path)
    elif kind == "ring_benzene":
        p.setPen(QPen(ink, 1.5))
        poly = QPolygonF()
        for k in range(6):
            ang = math.radians(60 * k - 90)
            poly.append(QPointF(11 + 7.2 * math.cos(ang), 11 + 7.2 * math.sin(ang)))
        p.drawPolygon(poly)
        p.drawEllipse(QPointF(11, 11), 3.6, 3.6)
    elif kind == "ring_cyclohexane":
        p.setPen(QPen(ink, 1.6))
        poly = QPolygonF()
        for k in range(6):
            ang = math.radians(60 * k - 90)
            poly.append(QPointF(11 + 7.2 * math.cos(ang), 11 + 7.2 * math.sin(ang)))
        p.drawPolygon(poly)
    elif kind == "ring_cyclopentane":
        p.setPen(QPen(ink, 1.6))
        poly = QPolygonF()
        for k in range(5):
            ang = math.radians(72 * k - 90)
            poly.append(QPointF(11 + 7.2 * math.cos(ang), 11.5 + 7.2 * math.sin(ang)))
        p.drawPolygon(poly)
    elif kind == "ring_chair":
        p.setPen(QPen(ink, 1.55, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin))
        poly = QPolygonF([
            QPointF(3.0, 9.2),
            QPointF(6.8, 14.5),
            QPointF(13.2, 13.0),
            QPointF(19.0, 14.5),
            QPointF(15.2, 9.2),
            QPointF(8.8, 10.7),
        ])
        p.drawPolygon(poly)
        p.setPen(QPen(ink, 2.3))
        p.drawLine(QPointF(6.8, 14.5), QPointF(13.2, 13.0))
    elif kind == "ring_naphthalene":
        p.setPen(QPen(ink, 1.35))
        for cx in (7.4, 14.6):
            poly = QPolygonF()
            for k in range(6):
                ang = math.radians(60 * k - 90)
                poly.append(QPointF(cx + 4.4 * math.cos(ang), 11 + 4.8 * math.sin(ang)))
            p.drawPolygon(poly)
    elif kind == "ring_pyridine":
        p.setPen(QPen(ink, 1.5))
        poly = QPolygonF()
        for k in range(6):
            ang = math.radians(60 * k - 90)
            poly.append(QPointF(11 + 6.8 * math.cos(ang), 10.5 + 6.8 * math.sin(ang)))
        p.drawPolygon(poly)
        p.setPen(accent)
        p.setFont(QtGui.QFont("Arial", 7, QtGui.QFont.Weight.Bold))
        p.drawText(QRectF(7, 13, 8, 8), Qt.AlignmentFlag.AlignCenter, "N")
    elif kind.startswith("badge:"):
        txt = kind.split(":", 1)[1]
        col = red if txt in ("·", "⊕", "⊖") else accent
        p.setPen(col)
        fs = 10 if len(txt) <= 2 else (8 if len(txt) <= 4 else 7)
        p.setFont(QtGui.QFont("Arial", fs, QtGui.QFont.Weight.Bold))
        p.drawText(QRectF(0, 0, size, size), Qt.AlignmentFlag.AlignCenter, txt)
    elif kind == "atom":
        p.setPen(accent)
        p.setFont(QtGui.QFont("Arial", 8, QtGui.QFont.Weight.Bold))
        p.drawText(QRectF(0, 0, size, size), Qt.AlignmentFlag.AlignCenter, "OH")
    elif kind == "arrow_rxn":
        p.setPen(pen)
        p.drawLine(3, 11, 17.5, 11)
        p.drawLine(14, 7.5, 18, 11)
        p.drawLine(14, 14.5, 18, 11)
    elif kind == "arrow_eq":
        p.setPen(QPen(ink, 1.5, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
        p.drawLine(3.5, 8.5, 18, 8.5)
        p.drawLine(14.5, 5.5, 18, 8.5)
        p.drawLine(3.5, 13.5, 18, 13.5)
        p.drawLine(7, 16.5, 3.5, 13.5)
    elif kind == "arrow_retro":
        p.setPen(QPen(ink, 1.45))
        p.drawLine(3.5, 8.8, 14.5, 8.8)
        p.drawLine(3.5, 13.2, 14.5, 13.2)
        p.drawLine(12, 5.5, 18, 11)
        p.drawLine(12, 16.5, 18, 11)
    elif kind == "arrow_no":
        p.setPen(QPen(ink, 1.5))
        p.drawLine(3, 11, 17.5, 11)
        p.drawLine(14, 7.8, 18, 11)
        p.drawLine(14, 14.2, 18, 11)
        p.setPen(QPen(red, 1.7))
        p.drawLine(8, 6.5, 13, 15.5)
        p.drawLine(13, 6.5, 8, 15.5)
    elif kind == "arc_link":
        p.setPen(QPen(accent, 1.7))
        path = QPainterPath(QPointF(4, 16))
        path.quadTo(11, 3, 17.5, 13)
        p.drawPath(path)
        p.drawLine(14.5, 10, 17.5, 13)
        p.drawLine(13.5, 14, 17.5, 13)
    elif kind == "text":
        p.setPen(ink)
        p.setFont(QtGui.QFont("Times New Roman", 13, QtGui.QFont.Weight.Bold))
        p.drawText(QRectF(0, 0, size, size), Qt.AlignmentFlag.AlignCenter, "A")
    elif kind == "bracket":
        p.setPen(pen)
        p.drawLine(5.5, 4.5, 5.5, 17.5)
        p.drawLine(5.5, 4.5, 8.5, 4.5)
        p.drawLine(5.5, 17.5, 8.5, 17.5)
        p.drawLine(16.5, 4.5, 16.5, 17.5)
        p.drawLine(13.5, 4.5, 16.5, 4.5)
        p.drawLine(13.5, 17.5, 16.5, 17.5)
    elif kind == "box":
        p.setPen(QPen(ink, 1.45))
        p.drawRoundedRect(3.5, 5.5, 14.5, 11, 2, 2)
        p.setPen(QPen(accent, 1.9))
        p.drawLine(7.5, 5.5, 14, 5.5)
    elif kind == "dim":
        p.setBrush(QColor("#94a3b8"))
        p.setPen(QPen(QColor("#64748b"), 1.4))
        p.drawEllipse(4.5, 4.5, 12.5, 12.5)
    elif kind == "halo":
        p.setBrush(QColor(59, 130, 246, 75))
        p.setPen(QPen(accent, 1.5))
        p.drawEllipse(4, 4, 13.5, 13.5)
    elif kind == "eraser":
        p.setPen(QPen(QColor("#64748b"), 1.75, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
        p.drawLine(6, 6, 16, 16)
        p.drawLine(16, 6, 6, 16)
    elif kind == "templates":
        p.setPen(QPen(accent, 1.6))
        p.drawRoundedRect(3.5, 3.5, 6.5, 6.5, 1.5, 1.5)
        p.drawRoundedRect(12, 3.5, 6.5, 6.5, 1.5, 1.5)
        p.drawRoundedRect(3.5, 12, 6.5, 6.5, 1.5, 1.5)
        p.drawRoundedRect(12, 12, 6.5, 6.5, 1.5, 1.5)
    p.end()
    return QIcon(pm)


def make_swatch_icon(hex_col: str, size: int = 14) -> QIcon:
    pm = QPixmap(size, size)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setBrush(QColor(hex_col))
    p.setPen(QPen(QColor("#cbd5e1"), 1.0))
    p.drawEllipse(1.5, 1.5, size - 3, size - 3)
    p.end()
    return QIcon(pm)


# ---------------------------------------------------------------------------
# Modern Template Card, AI Ghost Cursor & Dialogs
# ---------------------------------------------------------------------------


class TemplateCard(QFrame):
    clicked = Signal(dict)

    def __init__(self, entry: Dict[str, Any], parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.entry = entry
        self._thumb_loaded = False
        self.setObjectName("tplCard")
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        is_mol = entry["kind"] == "mol"
        self.setFixedHeight(100 if is_mol else 58)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(6, 5, 6, 5)
        lay.setSpacing(3)
        self.img_label: Optional[QLabel] = None
        if is_mol:
            self.img_label = QLabel()
            self.img_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
            self.img_label.setFixedHeight(62)
            self.img_label.setStyleSheet("background:transparent; border:none;")
            lay.addWidget(self.img_label)
        t_lbl = QLabel(entry["title"])
        t_lbl.setAlignment(Qt.AlignmentFlag.AlignCenter)
        t_lbl.setStyleSheet("font-size:11px; color:#1e293b; font-weight:600; background:transparent; border:none;" if not is_mol else "font-size:11px; color:#334155; background:transparent; border:none;")
        lay.addWidget(t_lbl)
        if entry.get("sub"):
            s_lbl = QLabel(entry["sub"])
            s_lbl.setAlignment(Qt.AlignmentFlag.AlignCenter)
            s_lbl.setStyleSheet("font-size:10px; color:#64748b; background:transparent; border:none;")
            lay.addWidget(s_lbl)

    def set_preview(self, pm: QPixmap) -> None:
        self._thumb_loaded = True
        if self.img_label is not None:
            self.img_label.setPixmap(pm)

    def mousePressEvent(self, ev: QtGui.QMouseEvent) -> None:
        if ev.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit(self.entry)
        super().mousePressEvent(ev)


class AIGhostCursorItem(QGraphicsItem):
    def __init__(self) -> None:
        super().__init__()
        self._label: str = "AI 正在绘制…"
        self.setZValue(900)
        self.setFlag(QGraphicsItem.GraphicsItemFlag.ItemIgnoresTransformations, True)
        self.setVisible(False)

    def set_label(self, text: str) -> None:
        self.prepareGeometryChange()
        self._label = str(text or "AI 正在绘制…")
        self.update()

    def boundingRect(self) -> QRectF:
        return QRectF(-8, -8, 280, 56)

    def paint(self, painter: QPainter, option: Any, widget: Any = None) -> None:
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        arrow = QPolygonF([QPointF(0, 0), QPointF(16, 8.5), QPointF(9.5, 11), QPointF(6.5, 18.5)])
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QColor(15, 23, 42, 48))
        painter.drawPolygon(arrow.translated(1.5, 2.0))
        painter.setBrush(QColor("#1d4ed8"))
        painter.setPen(QPen(QColor("#ffffff"), 1.8, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin))
        painter.drawPolygon(arrow)
        font = QtGui.QFont("Microsoft YaHei", 9, QtGui.QFont.Weight.DemiBold)
        painter.setFont(font)
        tw = QtGui.QFontMetrics(font).horizontalAdvance(self._label)
        pill = QRectF(18, 15, tw + 20, 24)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QColor(29, 78, 216, 238))
        painter.drawRoundedRect(pill, 12, 12)
        painter.setPen(QColor("#ffffff"))
        painter.drawText(pill, Qt.AlignmentFlag.AlignCenter, self._label)


class AIRippleItem(QGraphicsEllipseItem):
    def __init__(self) -> None:
        super().__init__(-4, -4, 8, 8)
        self.setZValue(890)
        self.setFlag(QGraphicsItem.GraphicsItemFlag.ItemIgnoresTransformations, True)
        self.setVisible(False)
        self._anim = QVariantAnimation()
        self._anim.setDuration(480)
        self._anim.setStartValue(0.0)
        self._anim.setEndValue(1.0)
        self._anim.setEasingCurve(QEasingCurve.Type.OutQuad)
        self._anim.valueChanged.connect(self._on_step)
        self._anim.finished.connect(lambda: self.setVisible(False))

    def pulse_at(self, pt: QPointF) -> None:
        self.setPos(pt)
        self.setVisible(True)
        self._anim.stop()
        self._anim.start()

    def _on_step(self, val: float) -> None:
        r = 5.0 + 26.0 * float(val)
        alpha = max(0, int(round(210 * (1.0 - float(val)))))
        self.setRect(-r, -r, 2 * r, 2 * r)
        self.setPen(QPen(QColor(37, 99, 235, alpha), 2.2))
        self.setBrush(QBrush(QColor(37, 99, 235, int(alpha * 0.25))))


class GenerateStructureDialog(QDialog):
    """Unified instant-structure + natural-language AI-handoff input dialog."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("输入结构或直接说想画什么")
        self.resize(480, 235)
        lay = QVBoxLayout(self)
        lay.setSpacing(10)
        tip = QLabel(
            "输英文/中文化学名（如 XPhos、DIPEA、4-methoxybenzaldehyde、阿司匹林）、SMILES、多肽序列或骨架都会立刻出图；"
            "复杂自然语言需求会自动转交给你的 AI 助手画进当前画布："
        )
        tip.setWordWrap(True)
        tip.setStyleSheet("color:#334155; font-size:12px;")
        lay.addWidget(tip)

        self.ed_input = QLineEdit()
        self.ed_input.setPlaceholderText("例如：XPhos  /  4-methoxybenzaldehyde  /  布洛芬  /  Ala-Gly-Phe-Ser  /  SMILES")
        lay.addWidget(self.ed_input)

        self.chk_pep_bead = QCheckBox("输入多肽序列时，画成彩色珠串示意图（不勾则画完整化学结构）")
        self.chk_pep_bead.setStyleSheet("font-size:11px; color:#64748b;")
        lay.addWidget(self.chk_pep_bead)

        ex_row = QHBoxLayout()
        ex_row.addWidget(QLabel("试试填入："))
        for lbl, val in (
            ("阿司匹林", "阿司匹林"),
            ("XPhos 配体", "XPhos"),
            ("对甲氧基苯甲醛", "4-methoxybenzaldehyde"),
            ("四肽序列", "Ala-Gly-Phe-Ser"),
        ):
            b = QPushButton(lbl)
            b.clicked.connect(lambda _=False, v=val: self.ed_input.setText(v))
            ex_row.addWidget(b)
        lay.addLayout(ex_row)

        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.button(QDialogButtonBox.StandardButton.Ok).setText("放入画布 / 交给 AI")
        btns.button(QDialogButtonBox.StandardButton.Cancel).setText("取消")
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def selected_mode(self) -> str:
        if self.chk_pep_bead.isChecked():
            return "peptide_bead"
        return "auto"


class MoleculeAnalysisDialog(QDialog):
    """ChemDraw Analysis Window equivalent: Formula, MW, Exact Mass, and 4-decimal HRMS adducts."""

    def __init__(self, data: Dict[str, Any], parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("化学性质与高分辨质谱 (HRMS) 理论值")
        self.resize(440, 270)
        lay = QVBoxLayout(self)
        summary = "\n".join(
            [
                f"分子式 (Formula):    {data['formula']}",
                f"分子量 (MW):         {data['mw']:.2f}",
                f"精确质量 (Exact):    {data['exact_mass']:.4f}",
                f"HRMS [M+H]+:         {data['m_plus_h']:.4f}",
                f"HRMS [M+Na]+:        {data['m_plus_na']:.4f}",
                f"HRMS [M+K]+:         {data['m_plus_k']:.4f}",
                f"HRMS [M-H]-:         {data['m_minus_h']:.4f}",
                f"SMILES:              {data['smiles']}",
            ]
        )
        self.txt = QTextEdit()
        self.txt.setReadOnly(True)
        self.txt.setPlainText(summary)
        self.txt.setStyleSheet("font-family: Consolas, 'Microsoft YaHei', monospace; font-size: 12px;")
        lay.addWidget(self.txt)
        row = QHBoxLayout()
        b_copy = QPushButton("一键复制全部数据")
        b_copy.setObjectName("primaryBtn")
        b_copy.clicked.connect(lambda: QApplication.clipboard().setText(summary))
        b_close = QPushButton("关闭")
        b_close.clicked.connect(self.accept)
        row.addStretch()
        row.addWidget(b_copy)
        row.addWidget(b_close)
        lay.addLayout(row)


class StoichCalcDialog(QDialog):
    """Built-in RDKit Stoichiometry & Lab Weighing Calculator."""

    def __init__(self, initial_smiles: str = "", parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("实验投料与化学计量计算器")
        self.resize(540, 380)
        lay = QVBoxLayout(self)
        top = QHBoxLayout()
        top.addWidget(QLabel("基准底物规模 (mmol)："))
        self.sp_scale = QDoubleSpinBox()
        self.sp_scale.setRange(0.001, 10000.0)
        self.sp_scale.setDecimals(3)
        self.sp_scale.setValue(0.100)
        top.addWidget(self.sp_scale)
        b_calc = QPushButton("立即计算")
        b_calc.setObjectName("primaryBtn")
        b_calc.clicked.connect(self._compute)
        top.addStretch()
        top.addWidget(b_calc)
        lay.addLayout(top)

        lay.addWidget(QLabel("每行一种物质，格式：名称, SMILES 或 分子量, 当量(equiv)（可留空默认 1.0）："))
        self.ed_rows = QTextEdit()
        self.ed_rows.setMaximumHeight(110)
        sample = f"底物, {initial_smiles or 'c1ccccc1O'}, 1.0\n试剂, CI, 1.5\n碱 K2CO3, 138.21, 2.0"
        self.ed_rows.setPlainText(sample)
        lay.addWidget(self.ed_rows)

        self.ed_out = QTextEdit()
        self.ed_out.setReadOnly(True)
        self.ed_out.setStyleSheet("font-family: Consolas, 'Microsoft YaHei', monospace; font-size: 12px;")
        lay.addWidget(self.ed_out, 1)

        bot = QHBoxLayout()
        b_cp = QPushButton("复制投料表")
        b_cp.clicked.connect(lambda: QApplication.clipboard().setText(self.ed_out.toPlainText()))
        b_ok = QPushButton("关闭")
        b_ok.clicked.connect(self.accept)
        bot.addStretch()
        bot.addWidget(b_cp)
        bot.addWidget(b_ok)
        lay.addLayout(bot)
        self._compute()

    def _compute(self) -> None:
        from .stoich import compute_stoichiometry

        entries: List[Dict[str, Any]] = []
        for idx, raw_ln in enumerate(self.ed_rows.toPlainText().splitlines(), 1):
            ln = raw_ln.strip()
            if not ln:
                continue
            parts = [p.strip() for p in ln.split(",")]
            name = parts[0] if parts else f"物质{idx}"
            spec = parts[1] if len(parts) >= 2 else ""
            eq = float(parts[2]) if len(parts) >= 3 and parts[2] else 1.0
            ent: Dict[str, Any] = {"name": name, "equiv": eq, "role": "limiting" if idx == 1 else "reagent"}
            try:
                ent["mw"] = float(spec)
            except ValueError:
                ent["smiles"] = spec
            entries.append(ent)
        res = compute_stoichiometry(entries, target_scale_mmol=float(self.sp_scale.value()))
        if res.get("ok"):
            self.ed_out.setPlainText(str(res.get("markdown_table") or ""))
        else:
            self.ed_out.setPlainText(f"计算出错：{res.get('error')}")


class RedPenDialog(QDialog):
    def __init__(self, hint: str, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("红笔圈改给 AI")
        self.resize(410, 215)
        lay = QVBoxLayout(self)
        lbl = QLabel(hint)
        lbl.setStyleSheet("color:#64748b;font-size:12px;")
        lay.addWidget(lbl)
        self.txt = QTextEdit()
        self.txt.setPlaceholderText("直接写大白话，例如：这里条件字太挤了，拉开一点并调成 17 号字")
        lay.addWidget(self.txt)
        self.chk_remember = QCheckBox("记住这个习惯，以后画图都照这样做")
        lay.addWidget(self.chk_remember)
        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.button(QDialogButtonBox.StandardButton.Ok).setText("标好了")
        btns.button(QDialogButtonBox.StandardButton.Cancel).setText("取消")
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)


class TextEditDialog(QDialog):
    def __init__(
        self,
        title: str,
        text_val: str,
        size_val: float,
        parent: Optional[QWidget] = None,
        *,
        is_arrow: bool = False,
        below_val: str = "",
        arrow_kind: str = "rxn",
        show_arrow_kind: bool = False,
        quick_sizes: Optional[Sequence[Tuple[str, int]]] = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(500, 240 if not is_arrow else (315 if show_arrow_kind else 280))
        lay = QVBoxLayout(self)
        self._arrow_kind_buttons: Dict[str, QRadioButton] = {}
        if is_arrow and show_arrow_kind:
            kind_row = QHBoxLayout()
            kind_row.addWidget(QLabel("箭头类型："))
            for ak, albl in (("rxn", "→ 标准"), ("eq", "⇌ 可逆"), ("retro", "⇒ 逆合成"), ("no", "↛ 无反应")):
                rb = QRadioButton(albl)
                rb.setChecked(ak == arrow_kind)
                self._arrow_kind_buttons[ak] = rb
                kind_row.addWidget(rb)
            kind_row.addStretch()
            lay.addLayout(kind_row)

        # WYSIWYG rich formatting & chemistry symbol toolbar
        fmt_row = QHBoxLayout()
        fmt_row.setSpacing(4)
        self._active_ed: Optional[QLineEdit] = None

        def _wrap_sel(prefix: str, suffix: str) -> None:
            ed = self._active_ed or self.ed_main
            if ed is None:
                return
            if ed.hasSelectedText():
                st = ed.selectionStart()
                sel = ed.selectedText()
                t = ed.text()
                ed.setText(t[:st] + prefix + sel + suffix + t[st + len(sel) :])
                ed.setCursorPosition(st + len(prefix) + len(sel) + len(suffix))
            else:
                pos = ed.cursorPosition()
                t = ed.text()
                ed.setText(t[:pos] + prefix + suffix + t[pos:])
                ed.setCursorPosition(pos + len(prefix))
            ed.setFocus()

        def _ins_sym(sym: str) -> None:
            ed = self._active_ed or self.ed_main
            if ed is None:
                return
            ed.insert(sym)
            ed.setFocus()

        for b_lbl, pre, suf, tip in (
            ("B", "**", "**", "加粗选中文字"),
            ("I", "*", "*", "斜体选中文字（如刊名、构型）"),
            ("x₂", "_{", "}", "下标"),
            ("x²", "^{", "}", "上标"),
            ("蓝", "{#1D4ED8:", "}", "选中文字标蓝"),
            ("红", "{#B91C1C:", "}", "选中文字标红"),
        ):
            fb = QPushButton(b_lbl)
            fb.setFixedHeight(24)
            fb.setMaximumWidth(32)
            fb.setToolTip(tip)
            fb.clicked.connect(lambda _=False, p=pre, s=suf: _wrap_sel(p, s))
            fmt_row.addWidget(fb)
        for sym in ("α", "β", "γ", "δ", "Δ", "°C", "‡", "→", "⇌"):
            sb = QPushButton(sym)
            sb.setFixedHeight(24)
            sb.setMaximumWidth(28)
            sb.clicked.connect(lambda _=False, c=sym: _ins_sym(c))
            fmt_row.addWidget(sb)
        fmt_row.addStretch(1)
        lay.addLayout(fmt_row)

        lay.addWidget(QLabel("箭头上方条件：" if is_arrow else "文字内容（选中文字点上方按钮可一键粗/斜/上下标/改色）："))
        self.ed_main = QLineEdit(text_val)
        self._active_ed = self.ed_main
        self.ed_main.selectionChanged.connect(lambda: setattr(self, "_active_ed", self.ed_main))
        lay.addWidget(self.ed_main)
        self.ed_below: Optional[QLineEdit] = None
        if is_arrow:
            lay.addWidget(QLabel("箭头下方条件 / 溶剂 / 产率："))
            self.ed_below = QLineEdit(below_val)
            self.ed_below.selectionChanged.connect(lambda: setattr(self, "_active_ed", self.ed_below))
            lay.addWidget(self.ed_below)
        row = QHBoxLayout()
        row.addWidget(QLabel("字号 (pt)："))
        self.sp_size = QSpinBox()
        self.sp_size.setRange(6, 40)
        self.sp_size.setValue(int(round(size_val or 12)))
        row.addWidget(self.sp_size)
        presets = list(quick_sizes or (("标准字号", int(round(size_val or 12))),))
        for q_lbl, q_sz in presets:
            qb = QPushButton(q_lbl)
            qb.clicked.connect(lambda _=False, s=int(q_sz): self.sp_size.setValue(s))
            row.addWidget(qb)
        lay.addLayout(row)
        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.button(QDialogButtonBox.StandardButton.Ok).setText("应用")
        btns.button(QDialogButtonBox.StandardButton.Cancel).setText("取消")
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def selected_arrow_kind(self) -> str:
        for ak, rb in self._arrow_kind_buttons.items():
            if rb.isChecked():
                return ak
        return "rxn"


class AtomEditDialog(QDialog):
    def __init__(self, site_label: str, cur_label: str, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle(f"修改原子 / 基团（{site_label}）")
        self.resize(410, 230)
        lay = QVBoxLayout(self)
        lay.addWidget(QLabel("输入基团或原子缩写（留空恢复为普通碳）："))
        self.ed_lbl = QLineEdit(cur_label)
        self.ed_lbl.setPlaceholderText("例如：NHBoc、NHFmoc、CO2Me、CF3、OBn、OAc、OH、OMe")
        lay.addWidget(self.ed_lbl)
        quick_row = QHBoxLayout()
        for grp in ("NHBoc", "CO2Me", "CF3", "OBn", "OAc", "OMe", "OTBS", "OH"):
            b = QPushButton(grp)
            b.setMaximumWidth(54)
            b.clicked.connect(lambda _=False, g=grp: self.ed_lbl.setText(g))
            quick_row.addWidget(b)
        lay.addLayout(quick_row)
        badge_row = QHBoxLayout()
        badge_row.addWidget(QLabel("附加电荷 / 自由基："))
        self.selected_badge: Optional[str] = None
        for txt, bkey in (("无", None), ("· 自由基", "radical"), ("⊕ 正电荷", "plus"), ("⊖ 负电荷", "minus")):
            b = QPushButton(txt)
            b.clicked.connect(lambda _=False, k=bkey: self._set_badge(k))
            badge_row.addWidget(b)
        lay.addLayout(badge_row)
        self.lbl_badge = QLabel("当前附加标记：无")
        self.lbl_badge.setStyleSheet("color:#64748b;font-size:11px;")
        lay.addWidget(self.lbl_badge)
        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.button(QDialogButtonBox.StandardButton.Ok).setText("确定")
        btns.button(QDialogButtonBox.StandardButton.Cancel).setText("取消")
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def _set_badge(self, k: Optional[str]) -> None:
        self.selected_badge = k
        self.lbl_badge.setText(f"当前附加标记：{k or '无'}")


class ScreenSnipOverlay(QWidget):
    """Native InDraw/WeChat-style full-screen crosshair region snipper (zero external capture tool needed)."""

    captured = Signal(QPixmap)
    cancelled = Signal()

    def __init__(self, screen_pixmap: QPixmap, geometry: QtCore.QRect) -> None:
        super().__init__(
            None,
            Qt.WindowType.FramelessWindowHint
            | Qt.WindowType.WindowStaysOnTopHint
            | Qt.WindowType.Tool,
        )
        self._bg = screen_pixmap
        self._start: Optional[QtCore.QPoint] = None
        self._end: Optional[QtCore.QPoint] = None
        self.setGeometry(geometry)
        self.setCursor(Qt.CursorShape.CrossCursor)
        self.setMouseTracking(True)

    def paintEvent(self, ev: QtGui.QPaintEvent) -> None:
        p = QPainter(self)
        p.drawPixmap(self.rect(), self._bg)
        p.fillRect(self.rect(), QColor(15, 23, 42, 118))

        # Top guidance pill
        tip = "按住左键框选屏幕上的化学反应、机理图或分子 · 松手自动新建画布转换 · Esc 取消"
        font = QtGui.QFont("Microsoft YaHei", 10, QtGui.QFont.Weight.DemiBold)
        p.setFont(font)
        tw = QtGui.QFontMetrics(font).horizontalAdvance(tip) + 32
        pill = QRectF((self.width() - tw) * 0.5, 22, tw, 34)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor(15, 23, 42, 225))
        p.drawRoundedRect(pill, 17, 17)
        p.setPen(QColor("#ffffff"))
        p.drawText(pill, Qt.AlignmentFlag.AlignCenter, tip)

        if self._start is not None and self._end is not None:
            sel = QtCore.QRect(self._start, self._end).normalized()
            if sel.width() > 3 and sel.height() > 3:
                dpr = self._bg.devicePixelRatio() or 1.0
                src_r = QtCore.QRect(
                    int(round(sel.x() * dpr)),
                    int(round(sel.y() * dpr)),
                    int(round(sel.width() * dpr)),
                    int(round(sel.height() * dpr)),
                )
                p.drawPixmap(sel, self._bg, src_r)
                p.setPen(QPen(QColor("#3b82f6"), 2.0))
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawRect(sel)
                sz_txt = f"{sel.width()} × {sel.height()}"
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(QColor(29, 78, 216, 225))
                badge = QRectF(sel.left(), max(4, sel.top() - 24), 86, 20)
                p.drawRoundedRect(badge, 4, 4)
                p.setPen(QColor("#ffffff"))
                p.setFont(QtGui.QFont("Segoe UI", 9, QtGui.QFont.Weight.DemiBold))
                p.drawText(badge, Qt.AlignmentFlag.AlignCenter, sz_txt)
        p.end()

    def mousePressEvent(self, ev: QtGui.QMouseEvent) -> None:
        if ev.button() == Qt.MouseButton.RightButton:
            self.close()
            self.cancelled.emit()
            return
        if ev.button() == Qt.MouseButton.LeftButton:
            self._start = ev.position().toPoint()
            self._end = self._start
            self.update()

    def mouseMoveEvent(self, ev: QtGui.QMouseEvent) -> None:
        if self._start is not None:
            self._end = ev.position().toPoint()
            self.update()

    def mouseReleaseEvent(self, ev: QtGui.QMouseEvent) -> None:
        if ev.button() == Qt.MouseButton.LeftButton and self._start is not None:
            self._end = ev.position().toPoint()
            sel = QtCore.QRect(self._start, self._end).normalized()
            self.close()
            if sel.width() >= 12 and sel.height() >= 12:
                dpr = self._bg.devicePixelRatio() or 1.0
                crop_r = QtCore.QRect(
                    int(round(sel.x() * dpr)),
                    int(round(sel.y() * dpr)),
                    int(round(sel.width() * dpr)),
                    int(round(sel.height() * dpr)),
                )
                cropped = self._bg.copy(crop_r)
                self.captured.emit(cropped)
            else:
                self.cancelled.emit()

    def keyPressEvent(self, ev: QtGui.QKeyEvent) -> None:
        if ev.key() == Qt.Key.Key_Escape:
            self.close()
            self.cancelled.emit()


class VisionApiSettingsDialog(QDialog):
    """Lightweight one-time setup dialog for direct in-app screenshot-to-vector vision API."""

    def __init__(self, home: Optional[Path], parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.home = home
        self.setWindowTitle("配置直连视觉模型（实现截屏松手直接出矢量）")
        self.resize(470, 260)
        from .vision_import import load_vision_config

        cfg = load_vision_config(home=home)
        lay = QVBoxLayout(self)
        tip = QLabel("填一次自己的视觉模型接口后，每次「截屏识图」框选松手就能直接转成可编辑矢量，无需切窗口。")
        tip.setWordWrap(True)
        tip.setStyleSheet("color:#475569; font-size:12px;")
        lay.addWidget(tip)

        pre_row = QHBoxLayout()
        pre_row.addWidget(QLabel("快捷预设："))
        for pname, pbase, pmod in (
            ("OpenAI", "https://api.openai.com/v1", "gpt-4o"),
            ("Gemini 兼容", "https://generativelanguage.googleapis.com/v1beta/openai", "gemini-2.5-flash"),
            ("硅基/OpenRouter", "https://openrouter.ai/api/v1", "google/gemini-2.5-flash"),
        ):
            pb = QPushButton(pname)
            pb.setObjectName("topOutline")
            pb.clicked.connect(lambda _=False, b=pbase, m=pmod: (self.ed_base.setText(b), self.ed_model.setText(m)))
            pre_row.addWidget(pb)
        pre_row.addStretch()
        lay.addLayout(pre_row)

        grid = QGridLayout()
        grid.addWidget(QLabel("接口地址："), 0, 0)
        self.ed_base = QLineEdit(cfg.get("api_base", ""))
        grid.addWidget(self.ed_base, 0, 1)
        grid.addWidget(QLabel("API Key："), 1, 0)
        self.ed_key = QLineEdit(cfg.get("api_key", ""))
        self.ed_key.setEchoMode(QLineEdit.EchoMode.Password)
        self.ed_key.setPlaceholderText("仅保存在本机用户目录，绝不上传")
        grid.addWidget(self.ed_key, 1, 1)
        grid.addWidget(QLabel("视觉模型："), 2, 0)
        self.ed_model = QLineEdit(cfg.get("model", "gpt-4o"))
        grid.addWidget(self.ed_model, 2, 1)
        lay.addLayout(grid)

        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.button(QDialogButtonBox.StandardButton.Ok).setText("保存并立即转换")
        btns.button(QDialogButtonBox.StandardButton.Cancel).setText("取消")
        btns.accepted.connect(self._on_save)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def _on_save(self) -> None:
        from .vision_import import save_vision_config

        if not self.ed_key.text().strip():
            QMessageBox.information(self, "提示", "请填写有效的 API Key")
            return
        save_vision_config(
            api_base=self.ed_base.text().strip(),
            api_key=self.ed_key.text().strip(),
            model=self.ed_model.text().strip(),
            home=self.home,
        )
        self.accept()


class AiHostConnectDialog(QDialog):
    """Clean, plain-language AI host connection manager (common clients + open Core+Shell adapter kit)."""

    hostsChanged = Signal()

    def __init__(
        self,
        home: Optional[Path],
        parent: Optional[QWidget] = None,
        doc_path: Optional[Union[str, Path]] = None,
    ) -> None:
        super().__init__(parent)
        self.home = home
        self.doc_path = doc_path
        self.setWindowTitle("AI 连接")
        self.setMinimumWidth(520)
        self.resize(540, 468)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(24, 20, 24, 20)
        lay.setSpacing(13)

        hdr = QLabel("连接 AI 助手")
        hdr.setStyleSheet("font-size:16px; font-weight:700; color:#0f172a;")
        lay.addWidget(hdr)

        sub = QLabel("常见客户端可自动连接；其他框架可复制接入协议，让你的 AI 自行编写插件壳。")
        sub.setWordWrap(True)
        sub.setStyleSheet("font-size:12.5px; color:#64748b;")
        lay.addWidget(sub)

        self._rows_box = QFrame()
        self._rows_box.setStyleSheet(
            "QFrame { background:#ffffff; border:1px solid #e2e8f0; border-radius:10px; }"
        )
        self._rows_lay = QVBoxLayout(self._rows_box)
        self._rows_lay.setContentsMargins(14, 10, 14, 10)
        self._rows_lay.setSpacing(5)
        lay.addWidget(self._rows_box)

        self.lbl_feedback = QLabel("")
        self.lbl_feedback.setWordWrap(True)
        self.lbl_feedback.setVisible(False)
        lay.addWidget(self.lbl_feedback)

        self.btn_connect_all = QPushButton("自动连接常见客户端")
        self.btn_connect_all.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_connect_all.setMinimumHeight(38)
        self.btn_connect_all.setStyleSheet(
            "QPushButton { background:#2563eb; color:#ffffff; border:none; border-radius:8px; "
            "font-size:13px; font-weight:600; padding:7px 16px; }"
            "QPushButton:hover { background:#1d4ed8; }"
        )
        self.btn_connect_all.clicked.connect(self._on_connect_all)
        lay.addWidget(self.btn_connect_all)

        row_actions = QHBoxLayout()
        row_actions.setSpacing(8)
        self.btn_copy_prompt = QPushButton("复制连接口令")
        self.btn_copy_prompt.setToolTip("适用于网页版 AI 或对话内快速上手")
        self.btn_copy_prompt.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_copy_prompt.setStyleSheet(
            "QPushButton { background:#f8fafc; color:#334155; border:1px solid #cbd5e1; "
            "border-radius:8px; padding:6px 12px; font-size:12px; }"
            "QPushButton:hover { background:#f1f5f9; }"
        )
        self.btn_copy_prompt.clicked.connect(self._on_copy_prompt)
        row_actions.addWidget(self.btn_copy_prompt)

        self.btn_disconnect = QPushButton("断开连接")
        self.btn_disconnect.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_disconnect.setStyleSheet(
            "QPushButton { background:#ffffff; color:#b91c1c; border:1px solid #fecaca; "
            "border-radius:8px; padding:6px 12px; font-size:12px; }"
            "QPushButton:hover { background:#fef2f2; }"
        )
        self.btn_disconnect.clicked.connect(self._on_disconnect_all)
        row_actions.addWidget(self.btn_disconnect)

        row_actions.addStretch(1)

        btn_close = QPushButton("关闭")
        btn_close.setCursor(Qt.CursorShape.PointingHandCursor)
        btn_close.setStyleSheet(
            "QPushButton { background:#ffffff; color:#334155; border:1px solid #cbd5e1; "
            "border-radius:8px; padding:6px 16px; font-size:12px; }"
            "QPushButton:hover { background:#f1f5f9; }"
        )
        btn_close.clicked.connect(self.accept)
        row_actions.addWidget(btn_close)
        lay.addLayout(row_actions)

        self.refresh_status()

    def _clear_rows(self) -> None:
        while self._rows_lay.count():
            item = self._rows_lay.takeAt(0)
            w = item.widget()
            if w is not None:
                w.deleteLater()

    def refresh_status(self) -> Dict[str, Any]:
        from .host_integrate import inspect_host_integrations
        from .shell_hub import list_active_shells

        self._clear_rows()
        st = inspect_host_integrations()
        hosts_map = st.get("hosts") or {}
        order = ("dsh", "cursor", "claude", "antigravity", "codex")
        any_present = False
        any_connected = False
        row_idx = 0
        for key in order:
            info = hosts_map.get(key) or {}
            present = bool(info.get("present"))
            mcp_reg = bool(info.get("mcp_registered"))
            cmd_ok = bool(info.get("command_valid"))
            skill_ok = bool(info.get("skill"))
            label_s = str(info.get("label") or key)
            if present:
                any_present = True

            row_w = QWidget()
            row_w.setStyleSheet(
                "background:transparent; border:none;"
                + (" border-top:1px solid #f1f5f9;" if row_idx > 0 else "")
            )
            rl = QHBoxLayout(row_w)
            rl.setContentsMargins(2, 6, 2, 4)
            rl.setSpacing(10)

            name_l = QLabel(label_s)
            name_l.setStyleSheet("font-size:13px; font-weight:500; color:#0f172a; background:transparent; border:none;")
            rl.addWidget(name_l, 1)

            if mcp_reg and cmd_ok:
                any_connected = True
                badge_txt = "已连接"
                badge_css = "background:#f0fdf4; color:#15803d; border:1px solid #bbf7d0;"
            elif mcp_reg and not cmd_ok:
                badge_txt = "需要修复"
                badge_css = "background:#fff7ed; color:#c2410c; border:1px solid #fed7aa;"
            elif skill_ok and key == "codex":
                any_connected = True
                badge_txt = "已连接"
                badge_css = "background:#f0fdf4; color:#15803d; border:1px solid #bbf7d0;"
            elif present:
                badge_txt = "未连接"
                badge_css = "background:#fefce8; color:#a16207; border:1px solid #fef08a;"
            else:
                badge_txt = "未安装"
                badge_css = "background:#f8fafc; color:#94a3b8; border:1px solid #e2e8f0;"

            b_lbl = QLabel(badge_txt)
            b_lbl.setStyleSheet(f"{badge_css} border-radius:6px; padding:2px 9px; font-size:11.5px; font-weight:600;")
            rl.addWidget(b_lbl)
            self._rows_lay.addWidget(row_w)
            row_idx += 1

        # Surface any live custom third-party thin shells registered via Core+Shell protocol
        builtin_ids = set(order)
        seen_custom: set = set()
        for sh in list_active_shells(home=self.home):
            hid = str(sh.get("host_id") or "").strip().lower()
            hname = str(sh.get("host_name") or "").strip()
            if not hname or hid in builtin_ids or hname.lower() in seen_custom:
                continue
            seen_custom.add(hname.lower())
            any_connected = True
            row_w = QWidget()
            row_w.setStyleSheet("background:transparent; border:none; border-top:1px solid #f1f5f9;")
            rl = QHBoxLayout(row_w)
            rl.setContentsMargins(2, 6, 2, 4)
            rl.setSpacing(10)
            name_l = QLabel(hname)
            name_l.setStyleSheet("font-size:13px; font-weight:500; color:#0f172a; background:transparent; border:none;")
            rl.addWidget(name_l, 1)
            b_lbl = QLabel("已连接（插件壳）")
            b_lbl.setStyleSheet(
                "background:#f0fdf4; color:#15803d; border:1px solid #bbf7d0; "
                "border-radius:6px; padding:2px 9px; font-size:11.5px; font-weight:600;"
            )
            rl.addWidget(b_lbl)
            self._rows_lay.addWidget(row_w)
            row_idx += 1

        # Always provide a first-class open Core+Shell entry for any other Agent / custom Harness
        other_w = QWidget()
        other_w.setStyleSheet("background:transparent; border:none; border-top:1px solid #e2e8f0;")
        ol = QHBoxLayout(other_w)
        ol.setContentsMargins(2, 10, 2, 4)
        ol.setSpacing(8)

        other_txt = QVBoxLayout()
        other_txt.setContentsMargins(0, 0, 0, 0)
        other_txt.setSpacing(2)
        other_t = QLabel("其他 AI / 自研框架")
        other_t.setStyleSheet("font-size:13px; font-weight:500; color:#0f172a; background:transparent; border:none;")
        other_s = QLabel("通过开放协议，让你的 Agent 自行写插件壳")
        other_s.setWordWrap(True)
        other_s.setStyleSheet("font-size:11.5px; color:#64748b; background:transparent; border:none;")
        other_txt.addWidget(other_t)
        other_txt.addWidget(other_s)
        ol.addLayout(other_txt, 1)

        self.btn_view_adapter_kit = QPushButton("查看")
        self.btn_view_adapter_kit.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_view_adapter_kit.setStyleSheet(
            "QPushButton { background:#ffffff; color:#475569; border:1px solid #cbd5e1; "
            "border-radius:6px; padding:4px 10px; font-size:11.5px; }"
            "QPushButton:hover { background:#f8fafc; color:#0f172a; }"
        )
        self.btn_view_adapter_kit.clicked.connect(self._on_view_adapter_kit)
        ol.addWidget(self.btn_view_adapter_kit)

        self.btn_copy_adapter_kit = QPushButton("复制接入协议")
        self.btn_copy_adapter_kit.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_copy_adapter_kit.setToolTip("复制包含本机路径、MCP 配置与 app-rpc 契约的完整协议，交给你的 Agent 即可自动接入或写插件壳")
        self.btn_copy_adapter_kit.setStyleSheet(
            "QPushButton { background:#eff6ff; color:#1d4ed8; border:1px solid #bfdbfe; "
            "border-radius:6px; padding:4px 10px; font-size:11.5px; font-weight:600; }"
            "QPushButton:hover { background:#dbeafe; }"
        )
        self.btn_copy_adapter_kit.clicked.connect(self._on_copy_adapter_kit)
        ol.addWidget(self.btn_copy_adapter_kit)
        self._rows_lay.addWidget(other_w)

        self.btn_connect_all.setText("重新连接常见客户端" if any_connected else "自动连接常见客户端")
        if not any_present and not seen_custom:
            self.lbl_feedback.setText("未检测到常见桌面 AI 客户端。可直接点上方「复制接入协议」交给你的 Agent 自行接入。")
            self.lbl_feedback.setStyleSheet("font-size:12px; color:#64748b;")
            self.lbl_feedback.setVisible(True)
        return st

    def _on_copy_adapter_kit(self) -> None:
        from .shell_hub import build_shell_adapter_kit

        kit = build_shell_adapter_kit(home=self.home, doc_path=self.doc_path)
        QApplication.clipboard().setText(kit["markdown"])
        self.btn_copy_adapter_kit.setText("已复制协议")
        self.lbl_feedback.setText("已复制核心接入协议与本机路径，发给你的 Agent 即可自行接入或生成插件壳。")
        self.lbl_feedback.setStyleSheet("font-size:12px; color:#15803d;")
        self.lbl_feedback.setVisible(True)

    def _on_view_adapter_kit(self) -> None:
        from .shell_hub import build_shell_adapter_kit

        kit = build_shell_adapter_kit(home=self.home, doc_path=self.doc_path)
        dlg = QDialog(self)
        dlg.setWindowTitle("开放接入协议（核心 + 插件壳）")
        dlg.resize(620, 500)
        vl = QVBoxLayout(dlg)
        vl.setContentsMargins(20, 16, 20, 16)
        vl.setSpacing(10)

        tip = QLabel("把下面这份协议复制或导出发给任意 Agent / Harness，它即可按标准接口接入或自行编写宿主插件壳。")
        tip.setWordWrap(True)
        tip.setStyleSheet("font-size:12px; color:#475569;")
        vl.addWidget(tip)

        ed = QPlainTextEdit()
        ed.setReadOnly(True)
        ed.setPlainText(kit["markdown"])
        ed.setStyleSheet(
            "QPlainTextEdit { background:#f8fafc; color:#0f172a; border:1px solid #cbd5e1; "
            "border-radius:8px; padding:8px; font-family:Consolas, 'Cascadia Mono', monospace; font-size:11.5px; }"
        )
        vl.addWidget(ed, 1)

        br = QHBoxLayout()
        br.setSpacing(8)
        b_cp = QPushButton("复制全部发给 AI")
        b_cp.setCursor(Qt.CursorShape.PointingHandCursor)
        b_cp.setStyleSheet(
            "QPushButton { background:#2563eb; color:#ffffff; border:none; border-radius:7px; "
            "padding:6px 14px; font-size:12px; font-weight:600; }"
            "QPushButton:hover { background:#1d4ed8; }"
        )
        b_cp.clicked.connect(lambda: (QApplication.clipboard().setText(kit["markdown"]), b_cp.setText("已复制")))
        br.addWidget(b_cp)

        b_sv = QPushButton("导出为 .md 文件")
        b_sv.setCursor(Qt.CursorShape.PointingHandCursor)
        b_sv.setStyleSheet(
            "QPushButton { background:#ffffff; color:#334155; border:1px solid #cbd5e1; "
            "border-radius:7px; padding:6px 12px; font-size:12px; }"
            "QPushButton:hover { background:#f1f5f9; }"
        )

        def _save_md() -> None:
            out_p, _ = QFileDialog.getSaveFileName(
                dlg,
                "导出 ChemSmith 接入协议",
                str(Path.home() / "ChemSmith_Adapter_Kit.md"),
                "Markdown (*.md)",
            )
            if out_p:
                Path(out_p).write_text(kit["markdown"], encoding="utf-8")
                b_sv.setText("已导出")

        b_sv.clicked.connect(_save_md)
        br.addWidget(b_sv)
        br.addStretch(1)

        b_ok = QPushButton("关闭")
        b_ok.setCursor(Qt.CursorShape.PointingHandCursor)
        b_ok.setStyleSheet(
            "QPushButton { background:#ffffff; color:#334155; border:1px solid #cbd5e1; "
            "border-radius:7px; padding:6px 14px; font-size:12px; }"
            "QPushButton:hover { background:#f1f5f9; }"
        )
        b_ok.clicked.connect(dlg.accept)
        br.addWidget(b_ok)
        vl.addLayout(br)
        dlg.exec()

    def _on_connect_all(self) -> None:
        from .host_integrate import install_host_integrations

        try:
            res = install_host_integrations()
            hosts = res.get("connected_hosts") or []
            self.refresh_status()
            self.hostsChanged.emit()
            if hosts:
                msg = f"已连接：{'、'.join(hosts)}。"
                if res.get("dsh_restart_hint") or any(h in hosts for h in ("DSH", "Cursor", "Claude")):
                    msg += "若对应软件正在运行，重启一次即可生效。"
                self.lbl_feedback.setText(msg)
                self.lbl_feedback.setStyleSheet("font-size:12px; color:#15803d;")
                self.lbl_feedback.setVisible(True)
            else:
                self.lbl_feedback.setText("未找到可自动写入的桌面 AI 助手，可直接复制口令发给你的 AI。")
                self.lbl_feedback.setStyleSheet("font-size:12px; color:#92400e;")
                self.lbl_feedback.setVisible(True)
        except Exception as exc:
            self.lbl_feedback.setText(f"连接失败：{exc}")
            self.lbl_feedback.setStyleSheet("font-size:12px; color:#b91c1c;")
            self.lbl_feedback.setVisible(True)

    def _on_copy_prompt(self) -> None:
        from .assistant_hub import get_first_run_copy_prompt

        QApplication.clipboard().setText(get_first_run_copy_prompt())
        self.btn_copy_prompt.setText("已复制，去聊天窗粘贴")

    def _on_disconnect_all(self) -> None:
        from .host_integrate import uninstall_host_integrations

        ans = QMessageBox.question(
            self,
            "断开 AI 连接",
            "将移除已写入各 AI 助手的 ChemSmith 配置，不会影响其他插件，也不会删除任何图纸。\n\n确认继续吗？",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        )
        if ans != QMessageBox.StandardButton.Yes:
            return
        uninstall_host_integrations()
        self.refresh_status()
        self.hostsChanged.emit()
        self.lbl_feedback.setText("已断开连接，原有图纸均保留。")
        self.lbl_feedback.setStyleSheet("font-size:12px; color:#475569;")
        self.lbl_feedback.setVisible(True)


class WelcomeOnboardingDialog(QDialog):
    """Zero-manual first-run welcome card: hands teaching straight over to the customer's own AI."""

    bindAssistantRequested = Signal()

    def __init__(self, home: Optional[Path], parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.home = home
        self.setWindowTitle("欢迎使用 ChemSmith")
        self.resize(500, 310)
        from .assistant_hub import get_first_run_copy_prompt, is_onboarding_dismissed

        self._prompt = get_first_run_copy_prompt()

        lay = QVBoxLayout(self)
        lay.setContentsMargins(22, 18, 22, 16)
        lay.setSpacing(12)

        # Auto-detect locally configured AI hosts so beginners get instant peace of mind
        detected_hosts: List[str] = []
        if (Path.home() / ".dsh" / "skills" / "chemsmith" / "SKILL.md").is_file() or (Path.home() / ".dsh").is_dir():
            detected_hosts.append("DSH")
        if (Path.home() / ".gemini" / "config" / "plugins" / "chemsmith" / "plugin.json").is_file() or (Path.home() / ".gemini" / "config").is_dir():
            detected_hosts.append("反重力")
        if (Path.home() / ".claude" / "skills" / "chemsmith" / "SKILL.md").is_file():
            detected_hosts.append("Claude")

        t_lbl = QLabel("已准备就绪")
        t_lbl.setStyleSheet("font-size:15px; font-weight:700; color:#0f172a;")
        lay.addWidget(t_lbl)

        if detected_hosts:
            host_str = "、".join(detected_hosts)
            ok_badge = QLabel(f"已连接 {host_str}，回到聊天窗直接描述想画的结构或反应即可。")
            ok_badge.setWordWrap(True)
            ok_badge.setStyleSheet(
                "font-size:12px; font-weight:500; color:#166534; background:#f0fdf4; "
                "border:1px solid #bbf7d0; border-radius:8px; padding:8px 10px;"
            )
            lay.addWidget(ok_badge)

        sub = QLabel(
            "在 AI 聊天窗里描述反应式、机理图或底物表，结果会实时显示在这里。\n"
            "画好后可以拖动微调、用红笔圈改局部，或直接导出为 ChemDraw 文件。\n"
            "如果使用网页版或其他未自动连接的 AI，点下方复制连接口令发给它即可。"
        )
        sub.setWordWrap(True)
        sub.setStyleSheet("font-size:12px; color:#475569; line-height:1.5;")
        lay.addWidget(sub)

        b_start = QPushButton("开始使用")
        b_start.setObjectName("primaryBtn")
        b_start.setMinimumHeight(38)
        b_start.clicked.connect(self._finish)
        lay.addWidget(b_start)

        row2 = QHBoxLayout()
        self.chk_skip = QCheckBox("下次不再显示")
        self.chk_skip.setChecked(True)
        self.chk_skip.setStyleSheet("font-size:11px; color:#64748b;")
        self.btn_copy = QPushButton("复制连接口令")
        self.btn_copy.setObjectName("topOutline")
        self.btn_copy.clicked.connect(self._copy_prompt)
        row2.addWidget(self.chk_skip, 1)
        row2.addWidget(self.btn_copy)
        lay.addLayout(row2)

    def _copy_prompt(self) -> None:
        QApplication.clipboard().setText(self._prompt)
        self.btn_copy.setText("已复制，去聊天窗粘贴")
        self.btn_copy.setStyleSheet("background:#15803d; border:1px solid #15803d; color:#ffffff; font-weight:600; border-radius:6px; padding:6px 12px;")

    def _go_bind(self) -> None:
        self._save_pref()
        self.accept()
        self.bindAssistantRequested.emit()

    def _finish(self) -> None:
        self._save_pref()
        self.accept()

    def _save_pref(self) -> None:
        from .assistant_hub import mark_onboarding_dismissed

        mark_onboarding_dismissed(self.chk_skip.isChecked(), home=self.home)

    def closeEvent(self, ev: QtGui.QCloseEvent) -> None:
        self._save_pref()
        super().closeEvent(ev)


class _DropAppZone(QFrame):
    """Drag-and-drop box accepting any desktop AI shortcut (.lnk) or executable (.exe)."""

    fileDropped = Signal(str)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setAcceptDrops(True)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setFixedHeight(68)
        self.setStyleSheet(
            "_DropAppZone { background:#f8fafc; border:1.8px dashed #94a3b8; border-radius:10px; }"
            "_DropAppZone:hover { background:#eff6ff; border-color:#3b82f6; }"
        )
        lay = QVBoxLayout(self)
        self.lbl = QLabel("把桌面上的任意 AI 软件图标拖到这里（或点击选择程序 / 快捷方式）")
        self.lbl.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.lbl.setStyleSheet("color:#334155; font-size:12px; font-weight:600; border:none; background:transparent;")
        lay.addWidget(self.lbl)

    def dragEnterEvent(self, ev: QtGui.QDragEnterEvent) -> None:
        if ev.mimeData().hasUrls():
            ev.acceptProposedAction()

    def dropEvent(self, ev: QtGui.QDropEvent) -> None:
        urls = ev.mimeData().urls()
        if urls:
            fp = urls[0].toLocalFile()
            if fp:
                self.fileDropped.emit(fp)

    def mousePressEvent(self, ev: QtGui.QMouseEvent) -> None:
        if ev.button() == Qt.MouseButton.LeftButton:
            fp, _ = QFileDialog.getOpenFileName(
                self,
                "选择常用 AI 软件或快捷方式",
                str(Path.home() / "Desktop"),
                "快捷方式或程序 (*.lnk *.exe *.bat *.cmd);;所有文件 (*.*)",
            )
            if fp:
                self.fileDropped.emit(fp)
        super().mousePressEvent(ev)


class AssistantSlotDialog(QDialog):
    """Beginner-friendly zero-glue universal AI assistant binding dialog (advanced Vision API collapsed by default)."""

    def __init__(self, home: Optional[Path], parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.home = home
        self.setWindowTitle("绑定我的常用 AI 助手")
        self.resize(500, 340)
        from .assistant_hub import load_assistant_slot
        from .vision_import import load_vision_config

        cur = load_assistant_slot(home=home)
        vcfg = load_vision_config(home=home)

        lay = QVBoxLayout(self)
        lay.setSpacing(10)
        cur_lbl = QLabel(f"当前已绑定：{cur.get('name', '未绑定')}" + (f"（{cur.get('target')}）" if cur.get("target") else ""))
        cur_lbl.setStyleSheet("color:#166534; background:#f0fdf4; border:1px solid #bbf7d0; border-radius:7px; padding:6px 10px; font-size:12px; font-weight:600;")
        lay.addWidget(cur_lbl)

        # 1. Drag-and-drop desktop icon / executable or paste web URL
        lay.addWidget(QLabel("最简单的方式：把桌面 AI 图标拖进来，或粘贴常用 AI 聊天网址"))
        self.drop_zone = _DropAppZone(self)
        self.drop_zone.fileDropped.connect(self._on_app_picked)
        lay.addWidget(self.drop_zone)

        url_row = QHBoxLayout()
        self.ed_url = QLineEdit(cur["target"] if cur.get("mode") == "url" else "")
        self.ed_url.setPlaceholderText("或者粘贴网页版 AI 地址（https://...）")
        b_save_url = QPushButton("绑定网址")
        b_save_url.setObjectName("topOutline")
        b_save_url.clicked.connect(self._save_url)
        url_row.addWidget(self.ed_url, 1)
        url_row.addWidget(b_save_url)
        lay.addLayout(url_row)

        # 2. One-sentence self-registration by the user's own AI (zero glue, zero technical steps)
        self_box = QFrame()
        self_box.setStyleSheet("QFrame { background:#f8fafc; border:1px solid #e2e8f0; border-radius:8px; }")
        sl = QHBoxLayout(self_box)
        sl.setContentsMargins(10, 8, 10, 8)
        self_lbl = QLabel("想省心？直接复制 1 句话发给你的 AI，让它自己完成绑定")
        self_lbl.setStyleSheet("color:#334155; font-size:12px; border:none; background:transparent;")
        self.btn_copy_self = QPushButton("复制给我的 AI")
        self.btn_copy_self.setObjectName("primaryBtn")
        self.btn_copy_self.clicked.connect(self._copy_self_reg_prompt)
        sl.addWidget(self_lbl, 1)
        sl.addWidget(self.btn_copy_self)
        lay.addWidget(self_box)

        # 3. Collapsible advanced Vision API section (hidden by default so beginners never face API jargon)
        has_key = bool(str(vcfg.get("api_key") or "").strip())
        self.btn_adv_api = QPushButton("▼ 高级：填自己的视觉 API Key（截屏松手直接出图）" if has_key else "▶ 高级：填自己的视觉 API Key（截屏松手直接出图）")
        self.btn_adv_api.setObjectName("topGhost")
        self.btn_adv_api.setStyleSheet("text-align:left; color:#64748b; font-size:11px; padding:2px 4px;")
        self.btn_adv_api.clicked.connect(self._toggle_adv_api)
        lay.addWidget(self.btn_adv_api)

        self.api_box = QFrame()
        self.api_box.setStyleSheet("QFrame { background:#f8fafc; border:1px solid #e2e8f0; border-radius:8px; }")
        ag = QGridLayout(self.api_box)
        ag.setContentsMargins(10, 8, 10, 8)
        ag.setSpacing(6)
        ag.addWidget(QLabel("接口地址："), 0, 0)
        self.ed_base = QLineEdit(vcfg.get("api_base", ""))
        ag.addWidget(self.ed_base, 0, 1)
        ag.addWidget(QLabel("API Key："), 1, 0)
        self.ed_key = QLineEdit(vcfg.get("api_key", ""))
        self.ed_key.setEchoMode(QLineEdit.EchoMode.Password)
        self.ed_key.setPlaceholderText("仅保存在本机用户目录")
        ag.addWidget(self.ed_key, 1, 1)
        ag.addWidget(QLabel("模型名："), 2, 0)
        m_row = QHBoxLayout()
        self.ed_model = QLineEdit(vcfg.get("model", "gpt-4o"))
        b_save_api = QPushButton("启用视觉直出")
        b_save_api.setObjectName("primaryBtn")
        b_save_api.clicked.connect(self._save_vision_api)
        m_row.addWidget(self.ed_model, 1)
        m_row.addWidget(b_save_api)
        ag.addLayout(m_row, 2, 1)
        self.api_box.setVisible(has_key)
        lay.addWidget(self.api_box)

        bot = QHBoxLayout()
        b_clr = QPushButton("解除当前绑定")
        b_clr.setObjectName("topGhost")
        b_clr.clicked.connect(self._clear_binding)
        b_close = QPushButton("关闭")
        b_close.clicked.connect(self.reject)
        bot.addWidget(b_clr)
        bot.addStretch()
        bot.addWidget(b_close)
        lay.addLayout(bot)

    def _toggle_adv_api(self) -> None:
        vis = not self.api_box.isVisible()
        self.api_box.setVisible(vis)
        self.btn_adv_api.setText(
            "▼ 高级：填自己的视觉 API Key（截屏松手直接出图）" if vis else "▶ 高级：填自己的视觉 API Key（截屏松手直接出图）"
        )
        self.adjustSize()

    def _on_app_picked(self, fp: str) -> None:
        from .assistant_hub import save_assistant_slot

        save_assistant_slot("app", fp, name=Path(fp).stem, home=self.home)
        self.accept()

    def _save_url(self) -> None:
        from .assistant_hub import save_assistant_slot

        u = self.ed_url.text().strip()
        if not u:
            return
        if not u.startswith(("http://", "https://")):
            u = "https://" + u
        save_assistant_slot("url", u, home=self.home)
        self.accept()

    def _save_vision_api(self) -> None:
        from .assistant_hub import save_assistant_slot
        from .vision_import import save_vision_config

        k = self.ed_key.text().strip()
        if not k:
            QMessageBox.information(self, "提示", "请先填写 API Key")
            return
        base = self.ed_base.text().strip()
        mod = self.ed_model.text().strip() or "gpt-4o"
        save_vision_config(api_base=base, api_key=k, model=mod, home=self.home)
        save_assistant_slot("vision_api", base, name=f"视觉直出 ({mod})", home=self.home)
        self.accept()

    def _copy_self_reg_prompt(self) -> None:
        msg = "请把你自己注册成 ChemSmith 的默认 AI 助手：运行 `cs assistant set --name <你的名字> --cmd \"<唤起你执行任务的命令，支持 {prompt} 占位符>\"`（或用 `--app` 填你的启动程序路径）。"
        QApplication.clipboard().setText(msg)
        self.btn_copy_self.setText("✓ 已复制！贴进任意 AI 对话即可")
        self.btn_copy_self.setStyleSheet("background:#dcfce7; border:1px solid #86efac; color:#166534; font-weight:600;")

    def _clear_binding(self) -> None:
        from .assistant_hub import clear_assistant_slot

        clear_assistant_slot(home=self.home)
        self.accept()


class SideBySideRefDialog(QDialog):
    """Floating non-modal original screenshot comparison window."""

    def __init__(self, image_path: Path, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle(f"原图对照 — {image_path.name}")
        self.resize(540, 400)
        self._pixmap = QPixmap(str(image_path))
        lay = QVBoxLayout(self)
        lay.setContentsMargins(8, 8, 8, 8)
        self.lbl = QLabel()
        self.lbl.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.lbl.setStyleSheet("background:#ffffff; border:1px solid #e2e8f0; border-radius:6px;")
        lay.addWidget(self.lbl, 1)
        self._update_scaled()

    def set_image(self, image_path: Path) -> None:
        self.setWindowTitle(f"原图对照 — {image_path.name}")
        self._pixmap = QPixmap(str(image_path))
        self._update_scaled()

    def resizeEvent(self, ev: QtGui.QResizeEvent) -> None:
        super().resizeEvent(ev)
        self._update_scaled()

    def _update_scaled(self) -> None:
        if self._pixmap.isNull():
            self.lbl.setText("无法加载原图")
            return
        sz = self.lbl.size()
        if sz.width() > 20 and sz.height() > 20:
            self.lbl.setPixmap(
                self._pixmap.scaled(
                    sz.width() - 12,
                    sz.height() - 12,
                    Qt.AspectRatioMode.KeepAspectRatio,
                    Qt.TransformationMode.SmoothTransformation,
                )
            )


class ScreenshotConvertDialog(QDialog):
    """Screenshot-to-Editable-Vector dialog: zero-config AI session handoff + optional direct vision API."""

    apiDone = Signal(dict)

    def __init__(
        self,
        image_path: Path,
        doc_path: Path,
        preset: str,
        home: Optional[Path],
        parent: Optional[QWidget] = None,
    ) -> None:
        super().__init__(parent)
        self.image_path = image_path
        self.doc_path = doc_path
        self.preset = preset
        self.home = home
        self.result_mode: str = ""
        self.api_result: Optional[Dict[str, Any]] = None

        self.setWindowTitle("截图一键转可编辑矢量")
        self.resize(580, 490)
        lay = QVBoxLayout(self)
        lay.setSpacing(10)

        tip = QLabel("支持整张反应式、复杂手性分子、保护基缩写、催化循环或筛选表。转换后自动保留原图半透明叠底方便核对。")
        tip.setWordWrap(True)
        tip.setStyleSheet("color:#475569; font-size:12px;")
        lay.addWidget(tip)

        prev = QLabel()
        prev.setAlignment(Qt.AlignmentFlag.AlignCenter)
        prev.setFixedHeight(220)
        prev.setStyleSheet("background:#f8fafc; border:1px solid #e2e8f0; border-radius:8px;")
        pm = QPixmap(str(image_path))
        if not pm.isNull():
            prev.setPixmap(pm.scaled(530, 204, Qt.AspectRatioMode.KeepAspectRatio, Qt.TransformationMode.SmoothTransformation))
        lay.addWidget(prev)

        # Mode A: Zero-config handoff to any active multimodal AI session
        btn_ai = QPushButton("交给当前 AI 会话还原（推荐 · 免配 Key · 支持整张复杂图）")
        btn_ai.setObjectName("primaryBtn")
        btn_ai.setMinimumHeight(36)
        btn_ai.clicked.connect(self._choose_agent_handoff)
        lay.addWidget(btn_ai)

        # Mode B: Optional direct in-app conversion via user's own OpenAI-compatible Vision API
        api_row = QHBoxLayout()
        self.btn_direct = QPushButton("软件内一键直转（使用自配视觉 API）")
        self.btn_direct.clicked.connect(self._run_direct_api)
        self.btn_cfg_toggle = QPushButton("配置接口 ▼")
        self.btn_cfg_toggle.setObjectName("topGhost")
        self.btn_cfg_toggle.clicked.connect(self._toggle_cfg)
        api_row.addWidget(self.btn_direct, 1)
        api_row.addWidget(self.btn_cfg_toggle)
        lay.addLayout(api_row)

        from .vision_import import load_vision_config

        cfg = load_vision_config(home=home)
        self.cfg_box = QFrame()
        self.cfg_box.setStyleSheet("QFrame { background:#f8fafc; border:1px solid #e2e8f0; border-radius:8px; }")
        c_lay = QGridLayout(self.cfg_box)
        c_lay.setContentsMargins(10, 8, 10, 8)
        c_lay.setSpacing(6)
        c_lay.addWidget(QLabel("接口地址："), 0, 0)
        self.ed_base = QLineEdit(cfg.get("api_base", ""))
        self.ed_base.setPlaceholderText("https://api.openai.com/v1 或兼容地址")
        c_lay.addWidget(self.ed_base, 0, 1)
        c_lay.addWidget(QLabel("API Key："), 1, 0)
        self.ed_key = QLineEdit(cfg.get("api_key", ""))
        self.ed_key.setEchoMode(QLineEdit.EchoMode.Password)
        self.ed_key.setPlaceholderText("仅保存在本机用户目录，不上传")
        c_lay.addWidget(self.ed_key, 1, 1)
        c_lay.addWidget(QLabel("视觉模型："), 2, 0)
        self.ed_model = QLineEdit(cfg.get("model", "gpt-4o"))
        c_lay.addWidget(self.ed_model, 2, 1)
        self.cfg_box.setVisible(not bool(cfg.get("api_key")))
        lay.addWidget(self.cfg_box)

        self.lbl_prog = QLabel("")
        self.lbl_prog.setStyleSheet("color:#1d4ed8; font-size:12px;")
        lay.addWidget(self.lbl_prog)

        bot = QHBoxLayout()
        b_ref_only = QPushButton("仅作为半透明原图垫在画布下（自己照着描）")
        b_ref_only.setObjectName("topGhost")
        b_ref_only.clicked.connect(self._choose_ref_only)
        b_cancel = QPushButton("取消")
        b_cancel.clicked.connect(self.reject)
        bot.addWidget(b_ref_only)
        bot.addStretch()
        bot.addWidget(b_cancel)
        lay.addLayout(bot)

        self.apiDone.connect(self._on_api_done)

    def _toggle_cfg(self) -> None:
        self.cfg_box.setVisible(not self.cfg_box.isVisible())

    def _choose_agent_handoff(self) -> None:
        self.result_mode = "agent"
        self.accept()

    def _choose_ref_only(self) -> None:
        self.result_mode = "overlay_only"
        self.accept()

    def _run_direct_api(self) -> None:
        from .vision_import import convert_screenshot_via_api, save_vision_config

        key = self.ed_key.text().strip()
        if not key:
            self.cfg_box.setVisible(True)
            self.lbl_prog.setText("请先填写 API Key，或直接点击上方免费的「交给当前 AI 会话还原」。")
            return
        save_vision_config(
            api_base=self.ed_base.text().strip(),
            api_key=key,
            model=self.ed_model.text().strip(),
            home=self.home,
        )
        self.btn_direct.setEnabled(False)
        self.lbl_prog.setText("正在识别截图中的化学结构与反应条件，请稍候…")

        def _worker() -> None:
            res = convert_screenshot_via_api(
                self.image_path,
                self.doc_path,
                preset=self.preset,
                home=self.home,
            )
            self.apiDone.emit(res)

        threading.Thread(target=_worker, daemon=True).start()

    def _on_api_done(self, res: Dict[str, Any]) -> None:
        self.btn_direct.setEnabled(True)
        if res.get("ok"):
            self.result_mode = "direct_api"
            self.api_result = res
            self.accept()
        else:
            self.lbl_prog.setText(str(res.get("error") or "转换失败"))


class SessionCardWidget(QFrame):
    """Visual thumbnail card representing one live/recent chemistry figure in the switcher popup."""

    selected = Signal(str)
    renameRequested = Signal(str, str)
    removeRequested = Signal(str)

    def __init__(
        self,
        doc_path: str,
        title: str,
        summary: str,
        time_text: str,
        review_count: int,
        is_current: bool,
        thumb_pm: Optional[QPixmap],
        parent: Optional[QWidget] = None,
    ) -> None:
        super().__init__(parent)
        self.doc_path = doc_path
        self.title_text = title
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        border_c = "#3b82f6" if is_current else "#e2e8f0"
        bg_c = "#eff6ff" if is_current else "#ffffff"
        self.setStyleSheet(
            f"SessionCardWidget {{ background:{bg_c}; border:1.5px solid {border_c}; border-radius:9px; }}"
            f"SessionCardWidget:hover {{ background:#f8fbff; border-color:#60a5fa; }}"
        )
        lay = QHBoxLayout(self)
        lay.setContentsMargins(8, 7, 8, 7)
        lay.setSpacing(10)

        thumb = QLabel()
        thumb.setFixedSize(96, 56)
        thumb.setAlignment(Qt.AlignmentFlag.AlignCenter)
        thumb.setStyleSheet("background:#ffffff; border:1px solid #e2e8f0; border-radius:6px;")
        if thumb_pm is not None and not thumb_pm.isNull():
            thumb.setPixmap(thumb_pm)
        else:
            thumb.setText("空白画布")
            thumb.setStyleSheet("background:#f8fafc; border:1px solid #e2e8f0; border-radius:6px; color:#94a3b8; font-size:10px;")
        lay.addWidget(thumb)

        info_col = QVBoxLayout()
        info_col.setSpacing(3)
        top_row = QHBoxLayout()
        top_row.setSpacing(6)
        prefix = "● " if is_current else ""
        lbl_t = QLabel(f"{prefix}{title}")
        lbl_t.setStyleSheet("font-size:12px; font-weight:700; color:#0f172a; background:transparent; border:none;")
        top_row.addWidget(lbl_t, 1)
        if review_count > 0:
            rb = QLabel(f"{review_count} 条红笔")
            rb.setStyleSheet("background:#fef2f2; color:#dc2626; border:1px solid #fecaca; border-radius:8px; padding:1px 6px; font-size:10px; font-weight:600;")
            top_row.addWidget(rb)
        info_col.addLayout(top_row)

        lbl_s = QLabel(f"{summary}  ·  {time_text}")
        lbl_s.setStyleSheet("font-size:11px; color:#64748b; background:transparent; border:none;")
        info_col.addWidget(lbl_s)
        lay.addLayout(info_col, 1)

        btn_ren = QPushButton("改名")
        btn_ren.setObjectName("topGhost")
        btn_ren.setToolTip("给这张图起个好认的中文名")
        btn_ren.clicked.connect(lambda: self.renameRequested.emit(self.doc_path, self.title_text))
        lay.addWidget(btn_ren)

        if not is_current:
            btn_rm = QPushButton("×")
            btn_rm.setObjectName("topGhost")
            btn_rm.setFixedWidth(24)
            btn_rm.setToolTip("从最近列表中移出（不删除电脑原文件）")
            btn_rm.clicked.connect(lambda: self.removeRequested.emit(self.doc_path))
            lay.addWidget(btn_rm)

    def mousePressEvent(self, ev: QtGui.QMouseEvent) -> None:
        if ev.button() == Qt.MouseButton.LeftButton:
            self.selected.emit(self.doc_path)
        super().mousePressEvent(ev)


class SessionPickerPopup(QFrame):
    """Visual thumbnail gallery popup for switching between live AI figures at a glance."""

    docChosen = Signal(str)
    renameChosen = Signal(str, str)
    removeChosen = Signal(str)
    openFileRequested = Signal()
    newFileRequested = Signal()
    quitRequested = Signal()

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent, Qt.WindowType.Popup | Qt.WindowType.FramelessWindowHint)
        self.setFixedWidth(410)
        self.setStyleSheet(
            "SessionPickerPopup { background:#ffffff; border:1px solid #cbd5e1; border-radius:12px; }"
        )
        self._root_lay = QVBoxLayout(self)
        self._root_lay.setContentsMargins(12, 10, 12, 10)
        self._root_lay.setSpacing(8)

        hdr = QLabel("看图切换图纸（点卡片即切换）")
        hdr.setStyleSheet("font-size:12px; font-weight:700; color:#334155;")
        self._root_lay.addWidget(hdr)

        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.Shape.NoFrame)
        self._scroll.setMaximumHeight(320)
        self._scroll.setStyleSheet("background:transparent;")
        self._list_box = QWidget()
        self._list_box.setStyleSheet("background:transparent;")
        self._cards_lay = QVBoxLayout(self._list_box)
        self._cards_lay.setContentsMargins(0, 0, 2, 0)
        self._cards_lay.setSpacing(6)
        self._scroll.setWidget(self._list_box)
        self._root_lay.addWidget(self._scroll)

        sep = QFrame()
        sep.setFrameShape(QFrame.Shape.HLine)
        sep.setStyleSheet("color:#e2e8f0;")
        self._root_lay.addWidget(sep)

        foot = QHBoxLayout()
        foot.setSpacing(6)
        b_open = QPushButton("打开电脑图纸…")
        b_open.setObjectName("topOutline")
        b_open.clicked.connect(lambda: (self.hide(), self.openFileRequested.emit()))
        b_new = QPushButton("新建空白画布")
        b_new.setObjectName("topOutline")
        b_new.clicked.connect(lambda: (self.hide(), self.newFileRequested.emit()))
        b_quit = QPushButton("退出")
        b_quit.setObjectName("topGhost")
        b_quit.clicked.connect(lambda: (self.hide(), self.quitRequested.emit()))
        foot.addWidget(b_open)
        foot.addWidget(b_new)
        foot.addStretch()
        foot.addWidget(b_quit)
        self._root_lay.addLayout(foot)

    def populate(self, items: Sequence[Dict[str, Any]], current_doc: Path, thumb_fn: Any) -> None:
        while self._cards_lay.count():
            w = self._cards_lay.takeAt(0).widget()
            if w is not None:
                w.deleteLater()
        cur_norm = str(current_doc).lower()
        for item in items:
            dp = str(item["doc"])
            is_cur = dp.lower() == cur_norm
            pm = thumb_fn(Path(dp))
            card = SessionCardWidget(
                doc_path=dp,
                title=str(item.get("title") or "未命名图纸"),
                summary=str(item.get("chem_summary") or "化学图纸"),
                time_text=_format_relative_time(int(item.get("updated_ts", 0))),
                review_count=int(item.get("open_review_count", 0)),
                is_current=is_cur,
                thumb_pm=pm,
            )
            card.selected.connect(lambda p: (self.hide(), self.docChosen.emit(p)))
            card.renameRequested.connect(lambda p, t: (self.hide(), self.renameChosen.emit(p, t)))
            card.removeRequested.connect(lambda p: self.removeChosen.emit(p))
            self._cards_lay.addWidget(card)
        self._cards_lay.addStretch()


class ToolFlyoutPopup(QFrame):
    """ChemDraw-style tear-away flyout sub-palette popping right beside a grouped left-rail tool."""

    optionSelected = Signal(dict)
    footerClicked = Signal()

    def __init__(
        self,
        title: str,
        options: Sequence[Dict[str, Any]],
        *,
        columns: int = 3,
        footer_text: str = "",
        parent: Optional[QWidget] = None,
    ) -> None:
        super().__init__(parent, Qt.WindowType.Popup | Qt.WindowType.FramelessWindowHint)
        self._options = list(options)
        self._btns: List[Tuple[str, QToolButton]] = []
        self.setStyleSheet(
            "ToolFlyoutPopup { background:#ffffff; border:1px solid #cbd5e1; border-radius:10px; }"
        )
        root = QVBoxLayout(self)
        root.setContentsMargins(9, 8, 9, 8)
        root.setSpacing(6)

        hdr = QLabel(title)
        hdr.setStyleSheet("font-size:11px; font-weight:700; color:#64748b; background:transparent; border:none;")
        root.addWidget(hdr)

        grid = QGridLayout()
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setSpacing(4)
        for idx, opt in enumerate(self._options):
            b = QToolButton()
            b.setObjectName("palBtn")
            b.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextUnderIcon)
            b.setText(str(opt["label"]))
            b.setIcon(make_tool_icon(str(opt["icon"]), 19))
            b.setIconSize(QtCore.QSize(19, 19))
            b.setFixedSize(54, 46)
            b.setToolTip(str(opt.get("tip") or opt["label"]))
            b.setCursor(Qt.CursorShape.PointingHandCursor)
            b.setCheckable(True)
            b.clicked.connect(lambda _=False, o=opt: self._pick(o))
            grid.addWidget(b, idx // max(1, columns), idx % max(1, columns))
            self._btns.append((str(opt["id"]), b))
        root.addLayout(grid)

        if footer_text:
            sep = QFrame()
            sep.setFrameShape(QFrame.Shape.HLine)
            sep.setStyleSheet("color:#e2e8f0;")
            root.addWidget(sep)
            bf = QPushButton(footer_text)
            bf.setObjectName("topGhost")
            bf.setCursor(Qt.CursorShape.PointingHandCursor)
            bf.clicked.connect(lambda: (self.hide(), self.footerClicked.emit()))
            root.addWidget(bf)

    def set_active_id(self, opt_id: str) -> None:
        for oid, b in self._btns:
            b.setChecked(oid == opt_id)

    def _pick(self, opt: Dict[str, Any]) -> None:
        self.hide()
        self.optionSelected.emit(opt)


class ToolFlyoutButton(QToolButton):
    """ChemDraw-style grouped rail button with bottom-right disclosure triangle & press-hold / click-again flyout."""

    activatedOption = Signal(dict)
    footerActionTriggered = Signal()

    def __init__(
        self,
        group_title: str,
        options: Sequence[Dict[str, Any]],
        *,
        columns: int = 3,
        footer_text: str = "",
        parent: Optional[QWidget] = None,
    ) -> None:
        super().__init__(parent)
        self.options: List[Dict[str, Any]] = list(options)
        self.current_option: Dict[str, Any] = self.options[0]
        self._was_checked_on_press = False
        self._flyout_opened_this_press = False

        self.setObjectName("palBtn")
        self.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextUnderIcon)
        self.setFixedSize(50, 46)
        self.setIconSize(QtCore.QSize(19, 19))
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setCheckable(True)

        self._hold_timer = QTimer(self)
        self._hold_timer.setSingleShot(True)
        self._hold_timer.setInterval(220)
        self._hold_timer.timeout.connect(self._open_flyout)

        self._popup = ToolFlyoutPopup(
            group_title,
            self.options,
            columns=columns,
            footer_text=footer_text,
            parent=self.window() or self,
        )
        self._popup.optionSelected.connect(self._on_option_chosen)
        self._popup.footerClicked.connect(self.footerActionTriggered.emit)
        self._sync_face()

    def _sync_face(self) -> None:
        opt = self.current_option
        self.setText(str(opt["label"]))
        self.setIcon(make_tool_icon(str(opt["icon"]), 19))
        tip = str(opt.get("tip") or opt["label"])
        self.setToolTip(f"{tip}\n（再点一下、右键或长按展开更多样式）")

    def select_option_by_id(self, opt_id: str) -> bool:
        for opt in self.options:
            if opt["id"] == opt_id:
                self.current_option = opt
                self._sync_face()
                return True
        return False

    def _open_flyout(self) -> None:
        self._flyout_opened_this_press = True
        self._popup.set_active_id(str(self.current_option["id"]))
        self._popup.adjustSize()
        pos = self.mapToGlobal(QtCore.QPoint(self.width() + 5, -4))
        self._popup.move(pos)
        self._popup.show()

    def _on_option_chosen(self, opt: Dict[str, Any]) -> None:
        self.current_option = opt
        self._sync_face()
        self.activatedOption.emit(opt)

    def mousePressEvent(self, ev: QtGui.QMouseEvent) -> None:
        if ev.button() == Qt.MouseButton.RightButton:
            self._open_flyout()
            ev.accept()
            return
        if ev.button() == Qt.MouseButton.LeftButton:
            self._was_checked_on_press = self.isChecked()
            self._flyout_opened_this_press = False
            p = ev.position()
            # Clicking directly on the bottom-right disclosure triangle immediately opens the flyout
            if p.x() >= self.width() - 14 and p.y() >= self.height() - 14:
                self._open_flyout()
                ev.accept()
                return
            self._hold_timer.start()
        super().mousePressEvent(ev)

    def mouseReleaseEvent(self, ev: QtGui.QMouseEvent) -> None:
        self._hold_timer.stop()
        if ev.button() == Qt.MouseButton.LeftButton:
            if self._flyout_opened_this_press:
                self.setDown(False)
                ev.accept()
                return
            # Clicking an already-active grouped button gently opens its flyout so beginners discover all variants!
            if self._was_checked_on_press and self.rect().contains(ev.position().toPoint()):
                self.setDown(False)
                self._open_flyout()
                ev.accept()
                return
            self.setDown(False)
            if self.rect().contains(ev.position().toPoint()):
                self.activatedOption.emit(self.current_option)
            ev.accept()
            return
        super().mouseReleaseEvent(ev)

    def paintEvent(self, ev: QtGui.QPaintEvent) -> None:
        super().paintEvent(ev)
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        w, h = self.width(), self.height()
        tri = QPolygonF([QPointF(w - 3.5, h - 9.5), QPointF(w - 3.5, h - 3.5), QPointF(w - 9.5, h - 3.5)])
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor("#1d4ed8") if self.isChecked() else QColor("#94a3b8"))
        p.drawPolygon(tri)
        p.end()


class TemplateRailButton(QToolButton):
    """Unified ChemDraw-style template/ring rail button: click stamps active template, click-again/hold/right-click pops full template library."""

    activateTemplate = Signal(dict)
    openLibraryRequested = Signal()

    def __init__(self, initial_entry: Dict[str, Any], parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.current_entry: Dict[str, Any] = dict(initial_entry)
        self._was_checked_on_press = False
        self._popup_opened_this_press = False

        self.setObjectName("palBtn")
        self.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextUnderIcon)
        self.setFixedSize(50, 46)
        self.setIconSize(QtCore.QSize(19, 19))
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setCheckable(True)

        self._hold_timer = QTimer(self)
        self._hold_timer.setSingleShot(True)
        self._hold_timer.setInterval(220)
        self._hold_timer.timeout.connect(self._trigger_popup)
        self.set_entry(self.current_entry)

    def set_entry(self, entry: Dict[str, Any]) -> None:
        self.current_entry = dict(entry)
        title = str(entry.get("title") or "模板").strip()
        short_lbl = title.split()[0][:3] if len(title) > 3 else title
        rk = str(entry.get("ring_kind") or "").lower()
        spec_l = str(entry.get("spec") or "").lower()
        if rk == "benzene" or spec_l == "c1ccccc1":
            icon_k = "ring_benzene"
        elif rk == "cyclohexane" or spec_l == "c1ccccc1".upper():
            icon_k = "ring_cyclohexane"
        elif rk == "cyclopentane" or spec_l == "c1cccc1":
            icon_k = "ring_cyclopentane"
        elif "glc" in spec_l or "gal" in spec_l or "man" in spec_l or "rha" in spec_l or "pyranose" in spec_l:
            icon_k = "ring_chair"
        elif "c1ccc2ccccc2c1" in spec_l:
            icon_k = "ring_naphthalene"
        elif spec_l == "c1ccncc1":
            icon_k = "ring_pyridine"
        else:
            icon_k = "templates"
        self.setText(short_lbl)
        self.setIcon(make_tool_icon(icon_k, 19))
        self.setToolTip(f"当前模板：{title}（点键并环 / 点原子接环 / 点空白放置）\n再点一下、右键或长按展开全学科模板库")

    def _trigger_popup(self) -> None:
        self._popup_opened_this_press = True
        self.openLibraryRequested.emit()

    def mousePressEvent(self, ev: QtGui.QMouseEvent) -> None:
        if ev.button() == Qt.MouseButton.RightButton:
            self._trigger_popup()
            ev.accept()
            return
        if ev.button() == Qt.MouseButton.LeftButton:
            self._was_checked_on_press = self.isChecked()
            self._popup_opened_this_press = False
            p = ev.position()
            if p.x() >= self.width() - 14 and p.y() >= self.height() - 14:
                self._trigger_popup()
                ev.accept()
                return
            self._hold_timer.start()
        super().mousePressEvent(ev)

    def mouseReleaseEvent(self, ev: QtGui.QMouseEvent) -> None:
        self._hold_timer.stop()
        if ev.button() == Qt.MouseButton.LeftButton:
            if self._popup_opened_this_press:
                self.setDown(False)
                ev.accept()
                return
            if self._was_checked_on_press and self.rect().contains(ev.position().toPoint()):
                self.setDown(False)
                self._trigger_popup()
                ev.accept()
                return
            self.setDown(False)
            if self.rect().contains(ev.position().toPoint()):
                self.activateTemplate.emit(self.current_entry)
            ev.accept()
            return
        super().mouseReleaseEvent(ev)

    def paintEvent(self, ev: QtGui.QPaintEvent) -> None:
        super().paintEvent(ev)
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        w, h = self.width(), self.height()
        tri = QPolygonF([QPointF(w - 3.5, h - 9.5), QPointF(w - 3.5, h - 3.5), QPointF(w - 9.5, h - 3.5)])
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor("#1d4ed8") if self.isChecked() else QColor("#94a3b8"))
        p.drawPolygon(tri)
        p.end()


class TeachAIDialog(QDialog):
    def __init__(self, edits: Sequence[Dict[str, Any]], parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("把刚才的微调教给 AI")
        self.resize(420, 260)
        lay = QVBoxLayout(self)
        lay.addWidget(QLabel("检测到你刚才做了这些微调："))
        lst = QListWidget()
        lst.setMaximumHeight(95)
        for e in edits:
            lst.addItem(str(e.get("summary") or ""))
        lay.addWidget(lst)
        lay.addWidget(QLabel("选填一句大白话原因，让 AI 明白什么时候照这样做："))
        self.ed_note = QTextEdit()
        self.ed_note.setPlaceholderText("例如：失败的结构统一标灰，反应条件短字用 17 号字")
        self.ed_note.setMaximumHeight(72)
        lay.addWidget(self.ed_note)
        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.button(QDialogButtonBox.StandardButton.Ok).setText("记住这个习惯")
        btns.button(QDialogButtonBox.StandardButton.Cancel).setText("取消")
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)


class PeriodicTableDialog(QDialog):
    """Interactive 118-element IUPAC Periodic Table dialog (click any element to pick for canvas drawing)."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("元素周期表（点击任意元素即可用于替换原子或落笔）")
        self.resize(980, 560)
        self.selected_symbol: Optional[str] = None

        from .periodic_table import ELEMENT_CATEGORIES, get_periodic_table

        data = get_periodic_table()
        elements = data.get("elements") or []

        lay = QVBoxLayout(self)
        lay.setContentsMargins(12, 10, 12, 10)
        lay.setSpacing(8)

        # Live element detail banner (updates on hover)
        info_card = QFrame()
        info_card.setStyleSheet(
            "QFrame { background:#f8fafc; border:1px solid #cbd5e1; border-radius:10px; }"
            "QLabel { color:#0f172a; }"
        )
        ic_lay = QHBoxLayout(info_card)
        ic_lay.setContentsMargins(14, 8, 14, 8)
        self.lbl_big_sym = QLabel("Pd")
        self.lbl_big_sym.setStyleSheet(
            "font-size:26px; font-weight:800; color:#1d4ed8; background:#dbeafe; "
            "border-radius:8px; padding:4px 12px;"
        )
        self.lbl_big_sym.setFixedWidth(74)
        self.lbl_big_sym.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.lbl_info_main = QLabel("悬停任意元素查看精确原子量、电负性、常见价态与电子排布；单击即可选中用于画图")
        self.lbl_info_main.setStyleSheet("font-size:13px; font-weight:600;")
        self.lbl_info_sub = QLabel("共 118 号元素（含过渡金属、镧系、锕系与主族）")
        self.lbl_info_sub.setStyleSheet("font-size:11.5px; color:#475569;")
        v_info = QVBoxLayout()
        v_info.setSpacing(2)
        v_info.addWidget(self.lbl_info_main)
        v_info.addWidget(self.lbl_info_sub)
        ic_lay.addWidget(self.lbl_big_sym)
        ic_lay.addLayout(v_info, 1)
        lay.addWidget(info_card)

        grid_w = QWidget()
        grid = QGridLayout(grid_w)
        grid.setSpacing(3)
        grid.setContentsMargins(0, 0, 0, 0)

        for el in elements:
            sym = el["symbol"]
            z = el["number"]
            zh = el["zh_name"]
            bg = el["bg"]
            fg = el["fg"]
            btn = QPushButton(f"{z}\n{sym}\n{zh}")
            btn.setFixedSize(49, 44)
            btn.setCursor(Qt.CursorShape.PointingHandCursor)
            btn.setStyleSheet(
                f"QPushButton {{ background:{bg}; color:{fg}; border:1px solid rgba(15,23,42,0.14); "
                f"border-radius:5px; font-size:9.5px; font-weight:700; padding:1px; }}"
                f"QPushButton:hover {{ border:2px solid #2563eb; background:#ffffff; }}"
            )
            btn.setToolTip(
                f"{z} {sym} {zh} ({el['en_name']})\n"
                f"原子量: {el['atomic_weight']} | 同位素: {el['exact_mass']}\n"
                f"常见价态: {el['oxidation_states']} | 电负性: {el['electronegativity'] or '-'}\n"
                f"电子排布: {el['electron_config']}"
            )
            btn.clicked.connect(lambda _=False, s=sym: self._pick(s))
            btn.enterEvent = (lambda ev, e=el, b=btn: (self._show_el(e), QPushButton.enterEvent(b, ev)))  # type: ignore[assignment]
            grid.addWidget(btn, int(el["grid_row"]) - 1, int(el["grid_col"]) - 1)

        # Spacer row between main periods (1-7) and f-block (La-Lu / Ac-Lr)
        lbl_f = QLabel("57–71 镧系\n89–103 锕系")
        lbl_f.setStyleSheet("font-size:10px; color:#64748b;")
        lbl_f.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        grid.addWidget(lbl_f, 8, 0, 2, 3)

        lay.addWidget(grid_w, 1)

        # Compact legend + close button
        foot = QHBoxLayout()
        for ck in ("nonmetal", "halogen", "transition_metal", "metalloid", "lanthanide", "actinide"):
            ci = ELEMENT_CATEGORIES[ck]
            tag = QLabel(f" {ci['zh']} ")
            tag.setStyleSheet(f"background:{ci['bg']}; color:{ci['fg']}; border-radius:4px; font-size:10.5px; padding:2px 6px;")
            foot.addWidget(tag)
        foot.addStretch(1)
        b_close = QPushButton("关闭")
        b_close.clicked.connect(self.reject)
        foot.addWidget(b_close)
        lay.addLayout(foot)

    def _show_el(self, el: Dict[str, Any]) -> None:
        self.lbl_big_sym.setText(el["symbol"])
        self.lbl_big_sym.setStyleSheet(
            f"font-size:26px; font-weight:800; color:{el['fg']}; background:{el['bg']}; "
            f"border-radius:8px; padding:4px 12px;"
        )
        self.lbl_info_main.setText(
            f"#{el['number']}  {el['symbol']}  {el['zh_name']} ({el['en_name']})  ·  {el['category_zh']}  ·  原子量 {el['atomic_weight']} g/mol"
        )
        eneg = f"{el['electronegativity']}" if el.get("electronegativity") is not None else "-"
        self.lbl_info_sub.setText(
            f"最丰同位素: {el['exact_mass']}   |   常见氧化态: {el['oxidation_states']}   |   鲍林电负性: {eneg}   |   电子排布: {el['electron_config']}"
        )

    def _pick(self, symbol: str) -> None:
        self.selected_symbol = symbol
        self.accept()


class ReagentInventoryDialog(QDialog):
    """Local X-MOL / Excel lab reagent inventory manager and low-context search dialog."""

    def __init__(
        self,
        *,
        home: Optional[Path] = None,
        canvas_state: Optional[StudioState] = None,
        parent: Optional[QWidget] = None,
    ) -> None:
        super().__init__(parent)
        self._home = home
        self._canvas_state = canvas_state
        self.setWindowTitle("课题组试剂库存（X-MOL / Excel 本地索引）")
        self.resize(900, 560)
        self.setStyleSheet(
            "QDialog { background:#ffffff; color:#0f172a; }"
            "QLabel { color:#1e293b; }"
            "QLineEdit { border:1px solid #cbd5e1; border-radius:6px; padding:6px 10px; font-size:13px; background:#ffffff; }"
            "QLineEdit:focus { border-color:#2563eb; }"
            "QPushButton { border:1px solid #cbd5e1; border-radius:6px; padding:6px 12px; background:#ffffff; color:#0f172a; font-size:12px; }"
            "QPushButton:hover { background:#f8fafc; }"
            "QPushButton#primaryBtn { background:#2563eb; color:#ffffff; border-color:#2563eb; font-weight:600; }"
            "QPushButton#primaryBtn:hover { background:#1d4ed8; }"
            "QTableWidget { border:1px solid #e2e8f0; border-radius:6px; gridline-color:#f1f5f9; font-size:12px; }"
            "QHeaderView::section { background:#f8fafc; color:#334155; font-weight:600; border:none; border-bottom:1px solid #e2e8f0; padding:6px 8px; }"
        )

        root = QVBoxLayout(self)
        root.setContentsMargins(16, 14, 16, 14)
        root.setSpacing(10)

        # Top summary & action bar
        top_row = QHBoxLayout()
        self.lbl_summary = QLabel("尚未导入库存表")
        self.lbl_summary.setStyleSheet("font-size:12px; color:#475569;")
        top_row.addWidget(self.lbl_summary, 1)

        self.btn_import = QPushButton("导入 / 更新 Excel (X-MOL)…")
        self.btn_import.setObjectName("primaryBtn")
        self.btn_import.clicked.connect(self._on_import)
        top_row.addWidget(self.btn_import)

        self.btn_check_canvas = QPushButton("盘点当前画布反应")
        self.btn_check_canvas.clicked.connect(self._on_check_canvas)
        top_row.addWidget(self.btn_check_canvas)

        self.btn_clear = QPushButton("清空")
        self.btn_clear.clicked.connect(self._on_clear)
        top_row.addWidget(self.btn_clear)
        root.addLayout(top_row)

        tip = QLabel("导入后保存在本机 SQLite 索引，AI 设计反应时可直接按 CAS 或缩写查柜位，不再把整张 Excel 塞进对话上下文。")
        tip.setWordWrap(True)
        tip.setStyleSheet("font-size:12px; color:#64748b; background:#f8fafc; border:1px solid #e2e8f0; border-radius:6px; padding:7px 10px;")
        root.addWidget(tip)

        # Search bar
        search_row = QHBoxLayout()
        self.ed_query = QLineEdit()
        self.ed_query.setPlaceholderText("搜索 CAS 号、中文名、英文名、常见缩写（如 Pd(PPh3)4 / Selectfluor / K2CO3 / DMF）或柜号…")
        self.ed_query.textChanged.connect(self._refresh_table)
        search_row.addWidget(self.ed_query, 1)

        self.chk_instock = QCheckBox("仅看在库")
        self.chk_instock.setChecked(True)
        self.chk_instock.toggled.connect(self._refresh_table)
        search_row.addWidget(self.chk_instock)

        self.chk_group = QCheckBox("按 CAS 合并")
        self.chk_group.setChecked(True)
        self.chk_group.toggled.connect(self._refresh_table)
        search_row.addWidget(self.chk_group)
        root.addLayout(search_row)

        # Result table
        self.tbl = QTableWidget(0, 6)
        self.tbl.setHorizontalHeaderLabels(["试剂名称", "CAS 号", "在库瓶数 / 规格", "存放位置（柜号）", "状态", "最近入库"])
        self.tbl.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.tbl.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.tbl.verticalHeader().setVisible(False)
        self.tbl.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        self.tbl.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        self.tbl.horizontalHeader().setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        self.tbl.horizontalHeader().setSectionResizeMode(3, QHeaderView.ResizeMode.Stretch)
        self.tbl.horizontalHeader().setSectionResizeMode(4, QHeaderView.ResizeMode.ResizeToContents)
        self.tbl.horizontalHeader().setSectionResizeMode(5, QHeaderView.ResizeMode.ResizeToContents)
        self.tbl.cellDoubleClicked.connect(self._on_copy_row)
        root.addWidget(self.tbl, 1)

        # Bottom status & close
        bot = QHBoxLayout()
        self.lbl_foot = QLabel("双击任意行可复制「名称 · CAS · 柜号」")
        self.lbl_foot.setStyleSheet("font-size:12px; color:#64748b;")
        bot.addWidget(self.lbl_foot, 1)
        btn_close = QPushButton("关闭")
        btn_close.clicked.connect(self.accept)
        bot.addWidget(btn_close)
        root.addLayout(bot)

        self._refresh_status()
        self._refresh_table()

    def _refresh_status(self) -> None:
        from .inventory import inventory_status

        st = inventory_status(home=self._home)
        if st.get("loaded"):
            src = st.get("source_file") or "本地索引"
            ts = str(st.get("imported_at") or "").replace("T", " ")
            self.lbl_summary.setText(
                f"已加载：{src}  ·  共 {st['total_rows']} 条记录（在库 {st['in_stock_rows']}，独立 CAS {st['unique_cas']}） ·  更新于 {ts}"
            )
        else:
            self.lbl_summary.setText("尚未导入课题组库存表（支持 X-MOL 导出的 .xls / .xlsx / .csv）")

    def _refresh_table(self) -> None:
        from .inventory import search_inventory

        q = self.ed_query.text().strip()
        grouped = self.chk_group.isChecked()
        res = search_inventory(
            q,
            in_stock_only=self.chk_instock.isChecked(),
            limit=60,
            group_by_cas=grouped,
            home=self._home,
        )
        items = res.get("items") or []
        self.tbl.setRowCount(len(items))
        for r_i, it in enumerate(items):
            nm = " / ".join(x for x in (it.get("name_zh"), it.get("name_en")) if x) or it.get("cas") or "-"
            cas_s = str(it.get("cas") or "-")
            if grouped:
                spec_s = f"{it.get('bottles', 0)} 瓶" if it.get("in_stock") else f"0 瓶（共 {it.get('total_records', 0)} 条）"
                loc_s = " | ".join(it.get("locations") or []) or "未填位置"
                dt_s = str(it.get("latest_in") or "")
            else:
                spec_s = " · ".join(x for x in (it.get("spec"), it.get("purity")) if x) or "-"
                loc_s = str(it.get("location") or "未填位置")
                dt_s = str(it.get("created_at") or "")
            st_s = "在库" if it.get("in_stock") else "已用完"
            for c_i, val in enumerate((nm, cas_s, spec_s, loc_s, st_s, dt_s)):
                cell = QTableWidgetItem(val)
                if c_i == 4:
                    cell.setForeground(QColor("#15803d" if it.get("in_stock") else "#b91c1c"))
                self.tbl.setItem(r_i, c_i, cell)
        if not res.get("loaded"):
            self.lbl_foot.setText("尚未导入库存表，点击右上角「导入 / 更新 Excel (X-MOL)…」开始使用。")
        else:
            rcas = f"（已按缩写匹配 CAS {res['resolved_cas']}）" if res.get("resolved_cas") and q and res["resolved_cas"] not in q else ""
            self.lbl_foot.setText(f"匹配到 {res.get('total_matched', 0)} 项{rcas}，当前显示前 {len(items)} 项 · 双击任意行复制信息")

    def _on_import(self) -> None:
        from .inventory import import_inventory

        fp, _ = QFileDialog.getOpenFileName(
            self,
            "选择 X-MOL / Excel 试剂库存表",
            str(Path.home()),
            "Excel / CSV 库存表 (*.xls *.xlsx *.csv *.tsv);;所有文件 (*.*)",
        )
        if not fp:
            return
        try:
            res = import_inventory(fp, mode="replace", home=self._home)
            self._refresh_status()
            self._refresh_table()
            self.lbl_foot.setText(
                f"导入完成：{res['imported_rows']} 条记录（独立 CAS {res['unique_cas']}，在库 {res['in_stock_rows']}）"
            )
        except Exception as exc:
            QMessageBox.warning(self, "导入失败", str(exc))

    def _on_check_canvas(self) -> None:
        from .inventory import check_canvas_inventory

        if self._canvas_state is None:
            QMessageBox.information(self, "盘点当前画布反应", "当前未关联活动画布。")
            return
        try:
            cv = self._canvas_state._load()
            res = check_canvas_inventory(cv._wb, home=self._home)
            if not res.get("loaded"):
                QMessageBox.information(self, "盘点当前画布反应", "请先导入课题组试剂库存表。")
                return
            lines = []
            if res.get("in_stock"):
                lines.append("【组内现货】")
                for h in res["in_stock"]:
                    locs = "；".join(h.get("locations") or [])
                    lines.append(f"  - {h['query']}（CAS {h['cas']}，{h['bottles']} 瓶）：{locs}")
            if res.get("depleted"):
                lines.append("\n【已用完 / 需补货】")
                for h in res["depleted"]:
                    lines.append(f"  - {h['query']}（CAS {h['cas']}）")
            if res.get("missing"):
                lines.append("\n【未在库存表查到】")
                lines.append("  - " + "、".join(res["missing"]))
            if not lines:
                lines.append("当前画布未检测到可盘点的反应条件或具名试剂。")
            QMessageBox.information(self, "当前画布反应试剂盘点", "\n".join(lines))
        except Exception as exc:
            QMessageBox.warning(self, "盘点失败", str(exc))

    def _on_clear(self) -> None:
        from .inventory import clear_inventory

        ans = QMessageBox.question(self, "清空本地库存", "确定清空本机导入的试剂库存索引？（不会删除你的原始 Excel 文件）")
        if ans != QMessageBox.StandardButton.Yes:
            return
        clear_inventory(home=self._home)
        self._refresh_status()
        self._refresh_table()

    def _on_copy_row(self, row: int, _col: int) -> None:
        nm = self.tbl.item(row, 0).text() if self.tbl.item(row, 0) else ""
        cas = self.tbl.item(row, 1).text() if self.tbl.item(row, 1) else ""
        loc = self.tbl.item(row, 3).text() if self.tbl.item(row, 3) else ""
        txt = f"{nm} | CAS {cas} | {loc}"
        QApplication.clipboard().setText(txt)
        self.lbl_foot.setText(f"已复制：{txt}")


class CustomNicknamesDialog(QDialog):
    """Manage personal/lab custom chemical abbreviations (shared with AI Agents, auto-used in expand & HRMS)."""

    def __init__(self, home: Optional[Union[str, Path]] = None, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._home = home
        self.setWindowTitle("个人 / 课题组自定义化学缩写词典（支持自动展开、HRMS 与投料精准换算）")
        self.resize(680, 460)

        lay = QVBoxLayout(self)
        tip = QLabel(
            "在这里注册的任意缩写（如 ABz、BArF、L1）会立即在画布原地展开、分子量、4 位小数 HRMS 和投料表中生效；"
            "注册一次 ABz 还会自动识别 OABz、左翻 ABzO、SABz 和 NHABz。你的 AI 也可以直接向这里新增缩写。"
        )
        tip.setWordWrap(True)
        tip.setStyleSheet("color:#475569; font-size:12px; padding:2px 0;")
        lay.addWidget(tip)

        add_row = QHBoxLayout()
        self.ed_abbr = QLineEdit()
        self.ed_abbr.setPlaceholderText("缩写名（如 ABz）")
        self.ed_abbr.setFixedWidth(120)
        self.ed_smi = QLineEdit()
        self.ed_smi.setPlaceholderText("带挂接点 [*] 或普通 SMILES（如 [*]C(=O)c1ccccc1C#CC2CC2）")
        self.ed_note = QLineEdit()
        self.ed_note.setPlaceholderText("备注（可选）")
        self.ed_note.setFixedWidth(130)
        btn_add = QPushButton("添加 / 更新")
        btn_add.setStyleSheet("background:#2563eb; color:#ffffff; border:none; border-radius:6px; padding:5px 12px; font-weight:600;")
        btn_add.clicked.connect(self._on_add)
        add_row.addWidget(self.ed_abbr)
        add_row.addWidget(self.ed_smi, 1)
        add_row.addWidget(self.ed_note)
        add_row.addWidget(btn_add)
        lay.addLayout(add_row)

        self.list_w = QListWidget()
        lay.addWidget(self.list_w, 1)

        foot = QHBoxLayout()
        btn_del = QPushButton("删除所选缩写")
        btn_del.clicked.connect(self._on_delete)
        btn_close = QPushButton("关闭")
        btn_close.clicked.connect(self.accept)
        foot.addWidget(btn_del)
        foot.addStretch(1)
        foot.addWidget(btn_close)
        lay.addLayout(foot)
        self._reload()

    def _reload(self) -> None:
        from .chem_polish import list_custom_nicknames

        self.list_w.clear()
        res = list_custom_nicknames(home=self._home)
        for e in res.get("entries") or []:
            note_s = f"  — {e['note']}" if e.get("note") else ""
            it = QListWidgetItem(f"{e['abbr']}   →   {e['star_smiles']}{note_s}")
            it.setData(Qt.ItemDataRole.UserRole, e["abbr"])
            self.list_w.addItem(it)

    def _on_add(self) -> None:
        from .chem_polish import register_custom_nickname

        abbr = self.ed_abbr.text().strip()
        smi = self.ed_smi.text().strip()
        if not abbr or not smi:
            QMessageBox.information(self, "自定义缩写", "请填写缩写名和对应的 SMILES。")
            return
        try:
            register_custom_nickname(abbr, smi, note=self.ed_note.text().strip(), home=self._home)
            self.ed_abbr.clear()
            self.ed_smi.clear()
            self.ed_note.clear()
            self._reload()
        except Exception as exc:
            QMessageBox.warning(self, "自定义缩写", str(exc))

    def _on_delete(self) -> None:
        from .chem_polish import delete_custom_nickname

        cur = self.list_w.currentItem()
        if not cur:
            return
        abbr = str(cur.data(Qt.ItemDataRole.UserRole) or "")
        if abbr:
            delete_custom_nickname(abbr, home=self._home)
            self._reload()


# ---------------------------------------------------------------------------
# Lossless Infinite-Zoom Native Vector Canvas View
# ---------------------------------------------------------------------------


class ChemCanvasView(QGraphicsView):
    statusMessage = Signal(str)
    selectionChanged = Signal(list)
    documentMutated = Signal()
    imageDropped = Signal(str)
    fileDropped = Signal(str)
    toolShortcutRequested = Signal(str)
    deleteRequested = Signal()
    aiQueueFinished = Signal()
    aiStepStarted = Signal(dict)
    deriveStepRequested = Signal()
    proposalAccepted = Signal(dict)
    zoomChanged = Signal(float)

    def __init__(self, state: StudioState, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.state = state
        self._scene = QGraphicsScene(self)
        self.setScene(self._scene)
        self.setFrameShape(QFrame.Shape.NoFrame)
        self.setRenderHints(
            QPainter.RenderHint.Antialiasing
            | QPainter.RenderHint.SmoothPixmapTransform
            | QPainter.RenderHint.TextAntialiasing
        )
        self.setViewportUpdateMode(QGraphicsView.ViewportUpdateMode.FullViewportUpdate)
        self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setResizeAnchor(QGraphicsView.ViewportAnchor.AnchorViewCenter)
        self.setBackgroundBrush(QBrush(QColor("#eef2f6")))
        self.setMouseTracking(True)
        self.setAcceptDrops(True)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

        self.active_tool: str = "select"
        self.pending_template: Optional[Dict[str, Any]] = None
        self.arrow_src_name: Optional[str] = None
        self.selected_names: List[str] = []
        self.snap: Dict[str, Any] = {}
        self.show_grid: bool = False
        self.show_conflict_boxes: bool = False

        self._svg_renderer: Optional[QSvgRenderer] = None
        self._svg_item: Optional[QGraphicsSvgItem] = None
        self._paper_rect: Optional[QGraphicsRectItem] = None
        self._ref_pixmap_item: Optional[QGraphicsPixmapItem] = None
        self._ref_scene_rect: Optional[QRectF] = None
        self._overlay_items: List[QGraphicsItem] = []
        self._hover_items: List[QGraphicsItem] = []
        self._hover_atom: Optional[Dict[str, Any]] = None
        self._hover_bond: Optional[Dict[str, Any]] = None
        self._inline_editor: Optional[QLineEdit] = None
        self._inline_atom: Optional[Dict[str, Any]] = None

        self._drag_state: Optional[Dict[str, Any]] = None
        self._guide_lines: List[QGraphicsItem] = []
        self._chain_drag: Optional[Dict[str, Any]] = None
        self._marquee_state: Optional[Dict[str, Any]] = None
        self._lasso_state: Optional[Dict[str, Any]] = None
        self._rot_drag: Optional[Dict[str, Any]] = None
        self._rot_handle_info: Optional[Dict[str, Any]] = None
        self._scale_handles: List[Dict[str, Any]] = []
        self._scale_drag: Optional[Dict[str, Any]] = None
        self._bend_handle_info: Optional[Dict[str, Any]] = None
        self._bend_drag: Optional[Dict[str, Any]] = None
        self._proposal_rects: List[Tuple[QRectF, Dict[str, Any]]] = []
        self._bond_drag: Optional[Dict[str, Any]] = None
        self._red_draft: Optional[Dict[str, Any]] = None
        self._panning: bool = False
        self._pan_start: QPointF = QPointF()

        self._ai_cursor = AIGhostCursorItem()
        self._ai_ripple = AIRippleItem()
        self._ai_focus_rect: Optional[QGraphicsRectItem] = None
        self._ai_queue: List[Dict[str, Any]] = []
        self._ai_playing: bool = False
        self._ai_anim = QVariantAnimation()
        self._ai_anim.setDuration(420)
        self._ai_anim.setEasingCurve(QEasingCurve.Type.OutCubic)
        self._ai_anim.valueChanged.connect(self._on_ai_cursor_move)
        self._ai_anim.finished.connect(self._on_ai_cursor_landed)
        self._current_ai_step: Optional[Dict[str, Any]] = None
        self._ai_dwell_timer = QTimer(self)
        self._ai_dwell_timer.setSingleShot(True)
        self._ai_dwell_timer.timeout.connect(self._advance_ai_queue)
        self._fitted_once: bool = False
        self._demo_zoom_cap: Optional[float] = None
        self._demo_bottom_reserve_px: int = 0

    def set_tool(self, tool: str, template: Optional[Dict[str, Any]] = None) -> None:
        self.active_tool = tool
        self.pending_template = template
        self.arrow_src_name = None
        self._clear_hover()
        if tool == "redpen":
            self.setCursor(Qt.CursorShape.CrossCursor)
            self.statusMessage.emit("红笔已拿起：点选元素或拖出红框留言给 AI（按 Esc 切回指针）")
        elif tool == "lasso":
            self.setCursor(Qt.CursorShape.CrossCursor)
            self.statusMessage.emit("套索自由圈选：按住鼠标左键绕着圈出局部任意对象，松手即选中")
        elif tool == "chain":
            self.setCursor(Qt.CursorShape.CrossCursor)
            self.statusMessage.emit("连续锯齿碳链工具：在空白处或原子上按住拖动拉出任意长度锯齿碳链（松手生成）")
        elif tool == "stamp" and template:
            self.setCursor(Qt.CursorShape.CrossCursor)
            if template.get("ring_kind"):
                self.statusMessage.emit(f"「{template['title']}」：点化学键自动并环 · 点原子单键接环 · 点空白处放新环（按 Esc 取消）")
            else:
                self.statusMessage.emit(f"点击白纸任意位置放置「{template['title']}」（按 Esc 取消）")
        elif tool.startswith("bond_"):
            self.setCursor(Qt.CursorShape.PointingHandCursor)
            self.statusMessage.emit("点原子自动长新键 · 按住原子拖拽自由角度拉键或吸合闭环 · 点化学键改键型")
        elif tool == "atom_stamp" and template:
            self.setCursor(Qt.CursorShape.PointingHandCursor)
            self.statusMessage.emit(f"快改基团「{template.get('title', '')}」：直接点任意原子即可一键标上（按 Esc 切回指针）")
        elif tool in ("atom", "halo"):
            self.setCursor(Qt.CursorShape.PointingHandCursor)
            self.statusMessage.emit("点原子改基团，或悬停直接敲字母键 / 空格原地输入")
        elif tool.startswith("arrow_") or tool == "arc_link":
            self.setCursor(Qt.CursorShape.CrossCursor)
            self.statusMessage.emit("依次点击起点原料和终点产物即可连接")
        elif tool == "text":
            self.setCursor(Qt.CursorShape.IBeamCursor)
            self.statusMessage.emit("点击画布任意位置添加文字或反应条件")
        elif tool == "dim":
            self.setCursor(Qt.CursorShape.PointingHandCursor)
            self.statusMessage.emit("点击任意失败结构即可一键标灰")
        elif tool == "eraser":
            self.setCursor(Qt.CursorShape.PointingHandCursor)
            self.statusMessage.emit("点击任意元素即可删除")
        else:
            self.setCursor(Qt.CursorShape.ArrowCursor)
            self.statusMessage.emit("拖框多选 · 悬停原子敲 O/N/F/Cl/空格秒改基团 · 悬停键敲 1/2/3 改键级 · Ctrl+V 可粘截图或 ChemDraw")

    def reload_from_state(self, snap: Optional[Dict[str, Any]] = None, *, fit: bool = False) -> None:
        self._close_inline_editor()
        data = snap if snap is not None else self.state.svg_snapshot()
        self.snap = data
        self._render_svg_onto_scene(data["svg_text"], data["svg_w"], data["svg_h"], draw_overlays=True)
        if fit or not self._fitted_once:
            self.fit_to_window(prefer_width_for_tall=True)

    def current_zoom(self) -> float:
        return max(0.05, float(self.transform().m11()))

    def set_zoom(self, scale: float, *, emit_signal: bool = True) -> float:
        clamped = max(0.10, min(8.0, float(scale)))
        cur = self.current_zoom()
        if abs(clamped - cur) > 1e-4:
            self.scale(clamped / cur, clamped / cur)
        if emit_signal:
            self.zoomChanged.emit(self.current_zoom())
        return self.current_zoom()

    def zoom_by(self, factor: float) -> float:
        return self.set_zoom(self.current_zoom() * float(factor))

    def zoom_to_100(self) -> None:
        self.set_zoom(1.0)
        self.statusMessage.emit("已切换至 100% 实际比例（Ctrl + 滚轮缩放，直接滚轮上下翻页）")

    def fit_to_width(self) -> None:
        if self._paper_rect is None:
            return
        vp = self.viewport().rect()
        if vp.width() < 150 or vp.height() < 120:
            return
        pr = self._paper_rect.rect()
        scale = max(0.10, min(2.2, (vp.width() * 0.90) / max(120.0, pr.width())))
        self.resetTransform()
        self.scale(scale, scale)
        self.zoomChanged.emit(self.current_zoom())
        top_y = (vp.height() * 0.48) / max(0.10, scale)
        self.centerOn(QPointF(pr.center().x(), min(pr.center().y(), top_y)))
        self._fitted_once = True

    def fit_to_window(self, *, prefer_width_for_tall: bool = False) -> None:
        if self._paper_rect is None:
            return
        vp = self.viewport().rect()
        if vp.width() < 150 or vp.height() < 120:
            self._fitted_once = False
            return
        pr = self._paper_rect.rect()
        pgrid = (self.snap or {}).get("page_grid")
        is_multi_tall = (
            (isinstance(pgrid, dict) and int(pgrid.get("rows", 1) or 1) >= 2)
            or (pr.height() > max(1100.0, pr.width() * 1.45))
        )
        # For tall multi-page documents on initial load, fit width & start at top like ChemDraw/Word so user scrolls down naturally!
        if prefer_width_for_tall and is_multi_tall and self._demo_bottom_reserve_px <= 0:
            self.fit_to_width()
            return
        # Frame the actual chemistry content generously in view while keeping the steady large paper around it
        cbb = (self.snap or {}).get("content_bbox_pt")
        if cbb and len(cbb) == 4 and not (isinstance(pgrid, dict) and (int(pgrid.get("cols", 1) or 1) > 1 or int(pgrid.get("rows", 1) or 1) > 1)):
            focus_r = QRectF(
                float(cbb[0]) - 64.0,
                float(cbb[1]) - 56.0,
                max(220.0, float(cbb[2]) - float(cbb[0]) + 128.0),
                max(150.0, float(cbb[3]) - float(cbb[1]) + 112.0),
            )
        else:
            focus_r = pr
        eff_h = max(140.0, float(vp.height()) - float(self._demo_bottom_reserve_px or 0))
        max_sc = float(self._demo_zoom_cap) if self._demo_zoom_cap is not None else 1.55
        scale = min((vp.width() * 0.86) / max(120.0, focus_r.width()), (eff_h * 0.82) / max(100.0, focus_r.height()))
        scale = max(0.10, min(max_sc, scale))
        self.resetTransform()
        self.scale(scale, scale)
        self.zoomChanged.emit(self.current_zoom())
        ctr = focus_r.center()
        if self._demo_bottom_reserve_px > 0 and scale > 1e-3:
            # Shift camera center slightly down so the drawn chemistry sits comfortably above the bottom floating tour card
            ctr = QPointF(ctr.x(), ctr.y() + (0.48 * float(self._demo_bottom_reserve_px)) / scale)
        self.centerOn(ctr)
        self._fitted_once = True

    def showEvent(self, ev: QtGui.QShowEvent) -> None:
        super().showEvent(ev)
        if not self._fitted_once:
            QTimer.singleShot(0, self.fit_to_window)

    def _clear_overlays(self) -> None:
        for it in self._overlay_items:
            if it.scene() is self._scene:
                self._scene.removeItem(it)
        self._overlay_items.clear()
        self._clear_hover()

    def _clear_hover(self) -> None:
        for hi in self._hover_items:
            if hi.scene() is self._scene:
                self._scene.removeItem(hi)
        self._hover_items.clear()

    def _close_inline_editor(self) -> None:
        if self._inline_editor is not None:
            try:
                self._inline_editor.hide()
                self._inline_editor.deleteLater()
            except Exception:
                pass
            self._inline_editor = None
            self._inline_atom = None

    def _open_inline_atom_editor(self, atom: Dict[str, Any]) -> None:
        self._close_inline_editor()
        ed = QLineEdit(self.viewport())
        ed.setText(str(atom.get("label") or ""))
        ed.setPlaceholderText("输入基团如 NHBoc / CO2Me / Cl")
        ed.setStyleSheet(
            "QLineEdit { background:#ffffff; border:2px solid #2563eb; border-radius:5px; "
            "padding:2px 6px; font-size:12px; font-weight:600; color:#0f172a; }"
        )
        vp_pt = self.mapFromScene(QPointF(float(atom["x"]), float(atom["y"])))
        ed.setGeometry(max(6, vp_pt.x() - 18), max(6, vp_pt.y() - 14), 148, 28)
        ed.selectAll()
        ed.show()
        ed.setFocus()
        self._inline_editor = ed
        self._inline_atom = atom

        def _commit() -> None:
            if self._inline_editor is None or self._inline_atom is None:
                return
            txt = self._inline_editor.text().strip()
            target_at = self._inline_atom
            self._close_inline_editor()
            snap = self.state.hotkey_atom(target_at["mol"], target_at["node_id"], txt)
            self.reload_from_state(snap)
            self.documentMutated.emit()
            self.statusMessage.emit(f"已修改位点为 {txt or 'C'}")
            self.setFocus()

        ed.returnPressed.connect(_commit)

        orig_key = ed.keyPressEvent

        def _ed_key(kev: QtGui.QKeyEvent) -> None:
            if kev.key() == Qt.Key.Key_Escape:
                self._close_inline_editor()
                self.setFocus()
                return
            orig_key(kev)

        ed.keyPressEvent = _ed_key  # type: ignore[method-assign]

    def _ensure_ai_items_in_scene(self) -> None:
        if self._ai_cursor.scene() is not self._scene:
            self._scene.addItem(self._ai_cursor)
        if self._ai_ripple.scene() is not self._scene:
            self._scene.addItem(self._ai_ripple)

    def _render_svg_onto_scene(self, svg_text: str, svg_w: float, svg_h: float, *, draw_overlays: bool = True) -> None:
        self._clear_overlays()
        if self._svg_item is not None and self._svg_item.scene() is self._scene:
            self._scene.removeItem(self._svg_item)
        if self._paper_rect is not None and self._paper_rect.scene() is self._scene:
            self._scene.removeItem(self._paper_rect)

        w = max(120.0, float(svg_w))
        h = max(90.0, float(svg_h))
        shadow = QGraphicsRectItem(3, 4, w, h)
        shadow.setBrush(QBrush(QColor(15, 23, 42, 16)))
        shadow.setPen(Qt.PenStyle.NoPen)
        shadow.setZValue(-1)
        self._scene.addItem(shadow)
        self._overlay_items.append(shadow)

        self._paper_rect = QGraphicsRectItem(0, 0, w, h)
        self._paper_rect.setBrush(QBrush(QColor("#ffffff")))
        self._paper_rect.setPen(QPen(QColor("#dde3ec"), 1.0))
        self._paper_rect.setZValue(0)
        self._scene.addItem(self._paper_rect)

        # Optional semi-transparent reference screenshot onion-skin overlay underneath transparent vector lines
        if self._ref_pixmap_item is not None and self._ref_pixmap_item.scene() is self._scene:
            self._scene.removeItem(self._ref_pixmap_item)
            self._ref_pixmap_item = None
        self._ref_scene_rect = None
        ref_meta = (self.snap or {}).get("reference_image")
        if draw_overlays and isinstance(ref_meta, dict) and ref_meta.get("visible", True) and ref_meta.get("path"):
            ref_p = Path(str(ref_meta["path"]))
            if ref_p.is_file():
                pm = QPixmap(str(ref_p))
                if not pm.isNull():
                    pitem = QGraphicsPixmapItem(pm)
                    cbb = (self.snap or {}).get("content_bbox_pt") or [w * 0.15, h * 0.15, w * 0.85, h * 0.85]
                    cw = max(240.0, float(cbb[2]) - float(cbb[0]))
                    ch = max(140.0, float(cbb[3]) - float(cbb[1]))
                    cx = 0.5 * (float(cbb[0]) + float(cbb[2]))
                    cy = 0.5 * (float(cbb[1]) + float(cbb[3]))
                    sc = min(cw / max(1, pm.width()), ch / max(1, pm.height()))
                    rx = cx - 0.5 * pm.width() * sc
                    ry = cy - 0.5 * pm.height() * sc
                    pitem.setScale(sc)
                    pitem.setPos(rx, ry)
                    pitem.setOpacity(float(ref_meta.get("opacity", 0.32)))
                    pitem.setZValue(3)
                    self._scene.addItem(pitem)
                    self._ref_pixmap_item = pitem
                    self._ref_scene_rect = QRectF(rx, ry, pm.width() * sc, pm.height() * sc)

        if self.show_grid and self.snap:
            bl = max(10.0, float(self.snap.get("bond_length_pt", 25.2)))
            # Guard against huge canvases creating tens of thousands of QGraphicsLineItem objects
            step_x = max(bl, w / 120.0)
            step_y = max(bl, h / 120.0)
            gpen = QPen(QColor(14, 165, 233, 42), 0.7)
            x = step_x
            n_lines = 0
            while x < w and n_lines < 160:
                ln = QGraphicsLineItem(x, 0, x, h)
                ln.setPen(gpen)
                ln.setZValue(5)
                self._scene.addItem(ln)
                self._overlay_items.append(ln)
                x += step_x
                n_lines += 1
            y = step_y
            n_lines = 0
            while y < h and n_lines < 160:
                ln = QGraphicsLineItem(0, y, w, y)
                ln.setPen(gpen)
                ln.setZValue(5)
                self._scene.addItem(ln)
                self._overlay_items.append(ln)
                y += step_y
                n_lines += 1

        self._svg_renderer = QSvgRenderer(svg_text.encode("utf-8"))
        self._svg_item = QGraphicsSvgItem()
        self._svg_item.setSharedRenderer(self._svg_renderer)
        self._svg_item.setZValue(10)
        self._scene.addItem(self._svg_item)

        # ChemDraw-style multi-page dashed print boundary guides on oversized / poster canvases
        pgrid = (self.snap or {}).get("page_grid")
        if isinstance(pgrid, dict):
            pw = max(240.0, float(pgrid.get("page_w", 595.0) or 595.0))
            ph = max(240.0, float(pgrid.get("page_h", 842.0) or 842.0))
            n_cols = max(1, int(math.ceil(w / pw - 1e-3)))
            n_rows = max(1, int(math.ceil(h / ph - 1e-3)))
            if n_cols > 1 or n_rows > 1:
                pg_pen = QPen(QColor("#94a3b8"), 1.0, Qt.PenStyle.DashLine)
                for ci in range(1, n_cols):
                    gx = ci * pw
                    if gx < w - 2.0:
                        ln = QGraphicsLineItem(gx, 0.0, gx, h)
                        ln.setPen(pg_pen)
                        ln.setZValue(6)
                        self._scene.addItem(ln)
                        self._overlay_items.append(ln)
                for ri in range(1, n_rows):
                    gy = ri * ph
                    if gy < h - 2.0:
                        ln = QGraphicsLineItem(0.0, gy, w, gy)
                        ln.setPen(pg_pen)
                        ln.setZValue(6)
                        self._scene.addItem(ln)
                        self._overlay_items.append(ln)
                pfont = QtGui.QFont("Microsoft YaHei", 8)
                pnum = 1
                for ri in range(n_rows):
                    for ci in range(n_cols):
                        lbl = QGraphicsSimpleTextItem(f"第 {pnum} 页")
                        lbl.setBrush(QBrush(QColor("#94a3b8")))
                        lbl.setFont(pfont)
                        lbl.setPos(ci * pw + 10.0, ri * ph + 8.0)
                        lbl.setZValue(6)
                        self._scene.addItem(lbl)
                        self._overlay_items.append(lbl)
                        pnum += 1

        # Generous infinite-feeling workspace margins around oversized pages + fast minimal updates
        pad_s = max(320.0, 0.22 * max(w, h))
        self._scene.setSceneRect(-pad_s, -pad_s, w + 2.0 * pad_s, h + 2.0 * pad_s)
        if w * h > 1_200_000:
            self.setViewportUpdateMode(QGraphicsView.ViewportUpdateMode.MinimalViewportUpdate)
        else:
            self.setViewportUpdateMode(QGraphicsView.ViewportUpdateMode.SmartViewportUpdate)
        self._ensure_ai_items_in_scene()

        if draw_overlays and self.snap:
            self._draw_interactive_overlays()

    def _rebuild_overlays(self) -> None:
        """Clear and redraw interactive overlays (selection, step-by-step demo masks, paper ruler, ghost diff)."""
        for oi in getattr(self, "_overlay_items", []) or []:
            try:
                if oi.scene() is self._scene:
                    self._scene.removeItem(oi)
            except Exception:
                pass
        self._overlay_items = []
        if self.snap:
            self._draw_interactive_overlays()

    def _draw_interactive_overlays(self) -> None:
        sel_set = set(self.selected_names)
        if "__reference_image__" in sel_set and self._ref_scene_rect is not None:
            rr = self._ref_scene_rect
            rb = QGraphicsRectItem(rr.x() - 2, rr.y() - 2, rr.width() + 4, rr.height() + 4)
            rb.setPen(QPen(QColor("#2563eb"), 1.8, Qt.PenStyle.DashLine))
            rb.setBrush(QBrush(QColor(37, 99, 235, 14)))
            rb.setZValue(38)
            self._scene.addItem(rb)
            self._overlay_items.append(rb)
            tag = QGraphicsSimpleTextItem("参考原图（按 Delete / Backspace 删除）")
            tag.setBrush(QBrush(QColor("#1d4ed8")))
            tag.setFont(QtGui.QFont("Microsoft YaHei", 8, QtGui.QFont.Weight.DemiBold))
            tag.setPos(rr.x() + 4, max(4.0, rr.y() - 18))
            tag.setZValue(39)
            self._scene.addItem(tag)
            self._overlay_items.append(tag)
        for it in self.snap.get("items") or []:
            if it["name"] in sel_set:
                x0, y0, x1, y1 = it["bbox_pt"]
                r = QGraphicsRectItem(x0 - 3, y0 - 3, max(10, x1 - x0 + 6), max(10, y1 - y0 + 6))
                r.setPen(QPen(QColor("#2563eb"), 1.5))
                r.setBrush(QBrush(QColor(37, 99, 235, 16)))
                r.setZValue(40)
                self._scene.addItem(r)
                self._overlay_items.append(r)

        if self.arrow_src_name:
            src_it = next((i for i in (self.snap.get("items") or []) if i["name"] == self.arrow_src_name), None)
            if src_it:
                x0, y0, x1, y1 = src_it["bbox_pt"]
                r = QGraphicsRectItem(x0 - 4, y0 - 4, max(12, x1 - x0 + 8), max(12, y1 - y0 + 8))
                r.setPen(QPen(QColor("#15803d"), 1.8, Qt.PenStyle.DashLine))
                r.setBrush(QBrush(QColor(21, 128, 61, 20)))
                r.setZValue(42)
                self._scene.addItem(r)
                self._overlay_items.append(r)

        if self.show_conflict_boxes:
            for cf in self.snap.get("conflicts") or []:
                bb = cf.get("bbox_pt")
                if not bb:
                    continue
                r = QGraphicsRectItem(bb[0] - 2, bb[1] - 2, max(8, bb[2] - bb[0] + 4), max(8, bb[3] - bb[1] + 4))
                r.setPen(QPen(QColor("#d97706"), 1.4, Qt.PenStyle.DashLine))
                r.setBrush(QBrush(QColor(245, 158, 11, 20)))
                c_msg = str(cf.get("message") or "元素可能重叠")
                r.setToolTip(f"重叠提醒：{c_msg}（可拖动移开，或点击底部“重叠”按钮隐藏黄框）")
                r.setZValue(45)
                self._scene.addItem(r)
                self._overlay_items.append(r)

        # ChemDraw-style live red warning squares on hypervalent atoms (e.g. 5-valent carbon)
        for ve in self.snap.get("valence_errors") or []:
            vx, vy = float(ve["x"]), float(ve["y"])
            vr = QGraphicsRectItem(vx - 8, vy - 8, 16, 16)
            vr.setPen(QPen(QColor("#dc2626"), 1.8))
            vr.setBrush(QBrush(QColor(220, 38, 38, 42)))
            vr.setToolTip(str(ve.get("message") or "化合价异常"))
            vr.setZValue(55)
            self._scene.addItem(vr)
            self._overlay_items.append(vr)

        # Subtle lock badges, frame step badges, & real paper ruler overlay
        preview_step = int(getattr(self, "_preview_frame_step", 0) or 0)
        show_steps = bool(getattr(self, "_show_frame_steps", False))
        for it in self.snap.get("items") or []:
            bb = it.get("bbox_pt")
            if not bb or len(bb) != 4:
                continue
            if it.get("locked"):
                lr = QGraphicsRectItem(bb[0] - 3, bb[1] - 3, max(12, bb[2] - bb[0] + 6), max(12, bb[3] - bb[1] + 6))
                lr.setPen(QPen(QColor(37, 99, 235, 110), 1.2, Qt.PenStyle.DotLine))
                lr.setBrush(QBrush(Qt.BrushStyle.NoBrush))
                lr.setZValue(52)
                self._scene.addItem(lr)
                self._overlay_items.append(lr)
                lt = QGraphicsSimpleTextItem("🔒")
                lt.setFont(QtGui.QFont("Segoe UI Emoji", 8))
                lt.setPos(bb[2] - 12, max(2.0, bb[1] - 14.0))
                lt.setZValue(53)
                self._scene.addItem(lt)
                self._overlay_items.append(lt)
            if show_steps or preview_step > 0:
                fstep = it.get("frame_step")
                if fstep:
                    st_i = int(fstep)
                    if show_steps and (preview_step == 0 or st_i <= preview_step):
                        st_tag = QGraphicsSimpleTextItem(f"第{st_i}步")
                        st_tag.setBrush(QBrush(QColor("#0284c7" if (preview_step > 0 and st_i == preview_step) else "#1d4ed8")))
                        st_tag.setFont(QtGui.QFont("Microsoft YaHei", 8, QtGui.QFont.Weight.Bold))
                        st_tag.setPos(bb[0], max(2.0, bb[1] - 15.0))
                        st_tag.setZValue(56)
                        self._scene.addItem(st_tag)
                        self._overlay_items.append(st_tag)
                    if preview_step > 0 and st_i > preview_step:
                        mask = QGraphicsRectItem(bb[0] - 8, bb[1] - 6, max(16, bb[2] - bb[0] + 16), max(14, bb[3] - bb[1] + 12))
                        mask.setPen(QPen(Qt.PenStyle.NoPen))
                        mask.setBrush(QBrush(QColor(255, 255, 255, 250)))
                        mask.setZValue(54)
                        self._scene.addItem(mask)
                        self._overlay_items.append(mask)
                    elif preview_step > 0 and st_i == preview_step:
                        hl = QGraphicsRectItem(bb[0] - 4, bb[1] - 4, max(12, bb[2] - bb[0] + 8), max(12, bb[3] - bb[1] + 8))
                        hl.setPen(QPen(QColor("#0284c7"), 1.8))
                        hl.setBrush(QBrush(QColor(14, 165, 233, 24)))
                        hl.setZValue(53)
                        self._scene.addItem(hl)
                        self._overlay_items.append(hl)

        if getattr(self, "_show_paper_ruler", False):
            phys = self.snap.get("physical_facts") or {}
            tw = float(phys.get("target_width_pt") or 425.2)
            cb = self.snap.get("content_bbox_pt") or [20.0, 20.0, 320.0, 220.0]
            cx = 0.5 * (float(cb[0]) + float(cb[2]))
            rx0 = cx - 0.5 * tw
            ry0 = max(6.0, float(cb[1]) - 14.0)
            rh = max(120.0, (float(cb[3]) - float(cb[1])) + 28.0)
            pr = QGraphicsRectItem(rx0, ry0, tw, rh)
            pr.setPen(QPen(QColor(14, 116, 144, 170), 1.4, Qt.PenStyle.DashDotLine))
            pr.setBrush(QBrush(Qt.BrushStyle.NoBrush))
            pr.setZValue(51)
            self._scene.addItem(pr)
            self._overlay_items.append(pr)
            lbl_s = "16:9 投影宽 (25.4cm)" if tw > 560 else "A4 版心宽 (15.0cm)"
            min_pt = phys.get("min_print_font_pt", "?")
            ptxt = QGraphicsSimpleTextItem(f"真纸尺：{lbl_s} · 缩印最小字号 {min_pt} pt")
            ptxt.setBrush(QBrush(QColor("#0e7490")))
            ptxt.setFont(QtGui.QFont("Microsoft YaHei", 9, QtGui.QFont.Weight.Bold))
            ptxt.setPos(rx0 + 4, max(2.0, ry0 - 16.0))
            ptxt.setZValue(52)
            self._scene.addItem(ptxt)
            self._overlay_items.append(ptxt)

        # Optional ghost Visual Diff layer (when holding "按住对比改前")
        if getattr(self, "_show_ghost_diff", False):
            g_svg = ((self.snap.get("ai_diff") or {}).get("ghost_svg_text") or "").strip()
            if g_svg:
                try:
                    from PySide6.QtSvg import QSvgRenderer
                    from PySide6.QtSvgWidgets import QGraphicsSvgItem

                    g_ren = QSvgRenderer(g_svg.encode("utf-8"), self)
                    if g_ren.isValid():
                        g_item = QGraphicsSvgItem()
                        g_item.setSharedRenderer(g_ren)
                        g_item.setOpacity(0.32)
                        g_item.setZValue(54)
                        self._ghost_renderer_ref = g_ren
                        self._scene.addItem(g_item)
                        self._overlay_items.append(g_item)
                except Exception:
                    pass

        # Draw universal 8-way resize handles, free-rotation handle, and curved-arrow bend handle
        self._rot_handle_info = None
        self._scale_handles = []
        self._bend_handle_info = None
        if self.active_tool == "select" and self.selected_names:
            unlocked_sel = [
                x
                for x in (self.snap.get("items") or [])
                if x["name"] in sel_set and not x.get("locked")
            ]
            if unlocked_sel:
                ubx0 = min(float(x["bbox_pt"][0]) for x in unlocked_sel)
                uby0 = min(float(x["bbox_pt"][1]) for x in unlocked_sel)
                ubx1 = max(float(x["bbox_pt"][2]) for x in unlocked_sel)
                uby1 = max(float(x["bbox_pt"][3]) for x in unlocked_sel)
                # Ensure minimum box dimensions so thin lines/arrows have clear handle spacing
                if ubx1 - ubx0 < 12.0:
                    mid_x = 0.5 * (ubx0 + ubx1)
                    ubx0, ubx1 = mid_x - 6.0, mid_x + 6.0
                if uby1 - uby0 < 12.0:
                    mid_y = 0.5 * (uby0 + uby1)
                    uby0, uby1 = mid_y - 6.0, mid_y + 6.0
                scx = 0.5 * (ubx0 + ubx1)
                scy = 0.5 * (uby0 + uby1)
                pad = 3.5
                rx0, ry0, rx1, ry1 = ubx0 - pad, uby0 - pad, ubx1 + pad, uby1 + pad
                sel_names_u = [x["name"] for x in unlocked_sel]

                if len(unlocked_sel) > 1:
                    grp_box = QGraphicsRectItem(rx0, ry0, rx1 - rx0, ry1 - ry0)
                    grp_box.setPen(QPen(QColor("#2563eb"), 1.3, Qt.PenStyle.DashLine))
                    grp_box.setBrush(QBrush(Qt.BrushStyle.NoBrush))
                    grp_box.setZValue(64)
                    self._scene.addItem(grp_box)
                    self._overlay_items.append(grp_box)

                # 8 crisp resize handles (corners scale proportionally; Shift unlocks free stretch; edges stretch 1D)
                handle_specs = (
                    ("nw", rx0, ry0, "se", Qt.CursorShape.SizeFDiagCursor),
                    ("n", scx, ry0, "s", Qt.CursorShape.SizeVerCursor),
                    ("ne", rx1, ry0, "sw", Qt.CursorShape.SizeBDiagCursor),
                    ("e", rx1, scy, "w", Qt.CursorShape.SizeHorCursor),
                    ("se", rx1, ry1, "nw", Qt.CursorShape.SizeFDiagCursor),
                    ("s", scx, ry1, "n", Qt.CursorShape.SizeVerCursor),
                    ("sw", rx0, ry1, "ne", Qt.CursorShape.SizeBDiagCursor),
                    ("w", rx0, scy, "e", Qt.CursorShape.SizeHorCursor),
                )
                hs = 3.5
                for pos_k, hxx, hyy, anc_k, cur_sh in handle_specs:
                    sq = QGraphicsRectItem(hxx - hs, hyy - hs, hs * 2.0, hs * 2.0)
                    sq.setBrush(QBrush(QColor("#ffffff")))
                    sq.setPen(QPen(QColor("#2563eb"), 1.6))
                    sq.setZValue(68)
                    self._scene.addItem(sq)
                    self._overlay_items.append(sq)
                    self._scale_handles.append(
                        {
                            "pos": pos_k,
                            "anchor": anc_k,
                            "cursor": cur_sh,
                            "names": sel_names_u,
                            "bbox": (ubx0, uby0, ubx1, uby1),
                            "rect": QRectF(hxx - 7.5, hyy - 7.5, 15.0, 15.0),
                        }
                    )

                # Universal free-rotation knob above selection top center
                hx, hy = scx, ry0 - 16.0
                stem = self._scene.addLine(scx, ry0, hx, hy + 5.0, QPen(QColor("#2563eb"), 1.3))
                stem.setZValue(66)
                self._overlay_items.append(stem)
                knob = QGraphicsEllipseItem(hx - 5.2, hy - 5.2, 10.4, 10.4)
                knob.setBrush(QBrush(QColor("#ffffff")))
                knob.setPen(QPen(QColor("#2563eb"), 1.9))
                knob.setZValue(67)
                self._scene.addItem(knob)
                self._overlay_items.append(knob)
                self._rot_handle_info = {
                    "names": sel_names_u,
                    "name": sel_names_u[0],
                    "cx": scx,
                    "cy": scy,
                    "rect": QRectF(hx - 10.0, hy - 10.0, 20.0, 20.0),
                }

                # Curved-arrow interactive bend diamond handle at exact arc midpoint
                if len(unlocked_sel) == 1 and unlocked_sel[0].get("type") == "curved_arrow":
                    cprops = unlocked_sel[0].get("props") or {}
                    mid_p = cprops.get("arc_mid_pt")
                    t_p = cprops.get("tail_pt")
                    h_p = cprops.get("head_pt")
                    if mid_p and t_p and h_p and len(mid_p) == 2:
                        bmx, bmy = float(mid_p[0]), float(mid_p[1])
                        dia = QPolygonF(
                            [
                                QPointF(bmx, bmy - 5.5),
                                QPointF(bmx + 5.5, bmy),
                                QPointF(bmx, bmy + 5.5),
                                QPointF(bmx - 5.5, bmy),
                            ]
                        )
                        dm = QGraphicsPolygonItem(dia)
                        dm.setBrush(QBrush(QColor("#fef3c7")))
                        dm.setPen(QPen(QColor("#d97706"), 1.8))
                        dm.setZValue(69)
                        self._scene.addItem(dm)
                        self._overlay_items.append(dm)
                        self._bend_handle_info = {
                            "name": unlocked_sel[0]["name"],
                            "tail": (float(t_p[0]), float(t_p[1])),
                            "head": (float(h_p[0]), float(h_p[1])),
                            "mid": (bmx, bmy),
                            "rect": QRectF(bmx - 9.0, bmy - 9.0, 18.0, 18.0),
                        }

        # Draw Canvas Ghost Overlay Proposals (click to commit, right-click to dismiss)
        self._proposal_rects = []
        bl_cur = max(1.0, float(self.snap.get("bond_length_pt", 25.2)))
        off_x = float(self.snap.get("offset_x_pt", 0.0))
        off_y = float(self.snap.get("offset_y_pt", 0.0))
        for prop in self.snap.get("pending_proposals") or []:
            if prop.get("status", "pending") != "pending":
                continue
            anc = prop.get("anchor_bl") or [0.0, 0.0]
            px = float(anc[0]) * bl_cur + off_x
            py = float(anc[1]) * bl_cur + off_y
            ring = QGraphicsEllipseItem(px - 10.0, py - 10.0, 20.0, 20.0)
            ring.setPen(QPen(QColor("#15803d"), 2.0, Qt.PenStyle.DashLine))
            ring.setBrush(QBrush(QColor(34, 197, 94, 48)))
            ring.setZValue(74)
            self._scene.addItem(ring)
            self._overlay_items.append(ring)

            badge_s = f"{prop.get('badge', 'A')}: {prop.get('preview_label') or prop.get('title') or '候选方案'}  [✓ 点此确认]"
            txt_it = QGraphicsSimpleTextItem(badge_s)
            txt_it.setFont(QtGui.QFont("Microsoft YaHei", 9, QtGui.QFont.Weight.Bold))
            txt_it.setBrush(QBrush(QColor("#ffffff")))
            tbr = txt_it.boundingRect()
            bx = px + 14.0
            by = py - tbr.height() * 0.5 - 4.0
            pill_r = QRectF(bx - 7.0, by - 3.0, tbr.width() + 14.0, tbr.height() + 6.0)
            pill = QGraphicsRectItem(pill_r)
            pill.setPen(QPen(QColor("#166534"), 1.4))
            pill.setBrush(QBrush(QColor(21, 128, 61, 232)))
            pill.setZValue(75)
            self._scene.addItem(pill)
            self._overlay_items.append(pill)
            txt_it.setPos(bx, by)
            txt_it.setZValue(76)
            self._scene.addItem(txt_it)
            self._overlay_items.append(txt_it)
            self._proposal_rects.append((pill_r.united(QRectF(px - 12.0, py - 12.0, 24.0, 24.0)), prop))

        for n in self.snap.get("review_notes") or []:
            if n.get("status") != "open":
                continue
            bb = n.get("bbox_pt")
            strokes = n.get("strokes_pt") or []
            arr_pt = n.get("arrow_pt")
            if strokes:
                pen_s = QPen(QColor("#dc2626"), 2.4, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin)
                for st_pts in strokes:
                    if len(st_pts) < 2:
                        continue
                    path = QtGui.QPainterPath(QPointF(float(st_pts[0][0]), float(st_pts[0][1])))
                    for pt_xy in st_pts[1:]:
                        path.lineTo(QPointF(float(pt_xy[0]), float(pt_xy[1])))
                    pi = self._scene.addPath(path, pen_s)
                    pi.setZValue(61)
                    self._overlay_items.append(pi)
            elif isinstance(arr_pt, dict) and arr_pt.get("from") and arr_pt.get("to"):
                p1 = QPointF(float(arr_pt["from"][0]), float(arr_pt["from"][1]))
                p2 = QPointF(float(arr_pt["to"][0]), float(arr_pt["to"][1]))
                li = self._scene.addLine(p1.x(), p1.y(), p2.x(), p2.y(), QPen(QColor("#dc2626"), 2.4))
                li.setZValue(61)
                self._overlay_items.append(li)
            elif bb:
                r = QGraphicsRectItem(bb[0] - 4, bb[1] - 4, max(14, bb[2] - bb[0] + 8), max(14, bb[3] - bb[1] + 8))
                r.setPen(QPen(QColor("#dc2626"), 2.0, Qt.PenStyle.DashLine))
                r.setBrush(QBrush(QColor(220, 38, 38, 20)))
                r.setZValue(60)
                self._scene.addItem(r)
                self._overlay_items.append(r)

            if bb:
                tag = QGraphicsSimpleTextItem(f"红笔 #{str(n.get('id', '')).lstrip('n')}")
                tag.setBrush(QBrush(QColor("#dc2626")))
                tag.setFont(QtGui.QFont("Microsoft YaHei", 9, QtGui.QFont.Weight.Bold))
                tag.setPos(bb[0] - 2, max(2.0, bb[1] - 18.0))
                tag.setZValue(62)
                self._scene.addItem(tag)
                self._overlay_items.append(tag)

    def enqueue_ai_step(self, step_frame: Dict[str, Any]) -> None:
        # Cap queued frames to prevent memory/CPU backlog on massive multi-step AI scripts (keep newest frames)
        if len(self._ai_queue) >= 10:
            self._ai_queue = self._ai_queue[-4:]
        self._ai_queue.append(step_frame)
        if not self._ai_playing:
            self._advance_ai_queue()

    def skip_ai_playback(self) -> None:
        self._ai_queue.clear()
        self._ai_anim.stop()
        self._ai_dwell_timer.stop()
        self._ai_playing = False
        self._ai_cursor.setVisible(False)
        if self._ai_focus_rect is not None and self._ai_focus_rect.scene() is self._scene:
            self._scene.removeItem(self._ai_focus_rect)
            self._ai_focus_rect = None
        # Sync baseline after AI playback so AI's own edits are never misattributed to manual human edits
        self.state.sync_external_baseline()
        self.reload_from_state(fit=True)
        self.documentMutated.emit()
        self.aiQueueFinished.emit()

    def _advance_ai_queue(self) -> None:
        if not self._ai_queue:
            self._ai_playing = False
            self._ai_cursor.setVisible(False)
            if self._ai_focus_rect is not None and self._ai_focus_rect.scene() is self._scene:
                self._scene.removeItem(self._ai_focus_rect)
                self._ai_focus_rect = None
            self.state.sync_external_baseline()
            self.reload_from_state(fit=True)
            self.statusMessage.emit("AI 已绘制完成，你可以直接微调、改键或拿红笔圈改")
            self.documentMutated.emit()
            self.aiQueueFinished.emit()
            return

        self._ai_playing = True
        step = self._ai_queue.pop(0)
        self._current_ai_step = step
        self.aiStepStarted.emit(step)
        self._ensure_ai_items_in_scene()
        target_pt = QPointF(float(step["cursor_pt"][0]), float(step["cursor_pt"][1]))
        start_pt = self._ai_cursor.pos() if self._ai_cursor.isVisible() else QPointF(max(12.0, target_pt.x() - 90.0), max(12.0, target_pt.y() - 55.0))
        self._ai_cursor.set_label(step.get("label", "AI 正在绘制…"))
        self._ai_cursor.setVisible(True)
        self.statusMessage.emit(f"AI 实时绘制：{step.get('label', '')}（剩余 {len(self._ai_queue) + 1} 步）")
        self._ai_anim.stop()
        self._ai_anim.setDuration(int(step.get("anim_ms", 420)))
        self._ai_anim.setStartValue(start_pt)
        self._ai_anim.setEndValue(target_pt)
        self._ai_anim.start()

    def _on_ai_cursor_move(self, val: QPointF) -> None:
        self._ai_cursor.setPos(val)

    def _on_ai_cursor_landed(self) -> None:
        step = self._current_ai_step
        if not step:
            return
        pt = QPointF(float(step["cursor_pt"][0]), float(step["cursor_pt"][1]))
        self._render_svg_onto_scene(step["svg_text"], step["svg_w"], step["svg_h"], draw_overlays=False)
        self.fit_to_window()
        self._fitted_once = True
        self._ai_cursor.setPos(pt)
        self._ai_cursor.setVisible(True)
        self._ai_ripple.pulse_at(pt)
        if self._ai_focus_rect is not None and self._ai_focus_rect.scene() is self._scene:
            self._scene.removeItem(self._ai_focus_rect)
            self._ai_focus_rect = None
        fb = step.get("focus_bbox_pt")
        if fb and len(fb) == 4:
            self._ai_focus_rect = QGraphicsRectItem(fb[0] - 4, fb[1] - 4, max(12, fb[2] - fb[0] + 8), max(12, fb[3] - fb[1] + 8))
            self._ai_focus_rect.setPen(QPen(QColor("#2563eb"), 1.8, Qt.PenStyle.DashLine))
            self._ai_focus_rect.setBrush(QBrush(QColor(37, 99, 235, 16)))
            self._ai_focus_rect.setZValue(85)
            self._scene.addItem(self._ai_focus_rect)
        self._ai_dwell_timer.start(int(step.get("dwell_ms", 430)))

    def _hit_item(self, pt: QPointF) -> Optional[Dict[str, Any]]:
        hits: List[Tuple[float, Dict[str, Any]]] = []
        for it in self.snap.get("items") or []:
            x0, y0, x1, y1 = it["bbox_pt"]
            if (x0 - 5) <= pt.x() <= (x1 + 5) and (y0 - 5) <= pt.y() <= (y1 + 5):
                area = max(1.0, (x1 - x0) * (y1 - y0))
                prio = area + (1e6 if it["type"] == "box" else 0.0)
                hits.append((prio, it))
        if not hits:
            return None
        hits.sort(key=lambda pair: pair[0])
        return hits[0][1]

    def _hit_bond(self, pt: QPointF, max_dist: float = 8.5) -> Optional[Dict[str, Any]]:
        best: Optional[Tuple[float, Dict[str, Any]]] = None
        for bd in self.snap.get("bonds") or []:
            x1, y1, x2, y2 = bd["x1"], bd["y1"], bd["x2"], bd["y2"]
            dx, dy = x2 - x1, y2 - y1
            l2 = dx * dx + dy * dy
            if l2 < 1e-4:
                continue
            t = max(0.0, min(1.0, ((pt.x() - x1) * dx + (pt.y() - y1) * dy) / l2))
            d = math.hypot(pt.x() - (x1 + t * dx), pt.y() - (y1 + t * dy))
            if d <= max_dist and (best is None or d < best[0]):
                best = (d, bd)
        return best[1] if best else None

    def _hit_atom(self, pt: QPointF, max_dist: float = 9.5) -> Optional[Dict[str, Any]]:
        best: Optional[Tuple[float, Dict[str, Any]]] = None
        for at in self.snap.get("atoms") or []:
            d = math.hypot(pt.x() - at["x"], pt.y() - at["y"])
            if d <= max_dist and (best is None or d < best[0]):
                best = (d, at)
        return best[1] if best else None

    def _scene_to_bl(self, pt: QPointF) -> Tuple[float, float]:
        bl = max(1.0, float(self.snap.get("bond_length_pt", 25.2)))
        ox = float(self.snap.get("offset_x_pt", 0.0))
        oy = float(self.snap.get("offset_y_pt", 0.0))
        return ((pt.x() - ox) / bl, (pt.y() - oy) / bl)

    def wheelEvent(self, ev: QtGui.QWheelEvent) -> None:
        """ChemDraw/document-native wheel semantics:
        - Wheel alone: scroll vertically up/down (page browsing)
        - Shift + Wheel: scroll horizontally left/right
        - Ctrl + Wheel: smooth zoom centered under the mouse cursor
        """
        mods = ev.modifiers()
        dy = ev.angleDelta().y()
        dx = ev.angleDelta().x()
        if mods & Qt.KeyboardModifier.ControlModifier:
            if dy != 0:
                steps = dy / 120.0
                factor = 1.12 ** steps
                self.zoom_by(factor)
            ev.accept()
            return
        if mods & Qt.KeyboardModifier.ShiftModifier:
            delta = dy if dy != 0 else dx
            if delta != 0:
                hbar = self.horizontalScrollBar()
                step = max(24, int(round(abs(delta) / 120.0 * 96.0)))
                hbar.setValue(hbar.value() - step if delta > 0 else hbar.value() + step)
            ev.accept()
            return
        # Default: vertical scroll (plus horizontal if tilt-wheel / trackpad supplies dx)
        if dy != 0:
            vbar = self.verticalScrollBar()
            step = max(24, int(round(abs(dy) / 120.0 * 96.0)))
            vbar.setValue(vbar.value() - step if dy > 0 else vbar.value() + step)
        if dx != 0:
            hbar = self.horizontalScrollBar()
            step_x = max(24, int(round(abs(dx) / 120.0 * 96.0)))
            hbar.setValue(hbar.value() - step_x if dx > 0 else hbar.value() + step_x)
        ev.accept()

    def _preview_ring_polygon(self, ring_kind: str, *, bond: Optional[Dict[str, Any]] = None, atom: Optional[Dict[str, Any]] = None) -> Optional[QPolygonF]:
        """Compute exact translucent ring preview polygon before user clicks to fuse or attach."""
        n_sides = 5 if "pent" in ring_kind else 6
        bl = max(12.0, float((self.snap or {}).get("bond_length_pt", 25.2)))
        if bond is not None:
            ux, uy, vx, vy = float(bond["x1"]), float(bond["y1"]), float(bond["x2"]), float(bond["y2"])
            dx, dy = vx - ux, vy - uy
            L = math.hypot(dx, dy) or bl
            ex, ey = dx / L, dy / L
            apothem = L / (2.0 * math.tan(math.pi / n_sides))
            mx, my = 0.5 * (ux + vx), 0.5 * (uy + vy)
            mol_atoms = [a for a in (self.snap.get("atoms") or []) if a["mol"] == bond["mol"] and a["node_id"] not in (bond["u"], bond["v"])]
            def _min_d(nx: float, ny: float) -> float:
                cx_t, cy_t = mx + nx * apothem, my + ny * apothem
                return min((math.hypot(cx_t - float(a["x"]), cy_t - float(a["y"])) for a in mol_atoms), default=1e6)
            best_n = max(((-ey, ex), (ey, -ex)), key=lambda nm: _min_d(nm[0], nm[1]))
            cx, cy = mx + best_n[0] * apothem, my + best_n[1] * apothem
            rad = L / (2.0 * math.sin(math.pi / n_sides))
            ang_u = math.atan2(uy - cy, ux - cx)
            ang_v = math.atan2(vy - cy, vx - cx)
            diff_uv = (ang_v - ang_u + math.pi) % (2.0 * math.pi) - math.pi
            step_a = (2.0 * math.pi / n_sides) * (1.0 if diff_uv >= 0 else -1.0)
            pts = [QPointF(ux, uy), QPointF(vx, vy)]
            for k in range(1, n_sides - 1):
                ak = ang_v + step_a * k
                pts.append(QPointF(cx + rad * math.cos(ak), cy + rad * math.sin(ak)))
            return QPolygonF(pts)
        if atom is not None:
            ax, ay = float(atom["x"]), float(atom["y"])
            # Estimate outward direction away from neighbor bonds of this atom
            nb_pts = []
            for bd in self.snap.get("bonds") or []:
                if bd["mol"] != atom["mol"]:
                    continue
                if bd["u"] == atom["node_id"]:
                    nb_pts.append((float(bd["x2"]), float(bd["y2"])))
                elif bd["v"] == atom["node_id"]:
                    nb_pts.append((float(bd["x1"]), float(bd["y1"])))
            if nb_pts:
                sx = sum(p[0] - ax for p in nb_pts)
                sy = sum(p[1] - ay for p in nb_pts)
                ang_out = math.atan2(-sy, -sx) if math.hypot(sx, sy) > 1e-3 else math.radians(-30.0)
            else:
                ang_out = math.radians(-30.0)
            v0x, v0y = ax + bl * math.cos(ang_out), ay + bl * math.sin(ang_out)
            rad = bl / (2.0 * math.sin(math.pi / n_sides))
            cx, cy = v0x + rad * math.cos(ang_out), v0y + rad * math.sin(ang_out)
            ang_v0 = ang_out + math.pi
            pts = [QPointF(cx + rad * math.cos(ang_v0 + k * 2.0 * math.pi / n_sides), cy + rad * math.sin(ang_v0 + k * 2.0 * math.pi / n_sides)) for k in range(n_sides)]
            return QPolygonF(pts)
        return None

    def keyPressEvent(self, ev: QtGui.QKeyEvent) -> None:
        if self._inline_editor is not None:
            super().keyPressEvent(ev)
            return
        mods = ev.modifiers()
        # ChemDraw-style Ctrl+Right: pose-locked progressive reaction derivation
        if (mods & Qt.KeyboardModifier.ControlModifier) and ev.key() == Qt.Key.Key_Right:
            if self.selected_names:
                self.deriveStepRequested.emit()
                return
        if mods & (Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.AltModifier):
            super().keyPressEvent(ev)
            return
        k = ev.key()
        txt = ev.text()
        # ChemDraw-style hover hotkeys on atoms (zero modal dialog!)
        if self._hover_atom is not None:
            at = self._hover_atom
            if k in (Qt.Key.Key_Space, Qt.Key.Key_Return, Qt.Key.Key_Enter):
                self._open_inline_atom_editor(at)
                return
            atom_hotkeys = {
                "c": "C", "n": "N", "o": "O", "s": "S", "p": "P",
                "f": "F", "i": "I", "b": "B", "l": "Cl", "r": "Br",
                "m": "Me", "e": "Et", "a": "Ac", "t": "Ts", "h": "OH",
            }
            if txt and txt.lower() in atom_hotkeys:
                sym = atom_hotkeys[txt.lower()]
                snap = self.state.hotkey_atom(at["mol"], at["node_id"], sym)
                self.reload_from_state(snap)
                self.documentMutated.emit()
                self.statusMessage.emit(f"热键已将该原子设为 {sym}")
                return
        # Spacebar (when not hovering an individual atom): select whole hovered or last-active molecule
        if k == Qt.Key.Key_Space and self._hover_atom is None:
            cand_name: Optional[str] = None
            if self._hover_bond is not None:
                cand_name = str(self._hover_bond.get("mol") or "")
            if not cand_name:
                mols = [it for it in (self.snap.get("items") or []) if it.get("type") == "mol"]
                if mols:
                    cand_name = str(mols[-1]["name"])
            if cand_name:
                self.selected_names = [cand_name]
                self.selectionChanged.emit(list(self.selected_names))
                self._render_svg_onto_scene(self.snap["svg_text"], self.snap["svg_w"], self.snap["svg_h"])
                self.statusMessage.emit(f"空格已快速选中整分子：{cand_name}（按 Ctrl+→ 可直接向右派生反应产物）")
                return
        # ChemDraw-style hover hotkeys on chemical bonds (1/2/3/w/h/d/0/b)
        if self._hover_bond is not None:
            bd = self._hover_bond
            bond_hotkeys = {
                "1": "single", "2": "double", "3": "triple",
                "w": "wedge", "h": "hash", "d": "hash", "0": "wavy", "b": "bold",
            }
            if txt and txt.lower() in bond_hotkeys:
                st = bond_hotkeys[txt.lower()]
                snap = self.state.set_bond_style(bd["mol"], bd["u"], bd["v"], st)
                self.reload_from_state(snap)
                self.documentMutated.emit()
                self.statusMessage.emit(f"热键已切换化学键为 {st}")
                return
        if k in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace) and self.selected_names:
            self.deleteRequested.emit()
            return
        # Tool shortcuts when not hovering an atom/bond
        if txt and txt.lower() == "v":
            self.toolShortcutRequested.emit("select")
            return
        if txt and txt.lower() == "r":
            self.toolShortcutRequested.emit("redpen")
            return
        if txt and txt.lower() == "t":
            self.toolShortcutRequested.emit("text")
            return
        if txt and txt.lower() == "l":
            self.toolShortcutRequested.emit("lasso")
            return
        if k == Qt.Key.Key_Escape:
            self.toolShortcutRequested.emit("select")
            return
        super().keyPressEvent(ev)

    def mouseMoveEvent(self, ev: QtGui.QMouseEvent) -> None:
        if self._panning:
            delta = ev.position() - self._pan_start
            self._pan_start = ev.position()
            self.horizontalScrollBar().setValue(self.horizontalScrollBar().value() - int(delta.x()))
            self.verticalScrollBar().setValue(self.verticalScrollBar().value() - int(delta.y()))
            return
        pt = self.mapToScene(ev.position().toPoint())
        if self._scale_drag is not None:
            sd = self._scale_drag
            bx0, by0, bx1, by1 = sd["bbox"]
            w0 = max(6.0, bx1 - bx0)
            h0 = max(6.0, by1 - by0)
            pos_k = sd["pos"]
            sx, sy = 1.0, 1.0
            if "e" in pos_k:
                sx = (pt.x() - bx0) / w0
            elif "w" in pos_k:
                sx = (bx1 - pt.x()) / w0
            if "s" in pos_k:
                sy = (pt.y() - by0) / h0
            elif "n" in pos_k:
                sy = (by1 - pt.y()) / h0
            sx = max(0.15, min(8.0, sx))
            sy = max(0.15, min(8.0, sy))
            is_corner = len(pos_k) == 2
            free_stretch = bool(ev.modifiers() & Qt.KeyboardModifier.ShiftModifier)
            if is_corner and not free_stretch:
                uni = sx if abs(sx - 1.0) >= abs(sy - 1.0) else sy
                sx, sy = uni, uni
            sd["scale_x"] = round(sx, 3)
            sd["scale_y"] = round(sy, 3)
            # Compute live ghost rect anchored on opposite side/corner
            anc = sd["anchor"]
            ax = bx0 if "w" in anc else (bx1 if "e" in anc else 0.5 * (bx0 + bx1))
            ay = by0 if "n" in anc else (by1 if "s" in anc else 0.5 * (by0 + by1))
            nx0 = ax + (bx0 - ax) * sx
            nx1 = ax + (bx1 - ax) * sx
            ny0 = ay + (by0 - ay) * sy
            ny1 = ay + (by1 - ay) * sy
            sd["ghost"].setRect(QRectF(min(nx0, nx1), min(ny0, ny1), abs(nx1 - nx0), abs(ny1 - ny0)))
            tip_ex = "（按住 Shift 可自由拉宽拉高）" if is_corner else "（单向自由拉伸）"
            self.statusMessage.emit(f"缩放：宽 {int(round(sx * 100))}% · 高 {int(round(sy * 100))}% {tip_ex}")
            return
        if self._bend_drag is not None:
            bd = self._bend_drag
            tx, ty = bd["tail"]
            hx, hy = bd["head"]
            mx0, my0 = 0.5 * (tx + hx), 0.5 * (ty + hy)
            dx, dy = hx - tx, hy - ty
            chord = max(1.0, math.hypot(dx, dy))
            nx, ny = dy / chord, -dx / chord
            bend_pt = (pt.x() - mx0) * nx + (pt.y() - my0) * ny
            max_bend = 0.45 * chord
            bend_pt = max(-max_bend, min(max_bend, bend_pt))
            if abs(bend_pt) < 2.0:
                bend_pt = 2.0 if bend_pt >= 0 else -2.0
            bl_cur = max(1.0, float((self.snap or {}).get("bond_length_pt", 25.2)))
            bd["bend_bl"] = round(bend_pt / bl_cur, 3)
            # Preview quadratic Bezier passing through tail -> apex -> head
            ctrl_x = mx0 + 2.0 * bend_pt * nx
            ctrl_y = my0 + 2.0 * bend_pt * ny
            pp = QtGui.QPainterPath(QPointF(tx, ty))
            pp.quadTo(QPointF(ctrl_x, ctrl_y), QPointF(hx, hy))
            bd["path_item"].setPath(pp)
            self.statusMessage.emit(f"调节弯箭头弧度：{bd['bend_bl']:+.2f} 键长（松手生效）")
            return
        if self._rot_drag is not None:
            rd = self._rot_drag
            cur_ang = math.degrees(math.atan2(pt.y() - rd["cy"], pt.x() - rd["cx"]))
            delta_deg = cur_ang - rd["start_ang"]
            if ev.modifiers() & Qt.KeyboardModifier.ShiftModifier:
                delta_deg = round(delta_deg / 15.0) * 15.0
            rd["delta_deg"] = delta_deg
            rd["line"].setLine(rd["cx"], rd["cy"], pt.x(), pt.y())
            lbl_n = rd["name"] if len(rd.get("names") or []) <= 1 else f"{len(rd['names'])} 个元素"
            self.statusMessage.emit(f"自由旋转 {lbl_n}：{delta_deg:+.1f}°（按住 Shift 15° 吸附，松手生效）")
            return
        if self._lasso_state is not None:
            ls = self._lasso_state
            ls["pts"].append(pt)
            p = QtGui.QPainterPath(ls["pts"][0])
            for q in ls["pts"][1:]:
                p.lineTo(q)
            ls["item"].setPath(p)
            return
        if self._chain_drag is not None:
            cd = self._chain_drag
            x0, y0 = cd["start"].x(), cd["start"].y()
            bl = max(12.0, float((self.snap or {}).get("bond_length_pt", 25.2)))
            dist = math.hypot(pt.x() - x0, pt.y() - y0)
            n_c = max(2, min(30, int(round(dist / (bl * 0.86))) + 1))
            ang_deg = math.degrees(math.atan2(pt.y() - y0, pt.x() - x0))
            cd["length"] = n_c
            cd["angle_deg"] = ang_deg
            cd["line"].setLine(x0, y0, pt.x(), pt.y())
            cd["badge"].setText(f"C{n_c}")
            cd["badge"].setPos(pt.x() + 8.0, pt.y() - 16.0)
            self.statusMessage.emit(f"连续碳链：C{n_c}（松手生成 120° 标准锯齿链）")
            return
        if self._drag_state is not None:
            dx = pt.x() - self._drag_state["start"].x()
            dy = pt.y() - self._drag_state["start"].y()
            # Clear previous magenta smart guides and snap to peer centers/edges within 5 pt
            for gl in self._guide_lines:
                if gl.scene() is self._scene:
                    self._scene.removeItem(gl)
            self._guide_lines.clear()
            drag_names = set(self._drag_state.get("names") or [])
            all_items = self.snap.get("items") or []
            drag_bbs = [it["bbox_pt"] for it in all_items if it["name"] in drag_names]
            if drag_bbs:
                bx0 = min(b[0] for b in drag_bbs) + dx
                by0 = min(b[1] for b in drag_bbs) + dy
                bx1 = max(b[2] for b in drag_bbs) + dx
                by1 = max(b[3] for b in drag_bbs) + dy
                bcx, bcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
                snap_dx, snap_dy = 0.0, 0.0
                guide_pen = QPen(QColor("#db2777"), 1.2, Qt.PenStyle.DashLine)
                snap_tol = 5.5
                for peer in all_items:
                    if peer["name"] in drag_names:
                        continue
                    pb = peer["bbox_pt"]
                    pcx, pcy = 0.5 * (pb[0] + pb[2]), 0.5 * (pb[1] + pb[3])
                    # ChemDraw-class 6-line magnetic snap: top/center_y/bottom + left/center_x/right
                    if snap_dy == 0.0:
                        for my_y, peer_y in ((bcy, pcy), (by0, pb[1]), (by1, pb[3]), (by0, pb[3]), (by1, pb[1])):
                            if abs(my_y - peer_y) <= snap_tol:
                                snap_dy = peer_y - my_y
                                gl = self._scene.addLine(min(bx0, pb[0]) - 24, peer_y, max(bx1, pb[2]) + 24, peer_y, guide_pen)
                                gl.setZValue(85)
                                self._guide_lines.append(gl)
                                break
                    if snap_dx == 0.0:
                        for my_x, peer_x in ((bcx, pcx), (bx0, pb[0]), (bx1, pb[2]), (bx0, pb[2]), (bx1, pb[0])):
                            if abs(my_x - peer_x) <= snap_tol:
                                snap_dx = peer_x - my_x
                                gl = self._scene.addLine(peer_x, min(by0, pb[1]) - 24, peer_x, max(by1, pb[3]) + 24, guide_pen)
                                gl.setZValue(85)
                                self._guide_lines.append(gl)
                                break
                dx += snap_dx
                dy += snap_dy
                self._drag_state["snapped_delta"] = (dx, dy)
            for g in self._drag_state["ghosts"]:
                g.setPos(dx, dy)
            return
        if self._marquee_state is not None:
            s0 = self._marquee_state["start"]
            self._marquee_state["rect"].setRect(QRectF(min(s0.x(), pt.x()), min(s0.y(), pt.y()), abs(pt.x() - s0.x()), abs(pt.y() - s0.y())))
            return
        if self._bond_drag is not None:
            bdg = self._bond_drag
            x0, y0 = bdg["x0"], bdg["y0"]
            dist = math.hypot(pt.x() - x0, pt.y() - y0)
            snap_ring = bdg["snap_ring"]
            snap_ring.setVisible(False)
            bdg["snap_atom"] = None
            if dist >= 6.0:
                # Check magnetic snap to another existing atom in same molecule for ring closure
                target_at = self._hit_atom(pt, max_dist=11.0)
                if target_at and target_at["mol"] == bdg["mol"] and target_at["node_id"] != bdg["u"]:
                    x1, y1 = float(target_at["x"]), float(target_at["y"])
                    bdg["snap_atom"] = target_at
                    bdg["angle_deg"] = None
                    snap_ring.setRect(x1 - 7.5, y1 - 7.5, 15, 15)
                    snap_ring.setVisible(True)
                    bdg["line"].setPen(QPen(QColor("#15803d"), 2.4))
                else:
                    raw_deg = math.degrees(math.atan2(pt.y() - y0, pt.x() - x0))
                    snapped_deg = round(raw_deg / 15.0) * 15.0
                    bdg["angle_deg"] = snapped_deg
                    bl = max(12.0, float((self.snap or {}).get("bond_length_pt", 25.2)))
                    x1 = x0 + bl * math.cos(math.radians(snapped_deg))
                    y1 = y0 + bl * math.sin(math.radians(snapped_deg))
                    bdg["line"].setPen(QPen(QColor("#2563eb"), 2.2, Qt.PenStyle.DashLine))
                bdg["line"].setLine(x0, y0, x1, y1)
                bdg["line"].setVisible(True)
            else:
                bdg["line"].setVisible(False)
                bdg["angle_deg"] = None
            return
        if self._red_draft is not None:
            s0 = self._red_draft["start"]
            self._red_draft["rect"].setRect(QRectF(min(s0.x(), pt.x()), min(s0.y(), pt.y()), abs(pt.x() - s0.x()), abs(pt.y() - s0.y())))
            return

        self._clear_hover()
        self._hover_atom = self._hit_atom(pt, max_dist=8.0)
        self._hover_bond = None if self._hover_atom is not None else self._hit_bond(pt, max_dist=8.0)

        if self.active_tool == "select":
            # Dynamic resize / rotate / bend cursor feedback over interactive handles
            hovered_cur: Optional[Qt.CursorShape] = None
            if self._bend_handle_info is not None and self._bend_handle_info["rect"].contains(pt):
                hovered_cur = Qt.CursorShape.OpenHandCursor
            elif self._rot_handle_info is not None and self._rot_handle_info["rect"].contains(pt):
                hovered_cur = Qt.CursorShape.OpenHandCursor
            else:
                for sh in self._scale_handles:
                    if sh["rect"].contains(pt):
                        hovered_cur = sh["cursor"]
                        break
            if hovered_cur is not None:
                self.setCursor(hovered_cur)
            else:
                self.setCursor(Qt.CursorShape.ArrowCursor)
            if self._hover_atom is not None:
                at = self._hover_atom
                el = QGraphicsEllipseItem(at["x"] - 5.5, at["y"] - 5.5, 11, 11)
                el.setPen(QPen(QColor(37, 99, 235, 150), 1.4))
                el.setBrush(QBrush(QColor(59, 130, 246, 40)))
                el.setZValue(70)
                self._scene.addItem(el)
                self._hover_items.append(el)
            elif self._hover_bond is not None:
                bd = self._hover_bond
                ln = QGraphicsLineItem(bd["x1"], bd["y1"], bd["x2"], bd["y2"])
                ln.setPen(QPen(QColor(37, 99, 235, 95), 4.0, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
                ln.setZValue(70)
                self._scene.addItem(ln)
                self._hover_items.append(ln)
        elif self.active_tool.startswith("bond_"):
            if self._hover_atom is not None:
                at = self._hover_atom
                el = QGraphicsEllipseItem(at["x"] - 6, at["y"] - 6, 12, 12)
                el.setPen(QPen(QColor("#0284c7"), 1.8))
                el.setBrush(QBrush(QColor(14, 165, 233, 75)))
                el.setZValue(70)
                self._scene.addItem(el)
                self._hover_items.append(el)
            elif self._hover_bond is not None:
                bd = self._hover_bond
                ln = QGraphicsLineItem(bd["x1"], bd["y1"], bd["x2"], bd["y2"])
                ln.setPen(QPen(QColor(29, 78, 216, 175), 5.0, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
                ln.setZValue(70)
                self._scene.addItem(ln)
                self._hover_items.append(ln)
        elif self.active_tool == "stamp" and self.pending_template and self.pending_template.get("ring_kind"):
            rk = str(self.pending_template["ring_kind"])
            bd = self._hit_bond(pt, max_dist=8.5)
            if bd:
                ln = QGraphicsLineItem(bd["x1"], bd["y1"], bd["x2"], bd["y2"])
                ln.setPen(QPen(QColor(14, 165, 233, 195), 5.0, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
                ln.setZValue(70)
                self._scene.addItem(ln)
                self._hover_items.append(ln)
                poly = self._preview_ring_polygon(rk, bond=bd)
                if poly is not None:
                    pg = QGraphicsPolygonItem(poly)
                    pg.setPen(QPen(QColor("#0284c7"), 1.8, Qt.PenStyle.DashLine))
                    pg.setBrush(QBrush(QColor(14, 165, 233, 28)))
                    pg.setZValue(69)
                    self._scene.addItem(pg)
                    self._hover_items.append(pg)
            else:
                at = self._hit_atom(pt, max_dist=8.5)
                if at:
                    el = QGraphicsEllipseItem(at["x"] - 6.5, at["y"] - 6.5, 13, 13)
                    el.setPen(QPen(QColor("#0284c7"), 1.8))
                    el.setBrush(QBrush(QColor(14, 165, 233, 75)))
                    el.setZValue(70)
                    self._scene.addItem(el)
                    self._hover_items.append(el)
                    poly = self._preview_ring_polygon(rk, atom=at)
                    if poly is not None:
                        pg = QGraphicsPolygonItem(poly)
                        pg.setPen(QPen(QColor("#0284c7"), 1.8, Qt.PenStyle.DashLine))
                        pg.setBrush(QBrush(QColor(14, 165, 233, 28)))
                        pg.setZValue(69)
                        self._scene.addItem(pg)
                        self._hover_items.append(pg)
        elif self.active_tool in ("atom", "atom_stamp", "halo"):
            if self._hover_atom is not None:
                at = self._hover_atom
                el = QGraphicsEllipseItem(at["x"] - 6, at["y"] - 6, 12, 12)
                el.setPen(QPen(QColor("#1d4ed8"), 1.8))
                el.setBrush(QBrush(QColor(59, 130, 246, 70)))
                el.setZValue(70)
                self._scene.addItem(el)
                self._hover_items.append(el)
        super().mouseMoveEvent(ev)

    def mousePressEvent(self, ev: QtGui.QMouseEvent) -> None:
        self._close_inline_editor()
        self.setFocus()
        if self._ai_playing:
            self.skip_ai_playback()
        # Human pointer takeover: immediately yield any active AI session cleanly
        try:
            from .copresence import get_copresence_state, interrupt_ai_by_human

            if get_copresence_state(home=self.state.home).get("status") == "working":
                interrupt_ai_by_human("human_mouse_takeover", doc_path=self.state.doc_path, home=self.state.home)
                self.statusMessage.emit("已接管画布：AI 后台微调已自动暂停让权")
        except Exception:
            pass
        if ev.button() == Qt.MouseButton.MiddleButton:
            self._panning = True
            self._pan_start = ev.position()
            self.setCursor(Qt.CursorShape.ClosedHandCursor)
            return
        pt = self.mapToScene(ev.position().toPoint())
        # Check click on any pending Ghost Overlay Proposal badge (Left=Accept, Right=Dismiss)
        for prect, prop in self._proposal_rects:
            if prect.contains(pt):
                if ev.button() == Qt.MouseButton.LeftButton:
                    res = self.state.core_gesture({"op": "accept_proposal", "proposal_id": prop["id"]})
                    if res.get("ok"):
                        self.reload_from_state(res.get("snapshot"))
                        self.documentMutated.emit()
                        self.proposalAccepted.emit(dict(prop))
                        self.statusMessage.emit(f"✓ 已确认落墨：{prop.get('title')}")
                elif ev.button() == Qt.MouseButton.RightButton:
                    res = self.state.core_gesture({"op": "reject_proposal", "proposal_id": prop["id"]})
                    if res.get("ok"):
                        self.reload_from_state(res.get("snapshot"))
                        self.statusMessage.emit(f"已忽略候选预演：{prop.get('title')}")
                return
        if ev.button() != Qt.MouseButton.LeftButton:
            return
        # Interactive curved-arrow bend handle, 8-way resize handles, & universal rotation handle (in select mode)
        if self.active_tool == "select":
            if self._bend_handle_info is not None and self._bend_handle_info["rect"].contains(pt):
                bh = self._bend_handle_info
                pp = QtGui.QPainterPath(QPointF(bh["tail"][0], bh["tail"][1]))
                pp.lineTo(QPointF(bh["head"][0], bh["head"][1]))
                pi = self._scene.addPath(pp, QPen(QColor("#d97706"), 2.0, Qt.PenStyle.DashLine))
                pi.setZValue(84)
                self._bend_drag = {
                    "name": bh["name"],
                    "tail": bh["tail"],
                    "head": bh["head"],
                    "bend_bl": None,
                    "path_item": pi,
                }
                return
            for sh in self._scale_handles:
                if sh["rect"].contains(pt):
                    bx0, by0, bx1, by1 = sh["bbox"]
                    gh = QGraphicsRectItem(bx0, by0, bx1 - bx0, by1 - by0)
                    gh.setPen(QPen(QColor("#2563eb"), 1.6, Qt.PenStyle.DashLine))
                    gh.setBrush(QBrush(QColor(37, 99, 235, 20)))
                    gh.setZValue(84)
                    self._scene.addItem(gh)
                    self._scale_drag = {
                        "pos": sh["pos"],
                        "anchor": sh["anchor"],
                        "names": list(sh["names"]),
                        "bbox": sh["bbox"],
                        "scale_x": 1.0,
                        "scale_y": 1.0,
                        "ghost": gh,
                    }
                    return
            if self._rot_handle_info is not None and self._rot_handle_info["rect"].contains(pt):
                rh = self._rot_handle_info
                ln = self._scene.addLine(rh["cx"], rh["cy"], pt.x(), pt.y(), QPen(QColor("#2563eb"), 1.5, Qt.PenStyle.DashLine))
                ln.setZValue(82)
                self._rot_drag = {
                    "names": list(rh.get("names") or [rh["name"]]),
                    "name": rh["name"],
                    "cx": rh["cx"],
                    "cy": rh["cy"],
                    "start_ang": math.degrees(math.atan2(pt.y() - rh["cy"], pt.x() - rh["cx"])),
                    "delta_deg": 0.0,
                    "line": ln,
                }
                return
        if self.active_tool == "lasso":
            path_it = self._scene.addPath(
                QtGui.QPainterPath(pt),
                QPen(QColor("#2563eb"), 1.6, Qt.PenStyle.DashLine),
                QBrush(QColor(37, 99, 235, 22)),
            )
            path_it.setZValue(82)
            self._lasso_state = {"pts": [pt], "item": path_it}
            return
        if self.active_tool == "chain":
            at = self._hit_atom(pt, max_dist=9.0)
            st_pt = QPointF(float(at["x"]), float(at["y"])) if at else pt
            ln = self._scene.addLine(st_pt.x(), st_pt.y(), st_pt.x(), st_pt.y(), QPen(QColor("#2563eb"), 2.0, Qt.PenStyle.DashLine))
            ln.setZValue(82)
            bdg = QGraphicsSimpleTextItem("C2")
            bdg.setBrush(QBrush(QColor("#1d4ed8")))
            bdg.setFont(QtGui.QFont("Arial", 10, QtGui.QFont.Weight.Bold))
            bdg.setPos(st_pt.x() + 8.0, st_pt.y() - 16.0)
            bdg.setZValue(83)
            self._scene.addItem(bdg)
            self._chain_drag = {"start": st_pt, "atom": at, "line": ln, "badge": bdg, "length": 2, "angle_deg": 0.0}
            return

        if self.active_tool == "redpen":
            hit = self._hit_item(pt)
            rect = QGraphicsRectItem(pt.x(), pt.y(), 1, 1)
            rect.setPen(QPen(QColor("#dc2626"), 2.0, Qt.PenStyle.DashLine))
            rect.setBrush(QBrush(QColor(220, 38, 38, 30)))
            rect.setZValue(80)
            self._scene.addItem(rect)
            self._red_draft = {"start": pt, "rect": rect, "hit": hit}
            return

        if self.active_tool == "stamp" and self.pending_template:
            tpl = self.pending_template
            rk = tpl.get("ring_kind")
            if rk:
                bd = self._hit_bond(pt, max_dist=8.5)
                if bd:
                    try:
                        snap = self.state.fuse_or_attach_ring(bd["mol"], str(rk), bond_uv=(bd["u"], bd["v"]))
                        self.reload_from_state(snap)
                        self.documentMutated.emit()
                        self.statusMessage.emit(f"已在该化学键外侧并入「{tpl['title']}」")
                    except Exception as exc:
                        QMessageBox.warning(self, "并环失败", str(exc))
                    return
                at = self._hit_atom(pt, max_dist=8.5)
                if at:
                    try:
                        snap = self.state.fuse_or_attach_ring(at["mol"], str(rk), node_id=at["node_id"])
                        self.reload_from_state(snap)
                        self.documentMutated.emit()
                        self.statusMessage.emit(f"已从该原子接上「{tpl['title']}」")
                    except Exception as exc:
                        QMessageBox.warning(self, "接环失败", str(exc))
                    return
            bx, by = self._scene_to_bl(pt)
            try:
                snap = self.state.stamp_template(
                    tpl["kind"],
                    tpl["spec"],
                    (bx, by),
                    conformer=tpl.get("conformer"),
                    protect=tpl.get("protect"),
                    c1=tpl.get("c1"),
                    title=tpl.get("title"),
                )
                self.reload_from_state(snap)
                self.documentMutated.emit()
                self.statusMessage.emit(f"已放置「{tpl['title']}」")
            except Exception as exc:
                QMessageBox.warning(self, "放置失败", str(exc))
            return

        if self.active_tool.startswith("bond_"):
            style = self.active_tool.split("_", 1)[1]
            at = self._hit_atom(pt, max_dist=8.0)
            if at:
                # Start interactive drag-to-grow / drag-to-snap-close bond
                ln = QGraphicsLineItem(at["x"], at["y"], at["x"], at["y"])
                ln.setPen(QPen(QColor("#2563eb"), 2.2, Qt.PenStyle.DashLine))
                ln.setZValue(85)
                ln.setVisible(False)
                self._scene.addItem(ln)
                sr = QGraphicsEllipseItem(-7, -7, 14, 14)
                sr.setPen(QPen(QColor("#15803d"), 2.2))
                sr.setBrush(QBrush(QColor(21, 128, 61, 45)))
                sr.setZValue(86)
                sr.setVisible(False)
                self._scene.addItem(sr)
                self._bond_drag = {
                    "mol": at["mol"],
                    "u": at["node_id"],
                    "x0": float(at["x"]),
                    "y0": float(at["y"]),
                    "style": style,
                    "line": ln,
                    "snap_ring": sr,
                    "snap_atom": None,
                    "angle_deg": None,
                }
                return
            bd = self._hit_bond(pt)
            if bd:
                snap = self.state.set_bond_style(bd["mol"], bd["u"], bd["v"], style)
                self.reload_from_state(snap)
                self.documentMutated.emit()
                self.statusMessage.emit(f"已切换该化学键为 {style}")
            return

        if self.active_tool in ("atom", "atom_stamp", "halo"):
            at = self._hit_atom(pt)
            if at:
                if self.active_tool == "halo":
                    snap = self.state.edit_atom(at["mol"], at["node_id"], halo=True)
                    self.reload_from_state(snap)
                    self.documentMutated.emit()
                    self.statusMessage.emit(f"已高亮标记位点 {at['site']}")
                elif self.active_tool == "atom_stamp" and self.pending_template:
                    tpl = self.pending_template
                    if tpl.get("badge"):
                        snap = self.state.edit_atom(at["mol"], at["node_id"], badge=str(tpl["badge"]))
                    elif tpl.get("hotkey"):
                        snap = self.state.hotkey_atom(at["mol"], at["node_id"], str(tpl["hotkey"]))
                    else:
                        snap = self.state.edit_atom(at["mol"], at["node_id"], label=str(tpl.get("label", "")))
                    self.reload_from_state(snap)
                    self.documentMutated.emit()
                    self.statusMessage.emit(f"已将位点 {at['site']} 设为 {tpl.get('title', '')}")
                else:
                    dlg = AtomEditDialog(at["site"], at["label"], self)
                    if dlg.exec() == QDialog.DialogCode.Accepted:
                        snap = self.state.edit_atom(at["mol"], at["node_id"], label=dlg.ed_lbl.text(), badge=dlg.selected_badge)
                        self.reload_from_state(snap)
                        self.documentMutated.emit()
                        self.statusMessage.emit(f"已更新位点 {at['site']}")
            return

        if self.active_tool.startswith("arrow_") or self.active_tool == "arc_link":
            hit = self._hit_item(pt)
            if not hit:
                return
            if self.arrow_src_name is None:
                self.arrow_src_name = hit["name"]
                self._render_svg_onto_scene(self.snap["svg_text"], self.snap["svg_w"], self.snap["svg_h"])
                self.statusMessage.emit(f"已选起点「{hit['label']}」，请再点击终点")
                return
            if hit["name"] == self.arrow_src_name:
                return
            src_n, dst_n = self.arrow_src_name, hit["name"]
            self.arrow_src_name = None
            if self.active_tool == "arc_link":
                snap = self.state.add_noe_link(src_n, dst_n, kind="noe")
            else:
                akind = self.active_tool.split("_", 1)[1]
                cap_sz = float(self.snap.get("caption_size_pt", 11.5))
                dlg = TextEditDialog(
                    "输入反应条件（可留空直接回车）",
                    "",
                    cap_sz,
                    self,
                    is_arrow=True,
                    arrow_kind=akind,
                    show_arrow_kind=False,
                    quick_sizes=self._quick_sizes_for_preset(),
                )
                above_v, below_v = "", ""
                if dlg.exec() == QDialog.DialogCode.Accepted:
                    above_v = dlg.ed_main.text().strip()
                    below_v = dlg.ed_below.text().strip() if dlg.ed_below else ""
                else:
                    return
                snap = self.state.connect_arrow(src_n, dst_n, kind=akind, above=above_v, below=below_v)
            self.reload_from_state(snap)
            self.documentMutated.emit()
            self.statusMessage.emit("已连接反应箭头")
            return

        if self.active_tool == "text":
            cap_sz = float(self.snap.get("caption_size_pt", 11.5))
            dlg = TextEditDialog(
                "添加文字 / 条件标注",
                "",
                cap_sz,
                self,
                quick_sizes=self._quick_sizes_for_preset(),
            )
            if dlg.exec() == QDialog.DialogCode.Accepted and dlg.ed_main.text().strip():
                bx, by = self._scene_to_bl(pt)
                snap = self.state.stamp_template("text", dlg.ed_main.text().strip(), (bx, by))
                self.reload_from_state(snap)
                self.documentMutated.emit()
            return

        if self.active_tool == "dim":
            hit = self._hit_item(pt)
            if hit:
                self.state.edit(hit["name"], dim=True)
                self.reload_from_state()
                self.documentMutated.emit()
                self.statusMessage.emit("已标为失败置灰")
            return

        if self.active_tool == "eraser":
            hit = self._hit_item(pt)
            if hit:
                self.state.edit(hit["name"], remove=True)
                self.selected_names = [n for n in self.selected_names if n != hit["name"]]
                self.reload_from_state()
                self.documentMutated.emit()
                self.statusMessage.emit("已删除所选元素")
                return
            if self._ref_scene_rect is not None and self._ref_scene_rect.contains(pt):
                self.state.clear_reference_image()
                self.selected_names = [n for n in self.selected_names if n != "__reference_image__"]
                self.reload_from_state()
                self.documentMutated.emit()
                self.statusMessage.emit("已删除参考原图")
            return

        hit = self._hit_item(pt)
        if hit is None:
            # Start ChemDraw-style marquee selection box on blank paper
            if not (ev.modifiers() & Qt.KeyboardModifier.ShiftModifier):
                self.selected_names.clear()
                self.selectionChanged.emit([])
                self._render_svg_onto_scene(self.snap["svg_text"], self.snap["svg_w"], self.snap["svg_h"])
            mr = QGraphicsRectItem(pt.x(), pt.y(), 1, 1)
            mr.setPen(QPen(QColor("#2563eb"), 1.3, Qt.PenStyle.DashLine))
            mr.setBrush(QBrush(QColor(37, 99, 235, 22)))
            mr.setZValue(82)
            self._scene.addItem(mr)
            self._marquee_state = {"start": pt, "rect": mr}
            return

        if ev.modifiers() & Qt.KeyboardModifier.ShiftModifier:
            if hit["name"] in self.selected_names:
                self.selected_names.remove(hit["name"])
            else:
                self.selected_names.append(hit["name"])
        elif hit["name"] not in self.selected_names:
            self.selected_names = [hit["name"]]
        self.selectionChanged.emit(list(self.selected_names))
        self._render_svg_onto_scene(self.snap["svg_text"], self.snap["svg_w"], self.snap["svg_h"])

        ghosts: List[QGraphicsRectItem] = []
        sel_set = set(self.selected_names)
        if "__reference_image__" in sel_set and self._ref_scene_rect is not None:
            rr = self._ref_scene_rect
            rb = QGraphicsRectItem(rr.x() - 2, rr.y() - 2, rr.width() + 4, rr.height() + 4)
            rb.setPen(QPen(QColor("#2563eb"), 1.8, Qt.PenStyle.DashLine))
            rb.setBrush(QBrush(QColor(37, 99, 235, 14)))
            rb.setZValue(38)
            self._scene.addItem(rb)
            self._overlay_items.append(rb)
            tag = QGraphicsSimpleTextItem("参考原图（按 Delete / Backspace 删除）")
            tag.setBrush(QBrush(QColor("#1d4ed8")))
            tag.setFont(QtGui.QFont("Microsoft YaHei", 8, QtGui.QFont.Weight.DemiBold))
            tag.setPos(rr.x() + 4, max(4.0, rr.y() - 18))
            tag.setZValue(39)
            self._scene.addItem(tag)
            self._overlay_items.append(tag)
        for it in self.snap.get("items") or []:
            if it["name"] in sel_set:
                x0, y0, x1, y1 = it["bbox_pt"]
                g = QGraphicsRectItem(x0, y0, max(10, x1 - x0), max(10, y1 - y0))
                g.setPen(QPen(QColor("#2563eb"), 1.6, Qt.PenStyle.DashLine))
                g.setBrush(QBrush(QColor(37, 99, 235, 24)))
                g.setZValue(85)
                self._scene.addItem(g)
                ghosts.append(g)
        self._drag_state = {"names": list(self.selected_names), "start": pt, "ghosts": ghosts}

    def mouseReleaseEvent(self, ev: QtGui.QMouseEvent) -> None:
        if self._panning:
            self._panning = False
            self.set_tool(self.active_tool, self.pending_template)
            return
        pt = self.mapToScene(ev.position().toPoint())
        if self._bond_drag is not None:
            bdg = self._bond_drag
            self._bond_drag = None
            for gi in (bdg["line"], bdg["snap_ring"]):
                if gi.scene() is self._scene:
                    self._scene.removeItem(gi)
            if bdg.get("snap_atom") is not None:
                snap = self.state.connect_bond_between_atoms(
                    bdg["mol"], bdg["u"], bdg["snap_atom"]["node_id"], bdg["style"]
                )
                self.reload_from_state(snap)
                self.documentMutated.emit()
                self.statusMessage.emit("已吸合并连键闭环")
            else:
                snap = self.state.grow_bond_from_atom(
                    bdg["mol"], bdg["u"], bdg["style"], angle_deg=bdg.get("angle_deg")
                )
                self.reload_from_state(snap)
                self.documentMutated.emit()
                self.statusMessage.emit(f"已长出一条 {bdg['style']} 化学键")
            return
        if self._marquee_state is not None:
            ms = self._marquee_state
            self._marquee_state = None
            mr = ms["rect"]
            rect = mr.rect()
            if mr.scene() is self._scene:
                self._scene.removeItem(mr)
            if rect.width() >= 6 and rect.height() >= 6:
                picked: List[str] = []
                for it in self.snap.get("items") or []:
                    x0, y0, x1, y1 = it["bbox_pt"]
                    if rect.intersects(QRectF(x0, y0, max(2, x1 - x0), max(2, y1 - y0))):
                        picked.append(it["name"])
                if not picked and self._ref_scene_rect is not None and rect.intersects(self._ref_scene_rect):
                    picked = ["__reference_image__"]
                self.selected_names = picked
                self.selectionChanged.emit(list(self.selected_names))
                self._render_svg_onto_scene(self.snap["svg_text"], self.snap["svg_w"], self.snap["svg_h"])
                if picked == ["__reference_image__"]:
                    self.statusMessage.emit("已选中参考原图，按 Delete 或 Backspace 即可删除")
                elif picked:
                    self.statusMessage.emit(f"已框选 {len(picked)} 个元素，可直接整块拖动、对齐或按 Delete 删除")
            elif self._ref_scene_rect is not None and self._ref_scene_rect.contains(pt):
                self.selected_names = ["__reference_image__"]
                self.selectionChanged.emit(list(self.selected_names))
                self._render_svg_onto_scene(self.snap["svg_text"], self.snap["svg_w"], self.snap["svg_h"])
                self.statusMessage.emit("已选中参考原图，按 Delete 或 Backspace 即可删除")
            return
        if self._scale_drag is not None:
            sd = self._scale_drag
            self._scale_drag = None
            if sd["ghost"].scene() is self._scene:
                self._scene.removeItem(sd["ghost"])
            sx = float(sd.get("scale_x", 1.0))
            sy = float(sd.get("scale_y", 1.0))
            if abs(sx - 1.0) >= 0.015 or abs(sy - 1.0) >= 0.015:
                self._run_surgical_gesture(
                    {
                        "op": "transform_item",
                        "targets": sd["names"],
                        "scale_x": sx,
                        "scale_y": sy,
                        "anchor": sd["anchor"],
                    },
                    f"已自由缩放（宽 {int(round(sx * 100))}% · 高 {int(round(sy * 100))}%）",
                )
            return
        if self._bend_drag is not None:
            bd = self._bend_drag
            self._bend_drag = None
            if bd["path_item"].scene() is self._scene:
                self._scene.removeItem(bd["path_item"])
            if bd.get("bend_bl") is not None:
                self._run_surgical_gesture(
                    {
                        "op": "style_item",
                        "target": bd["name"],
                        "bend_bl": float(bd["bend_bl"]),
                    },
                    f"已调整弯箭头弧度（{bd['bend_bl']:+.2f} 键长）",
                )
            return
        if self._rot_drag is not None:
            rd = self._rot_drag
            self._rot_drag = None
            if rd["line"].scene() is self._scene:
                self._scene.removeItem(rd["line"])
            deg = round(float(rd.get("delta_deg", 0.0)), 1)
            if abs(deg) >= 1.0:
                tgts = list(rd.get("names") or [rd["name"]])
                self._run_surgical_gesture(
                    {
                        "op": "transform_item",
                        "targets": tgts,
                        "rotate_deg": deg,
                        "anchor": "center",
                    },
                    f"已自由旋转 ({deg:+.1f}°)",
                )
            return
        if self._lasso_state is not None:
            ls = self._lasso_state
            self._lasso_state = None
            if ls["item"].scene() is self._scene:
                self._scene.removeItem(ls["item"])
            poly = QPolygonF(ls["pts"])
            if len(ls["pts"]) >= 3:
                picked: List[str] = []
                for it in self.snap.get("items") or []:
                    x0, y0, x1, y1 = it["bbox_pt"]
                    cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
                    if poly.containsPoint(QPointF(cx, cy), Qt.FillRule.OddEvenFill):
                        picked.append(it["name"])
                self.selected_names = picked
                self.selectionChanged.emit(list(self.selected_names))
                self._render_svg_onto_scene(self.snap["svg_text"], self.snap["svg_w"], self.snap["svg_h"])
                self.statusMessage.emit(f"套索已圈选 {len(picked)} 个元素")
            self.set_tool("select")
            return
        if self._chain_drag is not None:
            cd = self._chain_drag
            self._chain_drag = None
            for it_c in (cd["line"], cd["badge"]):
                if it_c.scene() is self._scene:
                    self._scene.removeItem(it_c)
            n_c = int(cd.get("length", 6))
            ang_d = float(cd.get("angle_deg", 0.0))
            at = cd.get("atom")
            if at:
                payload = {"op": "chain", "length": n_c, "mol": at["mol"], "atom_ref": at["node_id"], "direction_deg": ang_d}
            else:
                bx, by = self._scene_to_bl(cd["start"])
                payload = {"op": "chain", "length": n_c, "origin_bl": [bx, by], "direction_deg": ang_d}
            self._run_surgical_gesture(payload, f"已绘制 C{n_c} 锯齿碳链")
            self.set_tool("select")
            return
        if self._drag_state is not None:
            ds = self._drag_state
            self._drag_state = None
            for gl in self._guide_lines:
                if gl.scene() is self._scene:
                    self._scene.removeItem(gl)
            self._guide_lines.clear()
            for g in ds["ghosts"]:
                if g.scene() is self._scene:
                    self._scene.removeItem(g)
            bl = max(1.0, float(self.snap.get("bond_length_pt", 25.2)))
            sdx, sdy = ds.get("snapped_delta") or (pt.x() - ds["start"].x(), pt.y() - ds["start"].y())
            dx_bl = sdx / bl
            dy_bl = sdy / bl
            if math.hypot(dx_bl, dy_bl) >= 0.05 and ds["names"]:
                before_geom = None
                try:
                    from .copresence import capture_canvas_geometry

                    before_geom = capture_canvas_geometry(self.state._load()._wb)
                except Exception:
                    pass
                snap = self.state.move_items(ds["names"], dx_bl, dy_bl)
                try:
                    if before_geom is not None:
                        from .copresence import record_human_demonstration

                        cv_after = self.state._load()
                        rec = record_human_demonstration(cv_after._wb, before_geom)
                        if rec.get("recorded"):
                            self.state._save(cv_after)
                            snap = self.state.svg_snapshot()
                            self.statusMessage.emit(f"已微调并记录示范：{rec['demonstration']['summary']}")
                except Exception:
                    pass
                self.reload_from_state(snap)
                self.documentMutated.emit()
            return
        if self._red_draft is not None:
            rd = self._red_draft
            self._red_draft = None
            rect_item = rd["rect"]
            r = rect_item.rect()
            if rect_item.scene() is self._scene:
                self._scene.removeItem(rect_item)
            hit = rd["hit"]
            if r.width() < 10 and r.height() < 10 and hit:
                hint = f"针对选中的{hit['label']}留一条红笔修改意见"
                target_n = hit["name"]
                bbox_bl = None
            else:
                p0 = self._scene_to_bl(r.topLeft())
                p1 = self._scene_to_bl(r.bottomRight())
                hint = "已用红笔圈出这片区域，回到聊天框跟 AI 说“按我圈的改”即可"
                target_n = hit["name"] if hit else None
                bbox_bl = [p0[0], p0[1], p1[0], p1[1]]
            dlg = RedPenDialog(hint, self)
            if dlg.exec() == QDialog.DialogCode.Accepted and dlg.txt.toPlainText().strip():
                rem = dlg.chk_remember.isChecked()
                self.state.add_note(
                    instruction=dlg.txt.toPlainText().strip(),
                    target=target_n,
                    bbox_bl=bbox_bl,
                    scope="local_lab_preference" if rem else "this_figure_only",
                    learn=rem,
                )
                self.reload_from_state()
                self.documentMutated.emit()
                self.statusMessage.emit("红笔批注已保存" + ("并记住为长期画风" if rem else "，回聊天框让 AI 按红笔改即可"))
            return
        super().mouseReleaseEvent(ev)

    def mouseDoubleClickEvent(self, ev: QtGui.QMouseEvent) -> None:
        if self.active_tool != "select":
            return
        pt = self.mapToScene(ev.position().toPoint())
        hit = self._hit_item(pt)
        if hit and hit["type"] in ("text", "arrow"):
            self._open_text_dialog_for(hit)
        elif hit and hit["type"] == "vector_drawing":
            self._open_vector_table_editor(hit)

    def _open_vector_table_editor(self, item: Dict[str, Any]) -> None:
        """Double-click any vector table / diagram item to edit its cell texts in-place."""
        name = str(item.get("name") or "")
        wb = self.state.load_canvas()
        raw_h = wb._by_name.get(name) or wb._by_id.get(name)
        raw_it = getattr(raw_h, "_item", raw_h)
        if raw_it is None or getattr(raw_it, "kind", "") != "vector_drawing" or not getattr(raw_it, "texts", None):
            return
        dlg = QDialog(self)
        dlg.setWindowTitle(f"编辑画布表格 / 图表文字 — {name}")
        dlg.resize(480, 380)
        lay = QVBoxLayout(dlg)
        lay.addWidget(QLabel("修改对应单元格或标签文字，点确定立即同步回画布："))
        scroll_w = QWidget()
        form_l = QVBoxLayout(scroll_w)
        editors: List[Tuple[int, QLineEdit]] = []
        for idx, ti in enumerate(raw_it.texts):
            row = QHBoxLayout()
            row.addWidget(QLabel(f"#{idx + 1}"))
            ed = QLineEdit(str(getattr(ti, "text", "") or ""))
            row.addWidget(ed, 1)
            form_l.addLayout(row)
            editors.append((idx, ed))
        scr = QScrollArea()
        scr.setWidgetResizable(True)
        scr.setWidget(scroll_w)
        lay.addWidget(scr, 1)
        btns = QHBoxLayout()
        b_ok = QPushButton("应用修改")
        b_ok.setObjectName("primaryBtn")
        b_ca = QPushButton("取消")
        b_ok.clicked.connect(dlg.accept)
        b_ca.clicked.connect(dlg.reject)
        btns.addStretch()
        btns.addWidget(b_ok)
        btns.addWidget(b_ca)
        lay.addLayout(btns)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            from .workbench.rich import parse_workbench_text

            changed = False
            for idx, ed in editors:
                nv = ed.text()
                ti = raw_it.texts[idx]
                if nv != str(getattr(ti, "text", "") or ""):
                    ti.text = nv
                    ti.spans = parse_workbench_text(nv, default_color=str(getattr(ti, "color", "#000000")), default_size=float(getattr(ti, "size", 10.0)))
                    changed = True
            if changed:
                wb.save_doc(self.state.doc_path)
                self.reload_from_state()
                self.documentMutated.emit()
                self.statusMessage.emit(f"✓ 已就地更新「{name}」单元格文字")

    def _quick_sizes_for_preset(self) -> List[Tuple[str, int]]:
        cap_sz = max(7, int(round(float(self.snap.get("caption_size_pt", 11.5)))))
        lbl_sz = max(7, int(round(float(self.snap.get("label_size_pt", 14.0)))))
        if cap_sz == lbl_sz:
            return [(f"当前样式 {cap_sz} 号", cap_sz), (f"标题 {cap_sz + 2} 号", cap_sz + 2)]
        return [(f"条件 {cap_sz} 号", cap_sz), (f"正文 {lbl_sz} 号", lbl_sz)]

    def _open_text_dialog_for(self, item: Dict[str, Any]) -> None:
        props = item.get("props") or {}
        is_arr = item["type"] == "arrow"
        def_sz = float(self.snap.get("caption_size_pt", 11.5))
        dlg = TextEditDialog(
            "修改反应条件与字号" if is_arr else "修改文字与字号",
            props.get("above", "") if is_arr else props.get("text", ""),
            float(props.get("size", def_sz)),
            self,
            is_arrow=is_arr,
            below_val=props.get("below", "") if is_arr else "",
            quick_sizes=self._quick_sizes_for_preset(),
        )
        if dlg.exec() == QDialog.DialogCode.Accepted:
            kw: Dict[str, Any] = {"size": float(dlg.sp_size.value())}
            if is_arr:
                kw["above"] = dlg.ed_main.text()
                if dlg.ed_below is not None:
                    kw["below"] = dlg.ed_below.text()
            else:
                kw["text"] = dlg.ed_main.text()
            self.state.edit(item["name"], **kw)
            self.reload_from_state()
            self.documentMutated.emit()

    def contextMenuEvent(self, ev: QtGui.QContextMenuEvent) -> None:
        pt = self.mapToScene(ev.pos())
        hit = self._hit_item(pt)
        if not hit:
            if self._ref_scene_rect is not None and self._ref_scene_rect.contains(pt):
                self.selected_names = ["__reference_image__"]
                self.selectionChanged.emit(list(self.selected_names))
                self._render_svg_onto_scene(self.snap["svg_text"], self.snap["svg_w"], self.snap["svg_h"])
                menu = QMenu(self)
                menu.addAction("删除参考原图 (Delete)").triggered.connect(self.deleteRequested.emit)
                menu.exec(ev.globalPos())
            return
        if hit["name"] not in self.selected_names:
            self.selected_names = [hit["name"]]
            self.selectionChanged.emit(list(self.selected_names))
            self._render_svg_onto_scene(self.snap["svg_text"], self.snap["svg_w"], self.snap["svg_h"])

        menu = QMenu(self)
        col_menu = menu.addMenu("更换颜色")
        for cname, hex_c in COLOR_SWATCHES:
            col_menu.addAction(make_swatch_icon(hex_c), cname).triggered.connect(lambda _=False, n=hit["name"], c=hex_c: self._apply_quick_edit(n, color=c))
        menu.addAction("标为失败（置灰）").triggered.connect(lambda _=False, n=hit["name"]: self._apply_quick_edit(n, dim=True))

        if hit["type"] in ("text", "arrow"):
            menu.addAction("修改文字 / 字号…").triggered.connect(lambda _=False, h=hit: self._open_text_dialog_for(h))

        if hit["type"] == "mol":
            menu.addSeparator()
            clicked_atom = self._hit_atom(pt, max_dist=10.0)
            if clicked_atom and clicked_atom.get("mol") == hit["name"]:
                aid = clicked_atom["node_id"]
                albl = str(clicked_atom.get("label") or "").strip()
                if albl:
                    menu.addAction(f"原地展开缩写「{albl}」成完整骨架").triggered.connect(
                        lambda _=False, n=hit["name"], a=aid: self._run_surgical_gesture(
                            {"op": "expand", "mol": n, "atom_ref": a}, f"已原地展开 {albl}"
                        )
                    )
                menu.addAction("原地折叠该分支为化学缩写").triggered.connect(
                    lambda _=False, n=hit["name"], a=aid: self._run_surgical_gesture(
                        {"op": "contract", "mol": n, "atom_ref": a}, "已原地折叠为缩写"
                    )
                )
                elec_m = menu.addMenu("添加电子 / 电荷标记")
                for el_lbl, el_k in (("孤对电子 (..)", "lone_pair"), ("自由基点 (·)", "radical"), ("正电荷 (⊕)", "circled_plus"), ("负电荷 (⊖)", "circled_minus"), ("部分正电荷 (δ+)", "delta_plus"), ("部分负电荷 (δ−)", "delta_minus")):
                    elec_m.addAction(el_lbl).triggered.connect(
                        lambda _=False, n=hit["name"], a=aid, fk=el_k: self._run_surgical_gesture(
                            {"op": "electronic", "mol": n, "atom_ref": a, "feature": fk}, f"已添加 {el_lbl}"
                        )
                    )
                orb_m = menu.addMenu("添加化学轨道 (HOMO / LUMO)")
                for o_lbl, o_k in (("p 轨道（双瓣正反相位）", "p"), ("s 球形轨道", "s"), ("sp³ 杂化轨道", "sp3"), ("dz² 金属轨道", "dz2"), ("dxy 四瓣轨道", "dxy")):
                    orb_m.addAction(o_lbl).triggered.connect(
                        lambda _=False, n=hit["name"], a=aid, ok=o_k: self._run_surgical_gesture(
                            {"op": "orbital", "mol": n, "atom_ref": a, "kind": ok}, f"已添加 {o_lbl}"
                        )
                    )
                menu.addAction("一键反转该手性中心 (R ↔ S)").triggered.connect(
                    lambda _=False, n=hit["name"], a=aid: self._run_surgical_gesture(
                        {"op": "invert_stereo", "mol": n, "atom_ref": a}, "已反转手性中心构型"
                    )
                )
                iso_m = menu.addMenu("标为同位素示踪（自动同步 HRMS）")
                for iso_lbl, iso_k, iso_c in (
                    ("¹³C（红标碳13示踪）", "13C", "#DC2626"),
                    ("D / ²H（蓝标氘代）", "D", "#2563EB"),
                    ("¹⁵N（氮15示踪）", "15N", "#7C3AED"),
                    ("¹⁸O（氧18示踪）", "18O", "#0D9488"),
                    ("¹⁴C（放射性碳14）", "14C", "#B45309"),
                    ("清除同位素标记", "clear", "#000000"),
                ):
                    iso_m.addAction(iso_lbl).triggered.connect(
                        lambda _=False, n=hit["name"], a=aid, ik=iso_k, ic=iso_c, il=iso_lbl: self._run_surgical_gesture(
                            {"op": "isotope", "mol": n, "atom_ref": a, "isotope": ik, "color": ic, "clear": ik == "clear"},
                            f"已更新同位素：{il}",
                        )
                    )
                spiro_m = menu.addMenu("在此原子上原位长螺环")
                for sp_lbl, sp_k in (
                    ("螺环戊烷", "cyclopentane"),
                    ("螺环己烷", "cyclohexane"),
                    ("螺环丁烷", "cyclobutane"),
                    ("螺环丙烷", "cyclopropane"),
                    ("螺氧杂环丁烷 (Oxetane)", "oxetane"),
                ):
                    spiro_m.addAction(sp_lbl).triggered.connect(
                        lambda _=False, n=hit["name"], a=aid, sk=sp_k, sl=sp_lbl: self._run_surgical_gesture(
                            {"op": "spiro_ring", "mol": n, "atom_ref": a, "ring_kind": sk}, f"已原位长出{sl}"
                        )
                    )
                cap_m = menu.addMenu("键端挂 3D 质感彩球 / 载体微球")
                for c_lbl, c_sh, c_col, c_txt in (
                    ("蓝色 3D 球（默认）", "sphere", "#2563EB", ""),
                    ("金/钯金属球 (Pd)", "sphere", "#D97706", "Pd"),
                    ("糖苷/生物标球 (Glc)", "sphere", "#0284C7", "Glc"),
                    ("固相合成树脂球", "resin", "#64748B", "PS"),
                    ("红色胶囊端基", "capsule", "#DC2626", "Tag"),
                ):
                    cap_m.addAction(c_lbl).triggered.connect(
                        lambda _=False, n=hit["name"], a=aid, sh=c_sh, cl=c_col, tx=c_txt: self._run_surgical_gesture(
                            {"op": "sphere_cap", "mol": n, "atom_ref": a, "shape": sh, "color": cl, "label": tx},
                            f"已在键端挂载 {c_lbl}",
                        )
                    )
                qa_m = menu.addMenu("设为专利 / Markush 查询原子")
                for qa_lbl, qa_k in (
                    ("A（任意非氢原子）", "A"),
                    ("Q（任意杂原子）", "Q"),
                    ("X（任意卤素 F/Cl/Br/I）", "X"),
                    ("M（任意金属原子）", "M"),
                    ("Ar（任意芳环）", "Ar"),
                    ("Het（任意杂芳环）", "Het"),
                    ("R¹（通用取代基 R1）", "R1"),
                    ("EWG（吸电子基）", "EWG"),
                    ("EDG（给电子基）", "EDG"),
                    ("*（任意原子含氢）", "*"),
                ):
                    qa_m.addAction(qa_lbl).triggered.connect(
                        lambda _=False, n=hit["name"], a=aid, qk=qa_k, ql=qa_lbl: self._run_surgical_gesture(
                            {"op": "query_atom", "mol": n, "atom_ref": a, "query_kind": qk}, f"已设为查询原子：{ql}"
                        )
                    )
                menu.addSeparator()
            clicked_bond = self._hit_bond(pt, max_dist=10.0)
            if clicked_bond and clicked_bond.get("mol") == hit["name"]:
                menu.addAction("将该键标红加粗突出（Hero Bond）").triggered.connect(
                    lambda _=False, n=hit["name"], uv=(clicked_bond["u"], clicked_bond["v"]): self._run_surgical_gesture(
                        {"op": "style_substructure", "mol": n, "bonds": [list(uv)], "color": "#DC2626", "bold": True, "glow_color": "#FEE2E2"},
                        "已将该键标红加粗并套柔光高亮",
                    )
                )
                menu.addAction("在键中点加红波浪断键斩切标记").triggered.connect(
                    lambda _=False, n=hit["name"], uv=(clicked_bond["u"], clicked_bond["v"]): self._run_surgical_gesture(
                        {"op": "bond_cut", "mol": n, "bond_ref": list(uv), "style": "wavy", "color": "#DC2626"},
                        "已在键中点添加红波浪斩切标记",
                    )
                )
                menu.addAction("质谱裂解切片（自动算出两侧 Exact Mass 与分子式）").triggered.connect(
                    lambda _=False, n=hit["name"], uv=(clicked_bond["u"], clicked_bond["v"]): self._run_surgical_gesture(
                        {"op": "mass_fragment", "mol": n, "bond_ref": list(uv), "decimals": 2, "show_formula": True},
                        "已完成质谱裂解切片并标出两侧 Exact Mass",
                    )
                )
                fuse_m = menu.addMenu("在此化学键外侧原位并环")
                for f_lbl, f_k in (
                    ("并苯环（自动配平芳香双键）", "benzene"),
                    ("并环己烷", "cyclohexane"),
                    ("并环戊烷", "cyclopentane"),
                    ("并吡啶环", "pyridine"),
                    ("并呋喃环", "furan"),
                    ("并噻吩环", "thiophene"),
                    ("并吡咯环", "pyrrole"),
                    ("并四氢呋喃 (THF)", "tetrahydrofuran"),
                    ("并哌啶环", "piperidine"),
                ):
                    fuse_m.addAction(f_lbl).triggered.connect(
                        lambda _=False, n=hit["name"], uv=(clicked_bond["u"], clicked_bond["v"]), fk=f_k, fl=f_lbl: self._run_surgical_gesture(
                            {"op": "fuse_ring", "mol": n, "bond_ref": list(uv), "ring_kind": fk}, f"已原位{fl}"
                        )
                    )
                menu.addAction("一键翻转双键顺反构型 (E ↔ Z)").triggered.connect(
                    lambda _=False, n=hit["name"], uv=(clicked_bond["u"], clicked_bond["v"]): self._run_surgical_gesture(
                        {"op": "flip_ez", "mol": n, "bond_ref": list(uv)}, "已翻转双键 E/Z 构型"
                    )
                )
                menu.addAction("沿该单键把较小一侧片段原地翻转 180°").triggered.connect(
                    lambda _=False, n=hit["name"], uv=(clicked_bond["u"], clicked_bond["v"]): self._run_surgical_gesture(
                        {"op": "flip_fragment", "mol": n, "bond_ref": list(uv), "side": "smaller"}, "已沿单键原地翻转构象片段"
                    )
                )
                menu.addAction("在键中点加自由基均裂鱼钩双箭 (1e⁻)").triggered.connect(
                    lambda _=False, n=hit["name"], uv=(clicked_bond["u"], clicked_bond["v"]): self._run_surgical_gesture(
                        {"op": "homolysis", "mol": n, "bond_ref": list(uv)}, "已添加自由基均裂鱼钩双箭"
                    )
                )
                qb_m = menu.addMenu("设为专利查询键型 (S/D / S/A / Any)")
                for qb_lbl, qb_k in (
                    ("单键或双键 (S/D)", "single_or_double"),
                    ("单键或芳香键 (S/A)", "single_or_aromatic"),
                    ("双键或芳香键 (D/A)", "double_or_aromatic"),
                    ("任意键阶 (Any)", "any"),
                ):
                    qb_m.addAction(qb_lbl).triggered.connect(
                        lambda _=False, n=hit["name"], uv=(clicked_bond["u"], clicked_bond["v"]), qk=qb_k, ql=qb_lbl: self._run_surgical_gesture(
                            {"op": "query_bond", "mol": n, "bond_ref": list(uv), "query_kind": qk}, f"已设为查询键：{ql}"
                        )
                    )
            menu.addAction("生成英文化学名 (IUPAC)…").triggered.connect(lambda _=False, n=hit["name"]: self._show_iupac_name(n))
            menu.addAction("按基团语义局部着色 / 加粗 / 柔光高亮…").triggered.connect(lambda _=False, n=hit["name"]: self._prompt_substructure_style(n))
            ent_m = menu.addMenu("生成严格对映体 (R ↔ S)")
            ent_m.addAction("原位翻转所有楔/虚键（保持骨架朝向）").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture(
                    {"op": "enantiomer", "mol": n, "mode": "invert"}, "已生成原位严格对映体"
                )
            )
            ent_m.addAction("在右侧生成水平镜像对映体副本").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture(
                    {"op": "enantiomer", "mol": n, "mode": "mirror", "clone_name": f"{n}_ent", "label": "ent"},
                    "已在右侧生成镜像对映体副本",
                )
            )
            num_m = menu.addMenu("原子编号显示")
            num_m.addAction("显示原子编号 (1, 2, 3…)").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture(
                    {"op": "atom_numbers", "mol": n, "show": True}, "已显示原子编号"
                )
            )
            num_m.addAction("仅显示碳原子编号 (C1, C2…)").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture(
                    {"op": "atom_numbers", "mol": n, "show": True, "prefix": "C", "carbons_only": True},
                    "已显示碳原子编号",
                )
            )
            num_m.addAction("隐藏原子编号").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture(
                    {"op": "atom_numbers", "mol": n, "show": False}, "已隐藏原子编号"
                )
            )
            adv_b = menu.addMenu("高阶配位与不定取代键")
            adv_b.addAction("添加多中心 η-配位键（环心 → Pd）").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture(
                    {"op": "eta_coord", "mol": n, "metal": "Pd", "ring_id": "R1"}, "已添加环中心 η-配位键"
                )
            )
            adv_b.addAction("添加不定取代位点穿环键 (-R)").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture(
                    {"op": "variable_attach", "mol": n, "group": "R", "ring_id": "R1"}, "已添加不定取代位点键"
                )
            )
            adv_b.addAction("画周环协同闭环弯箭（顺时针）").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture(
                    {"op": "pericyclic_arrows", "mol": n, "ring_id": "R1", "clockwise": True}, "已绘制周环协同闭环弯箭"
                )
            )
            cop_m = menu.addMenu("套进阶高分子 / 共聚物重复括号")
            for cp_lbl, cp_st in (
                ("嵌段共聚物 [ ]m-[ ]n (block)", "block"),
                ("无规共聚物 [ ]m/[ ]n (ran)", "random"),
                ("交替共聚物 [ ]n (alt)", "alternating"),
                ("接枝共聚物 [ ]m + 支链 [ ]n (graft)", "graft"),
                ("均聚物带端基 [ ]n (homopolymer)", "homopolymer"),
                ("交联网络括号 [ ]x (net)", "crosslinked"),
            ):
                cop_m.addAction(cp_lbl).triggered.connect(
                    lambda _=False, n=hit["name"], st=cp_st, lb=cp_lbl: self._run_surgical_gesture(
                        {"op": "copolymer_brackets", "mol": n, "style": st}, f"已套入{lb}"
                    )
                )
            menu.addAction("自动标定手性 (R)/(S) 与双键 (E)/(Z)").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture({"op": "cip", "mol": n, "annotate": True}, "已完成 CIP 立体标定")
            )
            menu.addAction("加芳香环内切圆").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture({"op": "delocalized_ring", "mol": n, "style": "circle"}, "已添加芳香环内切圆")
            )
            menu.addAction("自动计算 3D 交叉键白色断口").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture({"op": "resolve_crossings", "mol": n}, "已更新 3D 交叉键断口")
            )
            df_m = menu.addMenu("3D 深度雾化透视")
            df_m.addAction("开启自动前景浓黑 / 后景淡灰透视").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture({"op": "depth_fade", "mol": n, "mode": "auto"}, "已开启 3D 深度雾化透视")
            )
            df_m.addAction("还原全部为纯黑").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture({"op": "depth_fade", "mol": n, "reset": True}, "已还原分子为全黑")
            )
            sg_m = menu.addMenu("增强立体化学标注 (V3000 严格兼容)")
            for sg_lbl, sg_k in (
                ("标为外消旋 (±)", "rac"),
                ("标为绝对构型 (abs)", "abs"),
                ("标为相对立体组 (&1)", "and"),
                ("标为任选立体组 (or1)", "or"),
                ("清除立体组标注", "clear"),
            ):
                sg_m.addAction(sg_lbl).triggered.connect(
                    lambda _=False, n=hit["name"], gk=sg_k, gl=sg_lbl: self._run_surgical_gesture(
                        {"op": "stereo_group", "mol": n, "group_type": gk}, f"已执行：{gl}"
                    )
                )
            menu.addAction("向右递进派生反应产物 (Ctrl+→)").triggered.connect(self.deriveStepRequested.emit)
            cf_m = menu.addMenu("6 元环椅式翻转 (4C1 ↔ 1C4)")
            cf_m.addAction("原地翻转为另一椅式构象（直立↔平伏互换，手性不变）").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture(
                    {"op": "chair_flip", "mol": n}, "已完成 4C1 ↔ 1C4 真实椅式翻转"
                )
            )
            cf_m.addAction("在右侧生成椅式翻转平衡对照图 (⇌)").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture(
                    {"op": "chair_flip", "mol": n, "as": f"{n}_flip", "add_equilibrium": True}, "已生成椅式翻转平衡对照图"
                )
            )
            menu.addAction("离线 Chem3D：MMFF94 优化并投影成 3D 立体透视图").triggered.connect(
                lambda _=False, n=hit["name"]: self._run_surgical_gesture(
                    {"op": "project_3d", "target": n, "view": "auto", "target_anchor": n, "side": "right", "name": f"{n}_3d"},
                    "已完成 3D 构象优化并生成立体透视投影",
                )
            )
            menu.addAction("将此结构注册为我的自定义化学缩写…").triggered.connect(
                lambda _=False, n=hit["name"]: self._prompt_register_mol_nickname(n)
            )
            menu.addAction("规整结构（自动保护椅式 / 3D 模板）").triggered.connect(lambda _=False, n=hit["name"]: self._clean_one(n, enforce_chair=False))
            menu.addAction("扶正为标准糖环椅式并规整").triggered.connect(lambda _=False, n=hit["name"]: self._clean_one(n, enforce_chair=True))
            menu.addAction("查看分子量、HRMS 与元素分析…").triggered.connect(lambda _=False, n=hit["name"]: self._show_hrms(n))
            menu.addAction("克隆一份 (Ctrl+D)").triggered.connect(lambda _=False, n=hit["name"]: self._dup_one(n))
            pg_menu = menu.addMenu("一键换保护基")
            for pg in ("OBn", "OAc", "OBz", "OTBS", "OMe", "OTs", "(OPG)n"):
                pg_menu.addAction(pg).triggered.connect(lambda _=False, n=hit["name"], p=pg: self._apply_protect(n, p))
            menu.addAction("显式写出末端甲基 (Me)").triggered.connect(lambda _=False, n=hit["name"]: self._apply_term_me(n))
            menu.addAction("套高分子重复括号 [ ]n").triggered.connect(lambda _=False, n=hit["name"]: self._apply_poly(n))
            menu.addSeparator()
            menu.addAction("向左旋转 15°").triggered.connect(lambda _=False, n=hit["name"]: self._apply_quick_edit(n, rotate=-15.0))
            menu.addAction("向右旋转 15°").triggered.connect(lambda _=False, n=hit["name"]: self._apply_quick_edit(n, rotate=15.0))
            menu.addAction("水平翻转").triggered.connect(lambda _=False, n=hit["name"]: self._apply_quick_edit(n, flip=True))
            menu.addAction("垂直翻转").triggered.connect(lambda _=False, n=hit["name"]: self._apply_flip_v(n))

        if hit["type"] == "box":
            menu.addAction("重新贴合外框").triggered.connect(lambda _=False, n=hit["name"]: self._apply_refit(n))

        z_menu = menu.addMenu("图层顺序")
        for z_lbl, z_act in (("置于顶层", "front"), ("置于底层", "back"), ("上移一层", "forward"), ("下移一层", "backward")):
            z_menu.addAction(z_lbl).triggered.connect(
                lambda _=False, ns=list(self.selected_names or [hit["name"]]), za=z_act: self._run_surgical_gesture(
                    {"op": "reorder_z", "targets": ns, "action": za}, f"已调整图层：{z_lbl}"
                )
            )
        if len(self.selected_names) >= 2:
            menu.addAction("编组所选对象 (Ctrl+G)").triggered.connect(
                lambda _=False, ns=list(self.selected_names): self._run_surgical_gesture(
                    {"op": "group", "names": ns}, "已将选中对象编为一组"
                )
            )
        menu.addAction("解组").triggered.connect(
            lambda _=False, n=hit["name"]: self._run_surgical_gesture({"op": "ungroup", "target": n}, "已解除编组")
        )
        menu.addAction("收藏到我的个人素材库…").triggered.connect(
            lambda _=False, ns=list(self.selected_names or [hit["name"]]): self._save_selection_to_vault(ns)
        )

        menu.addSeparator()
        menu.addAction("红笔圈这里，教 AI 改…").triggered.connect(lambda _=False, h=hit: self._add_red_for_item(h))
        menu.addAction("删除").triggered.connect(lambda _=False, n=hit["name"]: self._apply_delete(n))
        menu.exec(ev.globalPos())

    def _show_iupac_name(self, mol_name: str) -> None:
        try:
            res = self.state.core_gesture({"op": "structure_to_name", "mol": mol_name, "allow_online": False})
            if not res.get("ok"):
                raise ValueError(str(res.get("error") or "命名失败"))
            nm = str(res.get("name") or "")
            mb = QMessageBox(self)
            mb.setWindowTitle("英文化学名 (IUPAC)")
            mb.setText(f"系统名称：{nm}\n分子式：{res.get('formula', '')}\nSMILES：{res.get('smiles', '')}")
            b_cp = mb.addButton("复制名称", QMessageBox.ButtonRole.AcceptRole)
            mb.addButton("关闭", QMessageBox.ButtonRole.RejectRole)
            mb.exec()
            if mb.clickedButton() == b_cp:
                QApplication.clipboard().setText(nm)
                self.statusMessage.emit(f"✓ 已复制化学名：{nm}")
        except Exception as exc:
            QMessageBox.warning(self, "生成化学名", str(exc))

    def _prompt_register_mol_nickname(self, mol_name: str) -> None:
        win = self.window()
        if hasattr(win, "_prompt_register_mol_nickname"):
            win._prompt_register_mol_nickname(mol_name)

    def _prompt_substructure_style(self, mol_name: str) -> None:
        q, ok = QInputDialog.getText(
            self,
            "按基团语义局部着色 / 加粗 / 柔光高亮",
            "输入要突出的基团名、环号或 SMARTS（如 CF3、OMe、OH、CO2H、R1、c1ccccc1）：",
            text="CF3",
        )
        if not ok or not q.strip():
            return
        qs = q.strip()
        payload: Dict[str, Any] = {
            "op": "style_substructure",
            "mol": mol_name,
            "color": "#1D4ED8",
            "bold": True,
            "glow_color": "#DBEAFE",
        }
        if qs.upper().startswith("R") and qs[1:].isdigit():
            payload["ring"] = qs.upper()
        else:
            payload["match"] = qs
        self._run_surgical_gesture(payload, f"已将「{qs}」局部标蓝加粗并套柔光高亮")

    def _save_selection_to_vault(self, names: List[str]) -> None:
        alias, ok = QInputDialog.getText(
            self,
            "收藏到个人素材库",
            "给这个素材起个好记的名字（以后你和你的 AI 都能随时喊名字复用）：",
            text=names[0] if names else "我的素材",
        )
        if not ok or not alias.strip():
            return
        res = self.state.core_gesture({"op": "vault_save_selection", "names": names, "alias": alias.strip()})
        if res.get("ok"):
            self.statusMessage.emit(f"✓ 已将「{alias.strip()}」永久收藏进个人素材库")
        else:
            QMessageBox.warning(self, "收藏素材", str(res.get("error") or "收藏失败"))

    def _apply_quick_edit(self, name: str, **kw: Any) -> None:
        self.state.edit(name, **kw)
        self.reload_from_state()
        self.documentMutated.emit()

    def _run_surgical_gesture(self, payload: Dict[str, Any], ok_msg: str) -> None:
        try:
            res = self.state.core_gesture(payload)
            if res.get("ok"):
                self.reload_from_state(res.get("snapshot"))
                self.documentMutated.emit()
                self.statusMessage.emit(ok_msg)
            else:
                QMessageBox.warning(self, "操作提示", str(res.get("error") or "无法执行"))
        except Exception as exc:
            QMessageBox.warning(self, "操作提示", str(exc))

    def _dup_one(self, name: str) -> None:
        self.reload_from_state(self.state.duplicate_items([name]))
        self.documentMutated.emit()

    def _apply_protect(self, name: str, pg: str) -> None:
        self.reload_from_state(self.state.protect_mol(name, pg))
        self.documentMutated.emit()
        self.statusMessage.emit(f"已替换为 {pg}")

    def _apply_term_me(self, name: str) -> None:
        self.reload_from_state(self.state.toggle_terminal_me(name))
        self.documentMutated.emit()

    def _apply_flip_v(self, name: str) -> None:
        self.reload_from_state(self.state.flip_vertical(name))
        self.documentMutated.emit()

    def _apply_poly(self, name: str) -> None:
        self.reload_from_state(self.state.add_polymer_bracket(name, "n"))
        self.documentMutated.emit()

    def _show_hrms(self, name: str) -> None:
        res = self.state.analyze_molecule(name)
        if res.get("ok"):
            MoleculeAnalysisDialog(res, self).exec()
        else:
            QMessageBox.information(self, "性质分析", str(res.get("error", "无法计算")))

    def _clean_one(self, name: str, *, enforce_chair: bool = False) -> None:
        res = self.state.clean_structure([name], preserve_templates=True, enforce_chair=enforce_chair)
        self.reload_from_state()
        self.documentMutated.emit()
        self.statusMessage.emit(str(res.get("summary") or "已完成结构规整"))

    def _apply_refit(self, name: str) -> None:
        self.state.layout([name], refit=True)
        self.reload_from_state()
        self.documentMutated.emit()

    def _apply_delete(self, name: str) -> None:
        self.state.edit(name, remove=True)
        self.selected_names = [n for n in self.selected_names if n != name]
        self.reload_from_state()
        self.documentMutated.emit()

    def _add_red_for_item(self, hit: Dict[str, Any]) -> None:
        dlg = RedPenDialog(f"针对选中的{hit['label']}留一条红笔修改意见", self)
        if dlg.exec() == QDialog.DialogCode.Accepted and dlg.txt.toPlainText().strip():
            rem = dlg.chk_remember.isChecked()
            self.state.add_note(
                instruction=dlg.txt.toPlainText().strip(),
                target=hit["name"],
                scope="local_lab_preference" if rem else "this_figure_only",
                learn=rem,
            )
            self.reload_from_state()
            self.documentMutated.emit()

    def dragEnterEvent(self, ev: QtGui.QDragEnterEvent) -> None:
        if ev.mimeData().hasUrls():
            ev.acceptProposedAction()

    def dragMoveEvent(self, ev: QtGui.QDragMoveEvent) -> None:
        if ev.mimeData().hasUrls():
            ev.acceptProposedAction()

    def dropEvent(self, ev: QtGui.QDropEvent) -> None:
        urls = ev.mimeData().urls()
        if not urls:
            return
        fp = urls[0].toLocalFile()
        if not fp:
            return
        suf = Path(fp).suffix.lower()
        if suf in (".png", ".jpg", ".jpeg", ".bmp", ".webp"):
            self.imageDropped.emit(fp)
            return
        if suf in (".cif", ".pdb", ".ent", ".csv", ".tsv", ".csmith-pack"):
            self.fileDropped.emit(fp)
            return
        try:
            snap = self.state.import_local_file(fp)
            self.reload_from_state(snap, fit=True)
            self.documentMutated.emit()
            self.statusMessage.emit(f"已打开文件：{Path(fp).name}")
        except Exception as exc:
            QMessageBox.warning(self, "无法导入该文件", str(exc))


# ---------------------------------------------------------------------------
# Main ChemSmith Desktop Window
# ---------------------------------------------------------------------------


def _format_relative_time(ts: int) -> str:
    diff = max(0, int(time.time()) - int(ts))
    if diff < 15:
        return "刚刚"
    if diff < 60:
        return f"{diff} 秒前"
    if diff < 3600:
        return f"{diff // 60} 分钟前"
    if diff < 86400:
        return f"{diff // 3600} 小时前"
    return f"{diff // 86400} 天前"


class _ConnectDragTile(QFrame):
    """OS-standard drag-and-drop connect tile: drag into ANY AI chat window to hand off the live canvas."""

    dragCompleted = Signal(dict)
    clickedHint = Signal()

    def __init__(
        self,
        doc_provider: Any,
        *,
        home: Optional[Union[str, Path]] = None,
        parent: Optional[QWidget] = None,
    ) -> None:
        super().__init__(parent)
        self._doc_provider = doc_provider
        self._home = home
        self._press_pos: Optional[QPoint] = None
        self._dragged = False
        self.setCursor(Qt.CursorShape.OpenHandCursor)
        self._default_qss = (
            "QFrame { background:#eff6ff; border:1.5px dashed #3b82f6; border-radius:10px; }"
            "QFrame:hover { background:#dbeafe; border-color:#2563eb; }"
        )
        self._highlight_qss = (
            "QFrame { background:#dcfce7; border:2px solid #16a34a; border-radius:10px; }"
        )
        self.setStyleSheet(self._default_qss)
        self.setToolTip("按住并拖进任意 AI 聊天窗口松手，即可关联当前画布")

        lay = QHBoxLayout(self)
        lay.setContentsMargins(11, 10, 11, 10)
        lay.setSpacing(10)

        grip = QLabel("⋮⋮")
        grip.setFixedSize(26, 32)
        grip.setAlignment(Qt.AlignmentFlag.AlignCenter)
        grip.setStyleSheet(
            "background:#2563eb; color:#ffffff; border-radius:7px; font-size:13px; font-weight:700; border:none;"
        )
        lay.addWidget(grip)

        txt_col = QVBoxLayout()
        txt_col.setContentsMargins(0, 0, 0, 0)
        txt_col.setSpacing(2)
        self.lbl_title = QLabel("拖进 AI 聊天窗连接画布")
        self.lbl_title.setStyleSheet("color:#1e3a8a; font-size:12px; font-weight:600; border:none; background:transparent;")
        self.lbl_sub = QLabel("支持 DSH、Cursor、Claude 或网页版")
        self.lbl_sub.setWordWrap(True)
        self.lbl_sub.setStyleSheet("color:#475569; font-size:10.5px; border:none; background:transparent;")
        txt_col.addWidget(self.lbl_title)
        txt_col.addWidget(self.lbl_sub)
        lay.addLayout(txt_col, 1)

    def flash_highlight(self) -> None:
        self.setStyleSheet(self._highlight_qss)
        QTimer.singleShot(1800, lambda: self.setStyleSheet(self._default_qss))

    def mousePressEvent(self, ev: QtGui.QMouseEvent) -> None:
        if ev.button() == Qt.MouseButton.LeftButton:
            self._press_pos = ev.position().toPoint()
            self._dragged = False
            self.setCursor(Qt.CursorShape.ClosedHandCursor)
        super().mousePressEvent(ev)

    def mouseMoveEvent(self, ev: QtGui.QMouseEvent) -> None:
        if (
            self._press_pos is not None
            and (ev.buttons() & Qt.MouseButton.LeftButton)
            and (ev.position().toPoint() - self._press_pos).manhattanLength() >= QApplication.startDragDistance()
        ):
            self._dragged = True
            self._press_pos = None
            try:
                from .shell_hub import write_canvas_connect_card

                doc_p = self._doc_provider()
                info = write_canvas_connect_card(doc_p, home=self._home)
                mime = QMimeData()
                mime.setUrls([QUrl.fromLocalFile(info["card_path"])])
                mime.setText(info["drag_text"])

                drag = QDrag(self)
                drag.setMimeData(mime)
                pm = self.grab()
                drag.setPixmap(pm)
                drag.setHotSpot(QPoint(min(36, pm.width() // 2), min(24, pm.height() // 2)))
                drag.exec(Qt.DropAction.CopyAction)
                self.dragCompleted.emit(info)
            finally:
                self.setCursor(Qt.CursorShape.OpenHandCursor)
            return
        super().mouseMoveEvent(ev)

    def mouseReleaseEvent(self, ev: QtGui.QMouseEvent) -> None:
        self.setCursor(Qt.CursorShape.OpenHandCursor)
        if not self._dragged and self._press_pos is not None:
            self.clickedHint.emit()
        self._press_pos = None
        super().mouseReleaseEvent(ev)


class ChemSmithMainWindow(QMainWindow):
    ipcStepReceived = Signal(dict)
    ipcSwitchDocReceived = Signal(str, str)
    ipcDocSavedReceived = Signal(str)
    ipcShowWindowReceived = Signal()
    ipcShutdownReceived = Signal()
    visionConvertDone = Signal(dict)

    def __init__(
        self,
        doc_path: Union[str, Path],
        *,
        preset: str = "slide",
        home: Optional[Union[str, Path]] = None,
        force_demo: bool = False,
    ) -> None:
        super().__init__()
        self.state = StudioState(doc_path, preset=preset, home=home)
        self._app_icon = make_app_icon()
        self.setWindowIcon(self._app_icon)
        self.resize(1320, 840)
        self.setStyleSheet(_PRO_QSS)

        self._teach_dismissed_sig: Tuple[str, ...] = ()
        self._last_mtime_ns = 0
        self._last_sync_ts = int(time.time())
        self._really_quit = False
        self._tray_hint_shown = False
        self._pal_buttons: Dict[str, QToolButton] = {}
        self._all_cards: List[Tuple[str, TemplateCard]] = []
        self._active_disc_key = "general"
        self._right_tab_idx = 0
        self._pin_object_bar: bool = True
        self._last_analysis_text = ""
        self._other_session_notice: str = ""
        self._thumb_queue: List[TemplateCard] = []
        self._thumb_timer_running: bool = False
        self._doc_thumb_cache: Dict[Tuple[str, int], QPixmap] = {}
        self._session_popup: Optional[SessionPickerPopup] = None
        self._snip_overlay: Optional[ScreenSnipOverlay] = None
        self._pending_snip_image: Optional[Path] = None
        self._pending_snip_task_id: Optional[str] = None
        self._pending_handoff_prompt: str = ""
        self._demo_active: bool = False
        self._demo_completed: bool = False
        self._demo_orig_doc_path: Optional[Path] = None
        self._force_demo: bool = bool(force_demo or os.environ.get("CHEMSMITH_FORCE_DEMO") == "1")
        self._manual_show_drag_tile: bool = False
        self._ipc_render_lock = threading.Lock()
        self._last_pill_sig: Optional[Tuple[Any, ...]] = None
        self._last_shell_sig: Optional[Tuple[Any, ...]] = None
        self.visionConvertDone.connect(self._on_vision_api_done)

        self._build_menubar()

        root = QWidget()
        root_lay = QVBoxLayout(root)
        root_lay.setContentsMargins(0, 0, 0, 0)
        root_lay.setSpacing(0)

        root_lay.addWidget(self._build_top_row1())
        self.top_row2 = self._build_top_row2()
        root_lay.addWidget(self.top_row2)

        body = QWidget()
        body_lay = QHBoxLayout(body)
        body_lay.setContentsMargins(0, 0, 0, 0)
        body_lay.setSpacing(0)

        body_lay.addWidget(self._build_left_palette())
        self.gallery_popup = self._build_template_gallery()

        center_w = QWidget()
        center_lay = QVBoxLayout(center_w)
        center_lay.setContentsMargins(0, 0, 0, 0)
        center_lay.setSpacing(0)

        # Compact single-line disclaimer bar at top when tour/demo is active
        self.demo_banner = QFrame()
        self.demo_banner.setStyleSheet(
            "QFrame { background:#0f172a; border-bottom:1px solid #1e293b; }"
            "QLabel { color:#f8fafc; font-size:12px; font-weight:600; }"
        )
        self.demo_banner.setVisible(False)
        db_lay = QHBoxLayout(self.demo_banner)
        db_lay.setContentsMargins(14, 5, 14, 5)
        db_lay.setSpacing(8)
        self.lbl_demo_banner = QLabel(DEMO_BANNER_PREFIX)
        self.lbl_demo_banner.setWordWrap(True)
        db_lay.addWidget(self.lbl_demo_banner, 1)
        self.btn_demo_replay = QPushButton("重播引导")
        self.btn_demo_replay.setStyleSheet(
            "background:rgba(255,255,255,0.14);color:#ffffff;border:none;border-radius:11px;padding:3px 10px;font-size:11px;"
        )
        self.btn_demo_replay.clicked.connect(self._start_live_demo)
        self.btn_demo_exit = QPushButton("跳过引导")
        self.btn_demo_exit.setStyleSheet(
            "background:#2563eb;color:#ffffff;border:none;border-radius:11px;padding:3px 12px;font-size:11px;font-weight:600;"
        )
        self.btn_demo_exit.clicked.connect(self._exit_live_demo)
        db_lay.addWidget(self.btn_demo_replay)
        db_lay.addWidget(self.btn_demo_exit)
        center_lay.addWidget(self.demo_banner)

        self.ai_bar = QFrame()
        self.ai_bar.setStyleSheet("QFrame { background:#1d4ed8; } QLabel { color:#ffffff; font-size:12px; font-weight:600; }")
        self.ai_bar.setVisible(False)
        ai_lay = QHBoxLayout(self.ai_bar)
        ai_lay.setContentsMargins(14, 5, 14, 5)
        self.lbl_ai_status = QLabel("AI 正在画布上绘制…")
        ai_lay.addWidget(self.lbl_ai_status)
        ai_lay.addStretch()
        btn_skip = QPushButton("直接看成品")
        btn_skip.setStyleSheet("background:rgba(255,255,255,0.2);color:#ffffff;border:none;border-radius:11px;padding:3px 11px;font-size:11px;")
        btn_skip.clicked.connect(self._on_skip_ai)
        ai_lay.addWidget(btn_skip)
        center_lay.addWidget(self.ai_bar)

        # Non-blocking screenshot-to-vector action ribbon (Mode 1 direct API + Mode 2 local AI session unified!)
        self.snip_bar = QFrame()
        self.snip_bar.setStyleSheet("QFrame { background:#eff6ff; border-bottom:1px solid #bfdbfe; } QLabel { color:#1e3a8a; font-size:12px; font-weight:600; }")
        self.snip_bar.setVisible(False)
        sb_lay = QHBoxLayout(self.snip_bar)
        sb_lay.setContentsMargins(14, 5, 14, 5)
        sb_lay.setSpacing(8)
        self.lbl_snip_msg = QLabel("已截取文献原图到新画布")
        sb_lay.addWidget(self.lbl_snip_msg)
        sb_lay.addStretch()
        self.btn_snip_direct = QPushButton("直接发给当前 AI")
        self.btn_snip_direct.setObjectName("topPrimary")
        self.btn_snip_direct.clicked.connect(self._act_snip_dispatch_assistant)
        self.btn_snip_agent = QPushButton("复制指令（去聊天窗 Ctrl+V）")
        self.btn_snip_agent.setObjectName("topOutline")
        self.btn_snip_agent.clicked.connect(self._act_snip_handoff_agent)
        btn_snip_x = QPushButton("先放待画箱")
        btn_snip_x.setObjectName("topGhost")
        btn_snip_x.clicked.connect(lambda: (self.snip_bar.setVisible(False), self._on_status("已存进右侧「待画箱」，继续看文献即可，回头让任意 AI 批量处理")))
        sb_lay.addWidget(self.btn_snip_direct)
        sb_lay.addWidget(self.btn_snip_agent)
        sb_lay.addWidget(btn_snip_x)
        center_lay.addWidget(self.snip_bar)

        # Zero-pixel when idle: AI Visual Diff & rollback ribbon
        self.diff_ribbon = QFrame()
        self.diff_ribbon.setStyleSheet(
            "QFrame { background:#eff6ff; border-bottom:1px solid #bfdbfe; } QLabel { color:#1e40af; font-size:12px; font-weight:600; }"
        )
        self.diff_ribbon.setVisible(False)
        dr_lay = QHBoxLayout(self.diff_ribbon)
        dr_lay.setContentsMargins(14, 4, 14, 4)
        dr_lay.setSpacing(8)
        self.lbl_diff_info = QLabel("AI 刚更新了当前图纸")
        dr_lay.addWidget(self.lbl_diff_info)
        dr_lay.addStretch()
        self.btn_diff_hold = QPushButton("按住对比改前")
        self.btn_diff_hold.setObjectName("topOutline")
        self.btn_diff_hold.pressed.connect(self._on_ghost_diff_press)
        self.btn_diff_hold.released.connect(self._on_ghost_diff_release)
        self.btn_diff_revert_one = QPushButton("复原所选对象")
        self.btn_diff_revert_one.setObjectName("topOutline")
        self.btn_diff_revert_one.clicked.connect(self._act_revert_selected_item)
        self.btn_diff_revert_all = QPushButton("撤回本轮 AI")
        self.btn_diff_revert_all.setObjectName("topPrimary")
        self.btn_diff_revert_all.clicked.connect(self._act_revert_last_ai)
        btn_diff_x = QPushButton("收起")
        btn_diff_x.setObjectName("topGhost")
        btn_diff_x.clicked.connect(lambda: (setattr(self, "_diff_dismissed_ts", (self.canvas_view.snap.get("ai_diff") or {}).get("saved_ts")), self.diff_ribbon.setVisible(False)))
        dr_lay.addWidget(self.btn_diff_hold)
        dr_lay.addWidget(self.btn_diff_revert_one)
        dr_lay.addWidget(self.btn_diff_revert_all)
        dr_lay.addWidget(btn_diff_x)
        center_lay.addWidget(self.diff_ribbon)

        self.canvas_view = ChemCanvasView(self.state, self)
        self.canvas_view.statusMessage.connect(self._on_status)
        self.canvas_view.selectionChanged.connect(self._on_selection_changed)
        self.canvas_view.documentMutated.connect(self._refresh_ui_state)
        self.canvas_view.imageDropped.connect(self._open_screenshot_convert_flow)
        self.canvas_view.fileDropped.connect(self._handle_dropped_file)
        self.canvas_view.toolShortcutRequested.connect(self._select_tool)
        self.canvas_view.deleteRequested.connect(self._act_delete_selected)
        self.canvas_view.aiQueueFinished.connect(self._on_ai_queue_finished)
        self.canvas_view.aiStepStarted.connect(self._on_ai_step_started)
        self.canvas_view.deriveStepRequested.connect(self._act_derive_reaction_step)
        self.canvas_view.proposalAccepted.connect(self._on_proposal_accepted)
        self._side_ref_dlg: Optional[SideBySideRefDialog] = None
        center_lay.addWidget(self.canvas_view, 1)

        # True Zelda-style 3-step Spotlight Tour floating right over the canvas viewport (Step 1 centered, Steps 2-3 docked cleanly at bottom)
        self._tour_backdrop = QWidget(self.canvas_view.viewport())
        self._tour_backdrop.setStyleSheet("background: rgba(241, 245, 249, 0.78);")
        self._tour_backdrop.setVisible(False)

        self.demo_chat_strip = QFrame(self.canvas_view.viewport())
        self.demo_chat_strip.setObjectName("tourSpotlightCard")
        self.demo_chat_strip.setStyleSheet(
            "QFrame#tourSpotlightCard { background:#ffffff; border:1px solid #cbd5e1; border-radius:12px; }"
        )
        self.demo_chat_strip.setVisible(False)
        dcs_v = QVBoxLayout(self.demo_chat_strip)
        dcs_v.setContentsMargins(20, 16, 20, 14)
        dcs_v.setSpacing(10)

        # Clean step indicator row
        step_row = QHBoxLayout()
        step_row.setSpacing(8)
        self._tour_step_pills: List[QLabel] = []
        for idx_p, txt_p in enumerate(("1 画反应", "2 圈改与投料", "3 连接 AI")):
            pl = QLabel(txt_p)
            pl.setStyleSheet(
                "background:#f1f5f9; color:#64748b; border-radius:6px; "
                "padding:2px 9px; font-size:11.5px; font-weight:600;"
            )
            step_row.addWidget(pl)
            self._tour_step_pills.append(pl)
        step_row.addStretch(1)
        self.lbl_tour_badge = QLabel("")
        self.lbl_tour_badge.setVisible(False)
        step_row.addWidget(self.lbl_tour_badge)
        self.btn_tour_skip_top = QPushButton("跳过")
        self.btn_tour_skip_top.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_tour_skip_top.setStyleSheet(
            "QPushButton { background:transparent; color:#64748b; border:none; font-size:12px; padding:2px 6px; }"
            "QPushButton:hover { color:#0f172a; }"
        )
        self.btn_tour_skip_top.clicked.connect(self._exit_live_demo)
        step_row.addWidget(self.btn_tour_skip_top)
        dcs_v.addLayout(step_row)

        self.lbl_tour_title = QLabel("快速了解 ChemSmith")
        self.lbl_tour_title.setWordWrap(True)
        self.lbl_tour_title.setStyleSheet("font-size:16px; font-weight:700; color:#0f172a; background:transparent; border:none;")
        dcs_v.addWidget(self.lbl_tour_title)

        self.lbl_demo_human = QLabel("")
        self.lbl_demo_human.setWordWrap(True)
        self.lbl_demo_human.setStyleSheet(
            "color:#334155; font-size:13px; background:transparent; border:none; padding:0;"
        )
        dcs_v.addWidget(self.lbl_demo_human)

        self.lbl_demo_ai = QLabel("")
        self.lbl_demo_ai.setWordWrap(True)
        self.lbl_demo_ai.setStyleSheet(
            "color:#64748b; font-size:12px; background:transparent; border:none; padding:0;"
        )
        self.lbl_demo_ai.setVisible(False)
        dcs_v.addWidget(self.lbl_demo_ai)

        # Primary interactive button for Steps 1 & 2
        self.btn_demo_prompt = QPushButton("")
        self.btn_demo_prompt.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_demo_prompt.setStyleSheet(
            "QPushButton { background:#2563eb; color:#ffffff; border:none; "
            "border-radius:8px; padding:9px 16px; font-size:13px; font-weight:600; text-align:center; }"
            "QPushButton:hover { background:#1d4ed8; }"
        )
        self.btn_demo_prompt.clicked.connect(self._advance_zelda_demo_step)
        self.btn_demo_prompt.setVisible(False)
        dcs_v.addWidget(self.btn_demo_prompt)

        # Step 3 clean action row
        self._tour_step3_row = QWidget()
        self._tour_step3_row.setStyleSheet("background:transparent; border:none;")
        s3_lay = QHBoxLayout(self._tour_step3_row)
        s3_lay.setContentsMargins(0, 2, 0, 0)
        s3_lay.setSpacing(8)
        self.btn_tour_connect_center = QPushButton("管理 AI 连接")
        self.btn_tour_connect_center.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_tour_connect_center.setStyleSheet(
            "QPushButton { background:#ffffff; color:#334155; border:1px solid #cbd5e1; "
            "border-radius:8px; padding:8px 14px; font-size:12.5px; font-weight:600; }"
            "QPushButton:hover { background:#f8fafc; }"
        )
        self.btn_tour_connect_center.clicked.connect(self._act_reintegrate_ai_hosts)
        self.btn_tour_copy_link = QPushButton("复制连接口令")
        self.btn_tour_copy_link.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_tour_copy_link.setStyleSheet(
            "QPushButton { background:#ffffff; color:#334155; border:1px solid #cbd5e1; "
            "border-radius:8px; padding:8px 14px; font-size:12.5px; }"
            "QPushButton:hover { background:#f8fafc; }"
        )
        self.btn_tour_copy_link.clicked.connect(self._act_copy_tour_connect_prompt)
        self.btn_tour_finish = QPushButton("开始画图")
        self.btn_tour_finish.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_tour_finish.setStyleSheet(
            "QPushButton { background:#2563eb; color:#ffffff; border:none; "
            "border-radius:8px; padding:8px 22px; font-size:13px; font-weight:600; }"
            "QPushButton:hover { background:#1d4ed8; }"
        )
        self.btn_tour_finish.clicked.connect(self._exit_live_demo)
        s3_lay.addWidget(self.btn_tour_connect_center)
        s3_lay.addWidget(self.btn_tour_copy_link)
        s3_lay.addStretch(1)
        s3_lay.addWidget(self.btn_tour_finish)
        self._tour_step3_row.setVisible(False)
        dcs_v.addWidget(self._tour_step3_row)

        # Quiet single-line footer note
        self._tour_footer_row = QWidget()
        self._tour_footer_row.setStyleSheet("background:transparent; border:none;")
        tf_lay = QHBoxLayout(self._tour_footer_row)
        tf_lay.setContentsMargins(0, 0, 0, 0)
        self.lbl_tour_note = QLabel("示例为内置演示，实际效果以所用 AI 模型为准。")
        self.lbl_tour_note.setStyleSheet("color:#94a3b8; font-size:11px; background:transparent; border:none;")
        tf_lay.addWidget(self.lbl_tour_note, 1)
        self.btn_tour_skip_inline = QPushButton("")
        self.btn_tour_skip_inline.setVisible(False)
        tf_lay.addWidget(self.btn_tour_skip_inline)
        dcs_v.addWidget(self._tour_footer_row)

        self.canvas_view.viewport().installEventFilter(self)

        # Quiet Zelda-style "ground glints" shown ONLY on an empty non-demo canvas (auto-hides on first item)
        self._empty_spark_dismissed = False
        self.empty_spark_bar = QFrame()
        self.empty_spark_bar.setStyleSheet(
            "QFrame { background:#f8fafc; border-top:1px solid #e2e8f0; }"
            "QPushButton { background:#ffffff; color:#334155; border:1px solid #cbd5e1; "
            "border-radius:12px; padding:4px 11px; font-size:11.5px; }"
            "QPushButton:hover { background:#eff6ff; color:#1d4ed8; border-color:#93c5fd; }"
        )
        self.empty_spark_bar.setVisible(False)
        sp_lay = QHBoxLayout(self.empty_spark_bar)
        sp_lay.setContentsMargins(12, 5, 12, 5)
        sp_lay.setSpacing(8)
        lbl_sp = QLabel("随手试试：")
        lbl_sp.setStyleSheet("color:#64748b; font-size:11.5px; border:none; background:transparent;")
        sp_lay.addWidget(lbl_sp)
        btn_sp_snip = QPushButton("✨ 把文献截图转成 ChemDraw 结构")
        btn_sp_snip.setCursor(Qt.CursorShape.PointingHandCursor)
        btn_sp_snip.clicked.connect(self._act_screenshot_to_vector)
        btn_sp_bat = QPushButton("✨ 放个带电极和隔膜的锂电池剖面")
        btn_sp_bat.setCursor(Qt.CursorShape.PointingHandCursor)
        btn_sp_bat.clicked.connect(lambda: self._act_insert_materials_motif("battery_cell", "锂电池剖面"))
        btn_sp_stoich = QPushButton("✨ 随口让 AI 算含缩写的实验投料表")
        btn_sp_stoich.setCursor(Qt.CursorShape.PointingHandCursor)
        btn_sp_stoich.clicked.connect(self._act_copy_stoich_spark)
        btn_sp_close = QPushButton("×")
        btn_sp_close.setFixedWidth(24)
        btn_sp_close.setStyleSheet("border:none; background:transparent; color:#94a3b8; font-size:13px;")
        btn_sp_close.clicked.connect(self._dismiss_empty_spark)
        sp_lay.addWidget(btn_sp_snip)
        sp_lay.addWidget(btn_sp_bat)
        sp_lay.addWidget(btn_sp_stoich)
        sp_lay.addStretch(1)
        sp_lay.addWidget(btn_sp_close)
        center_lay.addWidget(self.empty_spark_bar)

        self.teach_bar = QFrame()
        self.teach_bar.setStyleSheet("QFrame { background:#0f172a; } QLabel { color:#f8fafc; font-size:12px; }")
        self.teach_bar.setVisible(False)
        t_lay = QHBoxLayout(self.teach_bar)
        t_lay.setContentsMargins(16, 6, 16, 6)
        self.lbl_teach = QLabel("你刚才手动微调了 1 处，要让 AI 以后都按这个习惯画吗？")
        t_lay.addWidget(self.lbl_teach)
        t_lay.addStretch()
        btn_teach = QPushButton("教给 AI")
        btn_teach.setObjectName("primaryBtn")
        btn_teach.clicked.connect(self._open_teach_dialog)
        btn_dismiss = QPushButton("暂不提醒")
        btn_dismiss.setStyleSheet("background:transparent;color:#94a3b8;border:none;")
        btn_dismiss.clicked.connect(self._dismiss_teach_bar)
        t_lay.addWidget(btn_teach)
        t_lay.addWidget(btn_dismiss)
        center_lay.addWidget(self.teach_bar)

        # Zero-pixel when closed: live mechanism playback & reveal frame bar
        self.frame_bar = QFrame()
        self.frame_bar.setStyleSheet(
            "QFrame { background:#f8fafc; border-top:1px solid #cbd5e1; } "
            "QLabel { color:#334155; font-size:12px; }"
        )
        self.frame_bar.setVisible(False)
        fb_outer = QVBoxLayout(self.frame_bar)
        fb_outer.setContentsMargins(12, 6, 12, 6)
        fb_outer.setSpacing(5)

        self.lbl_demo_caption = QLabel("提示：点击「上一步 / 下一步 / 自动播放」逐步观看反应机理，或选中元素编排出现顺序。")
        self.lbl_demo_caption.setWordWrap(True)
        self.lbl_demo_caption.setStyleSheet(
            "background:#eff6ff; color:#1e3a8a; border:1px solid #bfdbfe; border-radius:6px; padding:6px 10px; font-size:12px;"
        )
        fb_outer.addWidget(self.lbl_demo_caption)

        fb_lay = QHBoxLayout()
        fb_lay.setContentsMargins(0, 0, 0, 0)
        fb_lay.setSpacing(6)

        self.btn_demo_prev = QPushButton("◀ 上一步")
        self.btn_demo_prev.setObjectName("topOutline")
        self.btn_demo_prev.clicked.connect(self._act_demo_prev_step)
        fb_lay.addWidget(self.btn_demo_prev)

        self.btn_demo_next = QPushButton("下一步 ▶")
        self.btn_demo_next.setObjectName("primaryBtn")
        self.btn_demo_next.clicked.connect(self._act_demo_next_step)
        fb_lay.addWidget(self.btn_demo_next)

        self.btn_demo_play = QPushButton("▶ 自动播放")
        self.btn_demo_play.setObjectName("topOutline")
        self.btn_demo_play.setCheckable(True)
        self.btn_demo_play.toggled.connect(self._act_demo_toggle_play)
        fb_lay.addWidget(self.btn_demo_play)

        self.btn_demo_all = QPushButton("显示全部")
        self.btn_demo_all.setObjectName("topOutline")
        self.btn_demo_all.clicked.connect(lambda: self._set_demo_preview_step(0))
        fb_lay.addWidget(self.btn_demo_all)

        fb_lay.addSpacing(8)
        self.lbl_frame_preview = QLabel("预演：全部显示")
        fb_lay.addWidget(self.lbl_frame_preview)
        self.sld_frame_preview = QSlider(Qt.Orientation.Horizontal)
        self.sld_frame_preview.setRange(0, 4)
        self.sld_frame_preview.setValue(0)
        self.sld_frame_preview.setFixedWidth(110)
        self.sld_frame_preview.valueChanged.connect(self._on_frame_preview_changed)
        fb_lay.addWidget(self.sld_frame_preview)

        fb_lay.addSpacing(10)
        fb_lay.addWidget(QLabel("编排："))
        for lbl_s, val_s in (("常驻", 0), ("第1步", 1), ("第2步", 2), ("第3步", 3), ("第4步", 4)):
            bs = QPushButton(lbl_s)
            bs.setObjectName("topOutline")
            bs.clicked.connect(lambda _=False, v=val_s: self._act_set_frame_step_selected(v))
            fb_lay.addWidget(bs)
        fb_lay.addStretch()
        b_exp_frames = QPushButton("导出递进 PPT…")
        b_exp_frames.setObjectName("topOutline")
        b_exp_frames.clicked.connect(self._act_export_frame_sequence)
        fb_lay.addWidget(b_exp_frames)
        fb_outer.addLayout(fb_lay)

        self._demo_play_timer = QTimer(self)
        self._demo_play_timer.setInterval(2400)
        self._demo_play_timer.timeout.connect(self._on_demo_play_tick)
        self._demo_max_step = 4
        self._last_synced_demo_sig: Tuple[Any, ...] = ()

        center_lay.addWidget(self.frame_bar)

        body_lay.addWidget(center_w, 1)

        self.right_drawer = self._build_right_drawer()
        self.right_drawer.setVisible(False)
        body_lay.addWidget(self.right_drawer)

        root_lay.addWidget(body, 1)
        self.setCentralWidget(root)

        # Bottom ChemDraw-style live chemical analysis, clickable physical audit button & subtle view controls
        self.btn_conflict_alert = QPushButton("")
        self.btn_conflict_alert.setCheckable(True)
        self.btn_conflict_alert.setChecked(False)
        self.btn_conflict_alert.setToolTip("点击在画布上显示或隐藏重叠区域定位框（默认关闭，保持画布干净）")
        self.btn_conflict_alert.setStyleSheet(
            "QPushButton { color:#b45309; background:#fefce8; border:1px solid #fde68a; border-radius:10px; font-size:11px; font-weight:600; padding:2px 9px; }"
            "QPushButton:hover { background:#fef9c3; }"
            "QPushButton:checked { background:#f59e0b; color:#ffffff; border-color:#d97706; }"
        )
        self.btn_conflict_alert.setVisible(False)
        self.btn_conflict_alert.toggled.connect(self._act_toggle_conflict_boxes)

        self.btn_audit_alert = QPushButton("")
        self.btn_audit_alert.setStyleSheet(
            "QPushButton { color:#b45309; background:#fff7ed; border:1px solid #fed7aa; border-radius:10px; font-size:11px; font-weight:700; padding:2px 9px; }"
            "QPushButton:hover { background:#ffedd5; }"
        )
        self.btn_audit_alert.setVisible(False)
        self.btn_audit_alert.clicked.connect(self._act_show_physical_audit)
        self.lbl_valence_warn = QLabel("")
        self.lbl_valence_warn.setStyleSheet("color:#dc2626; font-size:12px; font-weight:700; padding:0 8px;")
        self.lbl_valence_warn.setVisible(False)
        self.lbl_analysis = QLabel("")
        self.lbl_analysis.setStyleSheet("color:#1e293b; font-size:12px; padding:0 10px; font-weight:500;")
        self.btn_copy_hrms = QPushButton("复制 HRMS")
        self.btn_copy_hrms.setObjectName("topGhost")
        self.btn_copy_hrms.setVisible(False)
        self.btn_copy_hrms.clicked.connect(lambda: QApplication.clipboard().setText(self._last_analysis_text))

        self.btn_toggle_obj_bar = QPushButton("排版栏")
        self.btn_toggle_obj_bar.setObjectName("topGhost")
        self.btn_toggle_obj_bar.setCheckable(True)
        self.btn_toggle_obj_bar.setChecked(self._pin_object_bar)
        self.btn_toggle_obj_bar.setToolTip("显示或隐藏 ChemDraw 风格对齐与排版快捷栏（关掉时仅在选中对象后自动浮现）")
        self.btn_toggle_obj_bar.toggled.connect(self._act_toggle_object_bar)

        self.btn_paper_ruler = QPushButton("真纸尺")
        self.btn_paper_ruler.setObjectName("topGhost")
        self.btn_paper_ruler.setCheckable(True)
        self.btn_paper_ruler.setToolTip("显示 A4 15cm / 16:9 投影真实幅宽与缩印最小字号")
        self.btn_paper_ruler.toggled.connect(self._act_toggle_paper_ruler)

        self.btn_frame_mode = QPushButton("演示分步")
        self.btn_frame_mode.setObjectName("topGhost")
        self.btn_frame_mode.setCheckable(True)
        self.btn_frame_mode.setToolTip("开启同画布零抖动逐帧拆页（PDF 式伪动画）")
        self.btn_frame_mode.toggled.connect(self._act_toggle_frame_bar)

        self.btn_grid = QPushButton("网格")
        self.btn_grid.setObjectName("topGhost")
        self.btn_grid.setCheckable(True)
        self.btn_grid.setToolTip("显示或隐藏对齐参考网格")
        self.btn_grid.clicked.connect(self._act_toggle_grid)

        self.statusBar().addPermanentWidget(self.btn_conflict_alert)
        self.statusBar().addPermanentWidget(self.btn_audit_alert)
        self.statusBar().addPermanentWidget(self.lbl_valence_warn)
        self.statusBar().addPermanentWidget(self.lbl_analysis)
        self.statusBar().addPermanentWidget(self.btn_copy_hrms)
        self.statusBar().addPermanentWidget(self.btn_paper_ruler)
        self.statusBar().addPermanentWidget(self.btn_frame_mode)
        self.statusBar().addPermanentWidget(self.btn_toggle_obj_bar)
        self.statusBar().addPermanentWidget(self.btn_grid)
        self.btn_zoom_pct = QPushButton("100%")
        self.btn_zoom_pct.setObjectName("topGhost")
        self.btn_zoom_pct.setToolTip("点击恢复 100% 比例（Ctrl + 滚轮缩放，直接滚轮上下翻页，Shift + 滚轮左右移动）")
        self.btn_zoom_pct.clicked.connect(lambda: self.canvas_view.zoom_to_100())
        self.canvas_view.zoomChanged.connect(lambda sc: self.btn_zoom_pct.setText(f"{int(round(sc * 100))}%"))

        for z_txt, z_slot in (
            ("−", lambda: self.canvas_view.zoom_by(1.0 / 1.18)),
        ):
            zb = QPushButton(z_txt)
            zb.setObjectName("topGhost")
            zb.clicked.connect(z_slot)
            self.statusBar().addPermanentWidget(zb)
        self.statusBar().addPermanentWidget(self.btn_zoom_pct)
        for z_txt, z_slot in (
            ("+", lambda: self.canvas_view.zoom_by(1.18)),
            ("适宽", lambda: self.canvas_view.fit_to_width()),
            ("全览", lambda: self.canvas_view.fit_to_window(prefer_width_for_tall=False)),
        ):
            zb = QPushButton(z_txt)
            zb.setObjectName("topGhost")
            zb.clicked.connect(z_slot)
            self.statusBar().addPermanentWidget(zb)

        self._install_shortcuts()
        self._build_floating_docks()
        self._setup_system_tray()
        self._select_tool("select")

        self.ipcStepReceived.connect(self._handle_ipc_step)
        self.ipcSwitchDocReceived.connect(self._handle_ipc_switch_doc)
        self.ipcDocSavedReceived.connect(self._handle_ipc_doc_saved)
        self.ipcShowWindowReceived.connect(self._bring_to_front)
        self.ipcShutdownReceived.connect(self._quit_app)
        self._ipc = DesktopIPCServer(self._on_ipc_message, home=self.state.home)
        self._ipc.start(self.state.doc_path)

        self._watch_timer = QTimer(self)
        self._watch_timer.setInterval(850)
        self._watch_timer.timeout.connect(self._poll_file_change)
        self._watch_timer.start()

        self.canvas_view.reload_from_state(fit=True)
        self._refresh_ui_state()
        QTimer.singleShot(350, self._maybe_show_first_run_welcome)

    # ---- Full Native ChemDraw-Class Menu Bar ----

    def _build_menubar(self) -> None:
        mb = self.menuBar()

        m_file = mb.addMenu("文件(&F)")
        m_file.addAction("新建图纸…", self._act_new, QKeySequence.StandardKey.New)
        m_file.addAction("打开 (.csmith.json / .cdx / .cdxml)…", self._act_open, QKeySequence.StandardKey.Open)
        m_file.addSeparator()
        m_file.addAction("导出高清图片 (PNG，白底 300 DPI)…", lambda: self._act_export_as("png", dpi=300, transparent=False))
        m_file.addAction("导出透明底图片 (PNG，适合 PPT 600 DPI)…", lambda: self._act_export_as("png", dpi=600, transparent=True))
        m_file.addAction("导出高清图片 (JPG，300 DPI)…", lambda: self._act_export_as("jpg", dpi=300, transparent=False))
        m_file.addAction("导出无损矢量图 (SVG)…", lambda: self._act_export_as("svg"))
        m_file.addAction("另存为 ChemDraw 文件 (.cdx)…", lambda: self._act_export_as("cdx"))
        m_file.addAction("导出安全裁白高清图（防 Word 跨页白海）…", self._act_export_safe_crop)
        m_file.addAction("导出为可编辑 PPT 图册 (.pptx)…", lambda: self._act_export_office("pptx"))
        m_file.addAction("导出为可编辑 Word 图册 (.docx，安全裁白锁宽)…", lambda: self._act_export_office("docx"))
        m_file.addAction("导入工业化学格式 (.mol / .sdf / InChI)…", self._act_import_mol_sdf)
        m_file.addAction("导出为工业标准 .mol / .sdf (V2000/V3000)…", self._act_export_mol_sdf)
        m_pub = m_file.addMenu("期刊投稿专供格式（600 DPI / 矢量）")
        m_pub.addAction("投稿无损高清 TIFF (600 DPI, LZW)…", lambda: self._act_export_pub("tiff"))
        m_pub.addAction("投稿无损矢量 PDF (.pdf)…", lambda: self._act_export_pub("pdf"))
        m_pub.addAction("投稿无损矢量 EPS (.eps)…", lambda: self._act_export_pub("eps"))
        m_file.addAction("一键导出全套文件 (CDX + PNG + SVG)", self._act_export)
        m_file.addAction("多页文档管理（增删切换页面 / 导出多页 PDF）…", self._act_open_pages_dialog)
        m_file.addSeparator()
        m_file.addAction("在 ChemDraw 中打开当前图", self._act_open_in_chemdraw)
        m_file.addSeparator()
        m_book = m_file.addMenu("当前画册（整套论文 / 汇报图集）")
        m_book.addAction("3 秒吸管：从满意的图或旧 PPT 吸取画风锁…", self._act_sample_book_style)
        m_book.addAction("全册一致性体检墙（对比尺码 / 字号 / 色板）…", self._act_open_book_audit_wall)
        m_book.addAction("全册查找并同步改词 / 改实验数据…", self._act_open_book_term_sync)
        m_book.addSeparator()
        m_book.addAction("将当前图标记为「本图特例」（允许特殊配色/尺码）", self._act_mark_doc_override)
        m_book.addAction("将当前图一键恢复为画册统一规范", self._act_reset_doc_to_book_style)
        m_file.addSeparator()
        m_file.addAction("退出 ChemSmith", self._quit_app)

        m_edit = mb.addMenu("编辑(&E)")
        m_edit.addAction("撤销", self._act_undo, QKeySequence.StandardKey.Undo)
        m_edit.addAction("重做", self._act_redo, QKeySequence.StandardKey.Redo)
        m_edit.addSeparator()
        m_edit.addAction("复制进 ChemDraw / PPT", self._act_copy, QKeySequence.StandardKey.Copy)
        m_edit.addAction("复制所选分子为 SMILES (检索用)", self._act_copy_smiles, QKeySequence("Ctrl+Shift+C"))
        m_edit.addAction("复制所选分子为 InChI / InChIKey", self._act_copy_inchi)
        m_edit.addAction("从 ChemDraw 粘贴", self._act_paste, QKeySequence.StandardKey.Paste)
        m_edit.addAction("克隆所选对象", self._act_duplicate, QKeySequence("Ctrl+D"))
        m_edit.addAction("全选", self._act_select_all, QKeySequence.StandardKey.SelectAll)
        m_edit.addAction("删除", self._act_delete_selected, QKeySequence("Delete"))

        m_view = mb.addMenu("视图(&V)")
        m_view.addAction("放大", lambda: self.canvas_view.scale(1.2, 1.2), QKeySequence("Ctrl+="))
        m_view.addAction("缩小", lambda: self.canvas_view.scale(1 / 1.2, 1 / 1.2), QKeySequence("Ctrl+-"))
        m_view.addAction("适应窗口", lambda: self.canvas_view.fit_to_window(), QKeySequence("Ctrl+0"))
        m_view.addSeparator()
        self.act_view_obj_bar = m_view.addAction("显示排版与对齐快捷栏")
        self.act_view_obj_bar.setCheckable(True)
        self.act_view_obj_bar.setChecked(self._pin_object_bar)
        self.act_view_obj_bar.toggled.connect(self._act_toggle_object_bar)
        m_view.addSeparator()
        self.act_dock_analysis = m_view.addAction("分子信息浮窗（分子式 / 分子量 / HRMS）")
        self.act_dock_analysis.setCheckable(True)
        self.act_dock_analysis.toggled.connect(lambda chk: self._toggle_floating_dock("analysis_dock", chk))
        self.act_dock_custom = m_view.addAction("常用工具浮窗（你和 AI 共享定制）")
        self.act_dock_custom.setCheckable(True)
        self.act_dock_custom.toggled.connect(lambda chk: self._toggle_floating_dock("custom_tools_dock", chk))
        self.act_dock_layout = m_view.addAction("对齐与微调浮窗")
        self.act_dock_layout.setCheckable(True)
        self.act_dock_layout.toggled.connect(lambda chk: self._toggle_floating_dock("layout_micro_dock", chk))
        self.act_dock_props = m_view.addAction("元素属性浮窗（尺寸 / 线宽 / 颜色 / 箭头 / 拆散）")
        self.act_dock_props.setCheckable(True)
        self.act_dock_props.toggled.connect(lambda chk: self._toggle_floating_dock("element_props_dock", chk))
        m_view.addAction("自定义常用工具…", self._act_customize_toolbar_dialog)
        m_view.addSeparator()
        m_view.addAction("放大画布", lambda: self.canvas_view.zoom_by(1.18), QKeySequence("Ctrl+="))
        m_view.addAction("缩小画布", lambda: self.canvas_view.zoom_by(1.0 / 1.18), QKeySequence("Ctrl+-"))
        m_view.addAction("100% 实际比例", lambda: self.canvas_view.zoom_to_100(), QKeySequence("Ctrl+1"))
        m_view.addAction("适应页面宽度（长页顶部阅读）", lambda: self.canvas_view.fit_to_width())
        m_view.addAction("整页全览", lambda: self.canvas_view.fit_to_window(prefer_width_for_tall=False), QKeySequence("Ctrl+0"))
        m_page_grid = m_view.addMenu("页面与超大画板（多页拼接）")
        for pg_lbl, pg_c, pg_r, pg_w, pg_h in (
            ("自动扩展画布（默认）", 0, 0, 595.0, 842.0),
            ("单页 A4（595 × 842 pt）", 1, 1, 595.0, 842.0),
            ("纵向 2 页长卷（1 × 2 A4）", 1, 2, 595.0, 842.0),
            ("纵向 3 页长卷（1 × 3 A4）", 1, 3, 595.0, 842.0),
            ("纵向 5 页实验记录（1 × 5 A4）", 1, 5, 595.0, 842.0),
            ("超大拼接画板（2 × 2 A4 海报）", 2, 2, 595.0, 842.0),
            ("超宽路线长卷（3 × 2 A4）", 3, 2, 595.0, 842.0),
            ("16:9 汇报宽屏（960 × 540 pt）", 1, 1, 960.0, 540.0),
        ):
            m_page_grid.addAction(pg_lbl).triggered.connect(
                lambda _=False, cc=pg_c, rr=pg_r, pw=pg_w, ph=pg_h, lb=pg_lbl: self._act_set_page_grid(cc, rr, pw, ph, lb)
            )
        m_page_grid.addSeparator()
        m_page_grid.addAction("自定义拼接页数（列 × 行）…", self._act_custom_page_grid_dialog)
        m_view.addAction("切换对齐参考网格", self._act_toggle_grid_menu)
        m_view.addAction("图层管理（显隐 / 锁定结构、注释、高亮与图表层）…", self._act_open_layers_dialog)
        m_view.addAction("展开 / 收起全学科模板库", self._toggle_gallery_panel)
        m_sty = m_view.addMenu("切换 14 套期刊 / 汇报官方样式表（整图等比缩放）")
        from .stylesheets import list_stylesheets

        for sh in list_stylesheets():
            m_sty.addAction(sh["name"]).triggered.connect(
                lambda _=False, sid=sh["id"], sname=sh["name"]: self._act_apply_stylesheet(sid, sname)
            )

        m_obj = mb.addMenu("对象与排版(&O)")
        m_al = m_obj.addMenu("精准对齐（ChemDraw 级 10 模式）")
        for al_lbl, al_k in (
            ("左边缘对齐", "left"),
            ("右边缘对齐", "right"),
            ("水平中轴对齐", "center_x"),
            ("顶边缘对齐", "top"),
            ("底边缘对齐", "bottom"),
            ("垂直中轴对齐", "center_y"),
            ("按分子主环质心水平齐平（化学推荐）", "ring_center_y"),
            ("按分子主环质心竖直齐平", "ring_center_x"),
            ("锁定反应箭头水平基线", "arrow_baseline"),
            ("按文字底部基线齐平", "text_baseline"),
        ):
            m_al.addAction(al_lbl).triggered.connect(lambda _=False, ak=al_k, alb=al_lbl: self._act_align_pro(ak, alb))
        m_dist = m_obj.addMenu("等距分布与网格规整")
        for ds_lbl, ds_k in (
            ("水平净间距完全均分（自动忽略胖瘦差）", "horiz_gaps"),
            ("垂直净间距完全均分", "vert_gaps"),
            ("水平中心等距分布", "horiz_centers"),
            ("垂直中心等距分布", "vert_centers"),
        ):
            m_dist.addAction(ds_lbl).triggered.connect(lambda _=False, dk=ds_k, dlb=ds_lbl: self._act_distribute_pro(dk, dlb))
        m_dist.addSeparator()
        m_dist.addAction("一键按列规整成论文网格矩阵…", self._act_align_grid_pro)
        m_obj.addAction("磁吸连接 / 贴合所选两对象的顶点…", self._act_snap_attach_selected)
        m_obj.addAction("同族分子公共骨架（MCS）对齐", self._act_align_scaffold)
        m_obj.addAction("跨分子指定局部环 / 公共骨架精确对齐…", self._act_align_substructure_dialog)
        m_obj.addAction("一键规整整条反应式（自动伸长箭头与对齐）", self._act_cleanup_reaction, QKeySequence("Ctrl+Shift+X"))
        m_obj.addAction("向右递进派生下一步反应产物", self._act_derive_reaction_step, QKeySequence("Ctrl+Right"))
        m_obj.addSeparator()
        m_obj.addAction("向左旋转 15°", lambda: self._act_rotate_selected(-15.0))
        m_obj.addAction("向右旋转 15°", lambda: self._act_rotate_selected(15.0))
        m_obj.addAction("水平翻转", self._act_flip_h_selected)
        m_obj.addAction("垂直翻转", self._act_flip_v_selected)
        m_obj.addAction("套过渡态括号 [ ]‡", lambda: self._act_wrap_selected("ts"))
        m_obj.addAction("套分组标题框", lambda: self._act_wrap_selected("broken_frame"))
        m_obj.addAction("重新贴合外框", self._act_refit)
        m_obj.addSeparator()
        m_obj.addAction("一键自动避障（推开压字与重叠，严守锁定项）", self._act_auto_reflow)
        m_obj.addAction("连锁顺推所选对象右侧反应链", self._act_ripple_selected)
        m_obj.addAction("套索自由圈选局部对象", lambda: self._select_tool("lasso"))
        m_obj.addAction("聚焦微调选中对象（临时锁死其余部分 / 再次点击解除）", self._act_toggle_focus_fence)
        m_obj.addAction("把刚才的手动对齐/改色示范复用到选中对象", self._act_apply_last_demo)
        m_obj.addAction("全图化合物自动编号重排 (1, 2, 3… / 3a, 3b…)", self._act_renumber_compounds)
        m_obj.addSeparator()
        m_obj.addAction("编组所选对象", self._act_group_selected, QKeySequence("Ctrl+G"))
        m_obj.addAction("解除编组", self._act_ungroup_selected, QKeySequence("Ctrl+Shift+G"))
        m_obj.addAction("置于顶层", lambda: self._act_reorder_z("front"))
        m_obj.addAction("置于底层", lambda: self._act_reorder_z("back"))

        m_str = mb.addMenu("结构与计算(&S)")
        m_str.addAction("规整结构（自动保留椅式 / 3D 模板）", lambda: self._act_clean_selected(enforce_chair=False), QKeySequence("Ctrl+Shift+K"))
        m_str.addAction("扶正为标准糖环椅式并规整", lambda: self._act_clean_selected(enforce_chair=True))
        m_str.addSeparator()
        m_str.addAction("全屏框选截屏识图…", self._act_screenshot_to_vector, QKeySequence("Ctrl+Shift+S"))
        m_str.addAction("从本地图片文件转矢量…", self._act_pick_image_to_vector)
        m_str.addAction("插入正式实验图 / 核磁谱图（自动去黑底随图导出）…", self._act_insert_formal_image)
        m_str.addAction("插入规范文献角标（斜体刊名 + 加粗年份）…", self._act_insert_citation)
        m_str.addSeparator()
        m_str.addAction("输入化学结构 / 化学名 / 多肽序列…", self._act_open_generator, QKeySequence("Ctrl+Shift+N"))
        m_str.addAction("生成所选分子英文化学名 (IUPAC)…", self._act_show_iupac_selected)
        m_str.addAction("按基团语义局部着色 / 加粗 / 柔光高亮…", self._act_style_substructure_selected)
        m_str.addAction("从带 R 基团母核一键展开底物表…", self._act_enumerate_r_groups)
        m_str.addAction("查看分子性质与 4 位小数 HRMS…", self._act_open_hrms, QKeySequence("Ctrl+I"))
        m_str.addAction("理论元素分析 (Anal. Calcd，复制 SI 表征语句)…", self._act_show_elemental_analysis)
        m_str.addAction("从当前画布反应式一键生成实验投料表…", self._act_show_reaction_stoich_table)
        m_str.addAction("课题组试剂库存（X-MOL / Excel 导入与查柜位）…", self._act_open_reagent_inventory)
        m_str.addAction("交互式元素周期表（118 号元素，点选即画）…", self._act_open_periodic_table, QKeySequence("Ctrl+Shift+P"))
        m_str.addAction("管理个人 / 课题组自定义化学缩写词典…", self._act_open_custom_nicknames)
        m_str.addAction("整图化学结构与条件批量查找替换…", self._act_batch_replace_dialog, QKeySequence("Ctrl+H"))
        m_str.addAction("合并所选两个分子为一个大分子", self._act_join_selected_mols)
        m_str.addAction("离线 Chem3D：生成 3D 优化构象透视图 / 导出 .xyz…", self._act_chem3d_dialog)
        m_str.addAction("导入单晶 .cif / .pdb 文件转出版级 ORTEP / 球棍图…", self._act_import_cif_pdb_dialog)
        m_str.addAction("绘制所选分子 HRMS 高分辨质谱同位素峰簇图…", self._act_hrms_isotope_plot_selected)
        m_str.addAction("绘制 TLC 薄层色谱板（按 Rf 值精确成图）…", self._act_tlc_plate_dialog)
        m_str.addAction("开启所选分子 3D 深度雾化透视", lambda: self._act_depth_fade_selected(reset=False))
        m_str.addAction("关闭 3D 深度雾化透视（还原全黑）", lambda: self._act_depth_fade_selected(reset=True))
        m_str.addAction("标注所选分子增强立体化学 (abs / &1 / or1 / (±))…", self._act_stereo_group_dialog)
        m_str.addAction("自动标定所选分子手性 (R)/(S) 与双键 (E)/(Z)", self._act_annotate_cip_selected)
        m_str.addAction("全项结构质量体检 (Check Structure)…", self._act_check_structure_full)
        m_str.addAction("反应质量守恒与原子经济性检查 (AE %)…", self._act_audit_reaction_balance)
        m_str.addAction("生成当前画布「零幻觉化学事实卡」（分子式 / HRMS / SI 引文）…", self._act_show_ground_knowledge)
        m_str.addAction("检验当前图导出 ChemDraw (.cdx / .cdxml) 无损保真度…", self._act_verify_cdx_roundtrip)
        m_str.addAction("药物化学理化与成药性面板 (cLogP / tPSA / QED / Lipinski / InChIKey)…", self._act_show_chem_properties)
        m_str.addAction("反应自动原子映射（红标断键 / 蓝标新成键）", self._act_map_reaction_changes)
        m_str.addAction("生成核酸 (DNA / RNA) 或修饰 / 环肽…", self._act_build_biopolymer)
        m_str.addAction("连续锯齿碳链拖拽画笔", lambda: self._select_tool("chain"))
        m_str.addAction("实验投料与当量计算器…", self._act_open_stoich)
        m_str.addSeparator()
        m_str.addAction("显式写出末端甲基 (Me)", self._act_terminal_me_selected)
        m_str.addAction("套高分子重复括号 [ ]n", self._act_polymer_bracket_selected)
        m_str.addAction("标为失败（置灰）", self._act_dim_selected)

        m_tpl = mb.addMenu("模板库(&T)")
        m_tpl.addAction("我的个人素材库（管理 / 贴入图片、抠图、PPT、CDX）…", self._act_open_asset_vault)
        m_tpl.addAction("收录本地图片 / 截屏 / 抠图到我的素材库…", self._act_add_image_to_vault)
        m_tpl.addAction("图片一键去白底转透明 PNG（防误抠内部）并收录素材库…", self._act_remove_bg_and_add_vault)
        m_tpl.addAction("收藏当前画布选中项到我的素材库…", self._act_save_selected_to_vault)
        m_tpl.addSeparator()
        m_sp = m_tpl.addMenu("顶刊空间形态与图表（告别电子云硬拼）")
        for s_lbl, s_k, s_col in (
            ("手性催化口袋 / 酶结合腔", "pocket", "#0D9488"),
            ("立体位阻屏蔽墙", "steric_wall", "#F59E0B"),
            ("配体立体锥角扇形", "cone", "#6366F1"),
            ("固体载体 / Au(111) / 电极基底", "surface", "#475569"),
            ("柔边有机云 / 阴影区域", "cloud", "#3B82F6"),
        ):
            m_sp.addAction(s_lbl).triggered.connect(
                lambda _=False, sk=s_k, sc=s_col, sl=s_lbl: self._act_insert_spatial_shape(sk, sc, sl)
            )
        m_sp.addSeparator()
        m_sp.addAction("插入 DFT 自由能台阶剖面图…", self._act_insert_energy_profile)
        m_sp.addAction("插入原生可编辑三线条件筛选表…", self._act_insert_screening_table)
        m_sp.addAction("插入 1D 电位 / BDE / 时间线标尺轴…", self._act_insert_scale_axis)
        m_ico = m_sp.addMenu("插入科研矢量微图标（光 / 电 / 流 / 热）")
        for ic_lbl, ic_k in (
            ("LED 蓝光光源", "led"), ("太阳光", "sun"), ("电化学双电极", "electrodes"),
            ("连续流微反应器", "flow_coil"), ("圆底烧瓶", "flask"), ("氢气/氮气气球", "balloon"),
            ("加热火焰", "flame"), ("低温冰晶", "ice"), ("96 孔高通量板", "plate_96"),
        ):
            m_ico.addAction(ic_lbl).triggered.connect(
                lambda _=False, ik=ic_k, il=ic_lbl: self._act_insert_scientific_icon(ik, il)
            )
        m_bm = m_tpl.addMenu("生化与药化矢量积木（小药丸 / ADC / PROTAC / 膜）")
        for bm_lbl, bm_k in (
            ("双色倾斜小药丸（胶囊）", "pill"),
            ("圆形刻痕药片", "tablet"),
            ("Y 型单克隆抗体（ADC 偶联用）", "antibody"),
            ("带结合凹口靶蛋白 / 受体（PROTAC 用）", "receptor"),
            ("磷脂双分子层细胞膜", "membrane"),
            ("DNA / RNA 双螺旋片段", "dna_helix"),
            ("载药脂质体 / 纳米微球", "liposome"),
            ("双层细胞轮廓（含细胞核）", "cell"),
            ("线粒体矢量简图", "mitochondria"),
            ("精准靶向同心靶心", "bullseye"),
        ):
            m_bm.addAction(bm_lbl).triggered.connect(
                lambda _=False, bk=bm_k, blb=bm_lbl: self._act_insert_biomed_motif(bk, blb)
            )
        m_mat = m_tpl.addMenu("电池 / 无机材料 / 高分子矢量积木（带磁吸锚点）")
        for mat_lbl, mat_k in (
            ("电池正负极剖面示意图（带隔膜与外电路）", "battery_cell"),
            ("电极体相 + SEI / CEI 界面钝化层", "electrode_slab"),
            ("三电极 / 玻璃电解池", "electrochem_cell"),
            ("3D 八面体配位多面体（钙钛矿 / 金属中心）", "octahedron"),
            ("3D 四面体配位多面体（分子筛 / 硅氧）", "tetrahedron"),
            ("核壳金属纳米颗粒 / 量子点微球", "nanoparticle"),
            ("二维层状片层（石墨烯 / MXene / 层状氧化物）", "layered_sheet"),
            ("MOF / 分子筛多孔笼状框架", "porous_cage"),
            ("高分子柔顺主链（可磁吸接端基）", "polymer_chain"),
            ("A-B-A 多色嵌段共聚物主链", "block_copolymer"),
            ("三维交联水凝胶 / 树脂网络", "crosslink_network"),
            ("两亲性高分子自组装胶束", "micelle"),
        ):
            m_mat.addAction(mat_lbl).triggered.connect(
                lambda _=False, mk=mat_k, mlb=mat_lbl: self._act_insert_materials_motif(mk, mlb)
            )
        m_arr = m_tpl.addMenu("反应箭头全家桶与机理常用符号")
        for a_lbl, a_k in (
            ("向右偏向不对称平衡箭头 (K > 1)", "eq_right"),
            ("向左偏向不对称平衡箭头 (K < 1)", "eq_left"),
            ("等长可逆平衡箭头 (⇌)", "eq"),
            ("共振双向箭头 (↔)", "resonance"),
            ("逆合成空心双杆箭头 (⇒)", "retro"),
            ("不反应交叉箭头 (↛)", "no_reaction"),
            ("虚线多步反应箭头", "dashed"),
        ):
            m_arr.addAction(a_lbl).triggered.connect(
                lambda _=False, ak=a_k, alb=a_lbl: self._act_insert_chem_arrow(ak, alb)
            )
        m_arr.addSeparator()
        for sy_lbl, sy_k in (
            ("光照 (hν)", "hv"),
            ("加热 (Δ)", "heat"),
            ("过渡态双剑号 (‡)", "ts"),
            ("电子 (e⁻)", "e_minus"),
            ("氧化 ([O])", "ox"),
            ("还原 ([H])", "red"),
            ("室温 (r.t.)", "rt"),
            ("催化量 (cat.)", "cat"),
        ):
            m_arr.addAction(sy_lbl).triggered.connect(
                lambda _=False, sk=sy_k, slb=sy_lbl: self._act_insert_mech_symbol(sk, slb)
            )
        m_proj = m_tpl.addMenu("立体化学投影（纽曼 / 费歇尔 / 哈沃斯 / ZT 过渡态）")
        m_proj.addAction("插入 Newman 纽曼投影（交叉式）").triggered.connect(
            lambda: self._act_insert_projection({"op": "newman", "front": ["Me", "H", "H"], "back": ["OH", "H", "H"], "conformation": "staggered"}, "Newman 纽曼投影")
        )
        m_proj.addAction("插入 Newman 纽曼投影（重叠式）").triggered.connect(
            lambda: self._act_insert_projection({"op": "newman", "front": ["Me", "H", "H"], "back": ["OH", "H", "H"], "conformation": "eclipsed"}, "Newman 重叠式投影")
        )
        m_proj.addAction("插入 Fischer 费歇尔投影 (D-葡萄糖)").triggered.connect(
            lambda: self._act_insert_projection({"op": "fischer", "preset": "D-glucose"}, "D-葡萄糖 Fischer 投影")
        )
        m_proj.addAction("插入 Fischer 费歇尔投影 (L-丙氨酸)").triggered.connect(
            lambda: self._act_insert_projection({"op": "fischer", "preset": "L-alanine"}, "L-丙氨酸 Fischer 投影")
        )
        m_proj.addAction("插入 Haworth 哈沃斯投影（6 元吡喃糖）").triggered.connect(
            lambda: self._act_insert_projection({"op": "haworth", "ring_size": 6}, "Haworth 6 元吡喃糖投影")
        )
        m_proj.addAction("插入 Haworth 哈沃斯投影（5 元呋喃糖）").triggered.connect(
            lambda: self._act_insert_projection({"op": "haworth", "ring_size": 5}, "Haworth 5 元呋喃糖投影")
        )
        m_proj.addAction("插入 Zimmerman–Traxler 6 元椅式过渡态 [ ]‡").triggered.connect(
            lambda: self._act_insert_projection({"op": "zt_ts", "metal": "Li", "r_enol": "Ph", "r_alpha": "Me", "r_ald": "R"}, "Zimmerman–Traxler 过渡态")
        )
        m_lab = m_tpl.addMenu("化学实验玻璃器皿与装置（12 种带磁吸锚点）")
        for lw_lbl, lw_k in (
            ("单口圆底烧瓶 (RBF)", "rbf"),
            ("三口圆底烧瓶", "three_neck_flask"),
            ("回流冷凝管（可直接磁吸插烧瓶口）", "condenser"),
            ("分液漏斗", "sep_funnel"),
            ("硅胶层析柱", "column"),
            ("布氏漏斗抽滤瓶", "buchner"),
            ("Schlenk 反应瓶/管", "schlenk"),
            ("高压反应釜", "autoclave"),
            ("注射器", "syringe"),
            ("惰性气体手套箱", "glovebox"),
            ("磁力搅拌加热台", "hotplate"),
            ("旋转蒸发仪简图", "rotavap"),
        ):
            m_lab.addAction(lw_lbl).triggered.connect(
                lambda _=False, lk=lw_k, llb=lw_lbl: self._act_insert_labware(lk, llb)
            )
        m_cyc = m_tpl.addMenu("催化循环 / 电化学曲线 / 热力学方框循环")
        m_cyc.addAction("插入纯净单圆心催化循环模板 (Pd 偶联)").triggered.connect(
            lambda: self._act_insert_v088_diagram(
                {
                    "op": "catalytic_cycle",
                    "intermediates": ["Pd(0)L_{n}", "Ar-Pd(II)-Br", "Ar-Pd(II)-R"],
                    "steps": [
                        {"label": "OA", "in": "Ar-Br"},
                        {"label": "TM", "in": "R-B(OH)_{2}"},
                        {"label": "RE", "out": "Ar-R"},
                    ],
                    "title": "Catalytic Cycle",
                },
                "纯净单圆心催化循环",
            )
        )
        m_cyc.addAction("插入电化学循环伏安 (CV) 鸭子曲线").triggered.connect(
            lambda: self._act_insert_v088_diagram(
                {"op": "cv_curve", "e_ox": 0.45, "e_red": 0.35, "reversible": True, "title": "CV (100 mV/s)"},
                "电化学 CV 曲线",
            )
        )
        m_cyc.addAction("插入电池恒流充放电 (GCD) 平台曲线").triggered.connect(
            lambda: self._act_insert_v088_diagram(
                {"op": "gcd_curve", "charge_plateau": 3.80, "discharge_plateau": 3.60, "capacity_max": 180.0, "title": "GCD (0.5 C)"},
                "电池 GCD 充放电曲线",
            )
        )
        m_cyc.addAction("插入热力学方框循环 (PCET / Born–Haber)").triggered.connect(
            lambda: self._act_insert_v088_diagram(
                {
                    "op": "thermo_cycle",
                    "top_left": "ArOH",
                    "top_right": "ArO^{-} + H^{+}",
                    "bottom_left": "ArOH^{.+}",
                    "bottom_right": "ArO^{.}",
                    "top_label": "pK_{a}",
                    "left_label": "E^{\\circ}_{1}",
                    "right_label": "E^{\\circ}_{2}",
                    "bottom_label": "pK_{a}'",
                    "diag_label": "BDE",
                    "title": "PCET Square Scheme",
                },
                "热力学方框循环",
            )
        )
        m_spec = m_tpl.addMenu("实验谱图、色谱与 2D 药化作用图")
        m_spec.addAction("插入手性 HPLC 色谱双峰图 (ee %)…").triggered.connect(self._act_insert_hplc_dialog)
        m_spec.addAction("插入 IR 红外光谱（4000 → 400 cm⁻¹ 透射率）").triggered.connect(
            lambda: self._act_insert_v088_diagram({"op": "spectrum_plot", "kind": "ir", "title": "FT-IR"}, "IR 红外光谱图")
        )
        m_spec.addAction("插入 UV-Vis 紫外可见吸收光谱").triggered.connect(
            lambda: self._act_insert_v088_diagram({"op": "spectrum_plot", "kind": "uv_vis", "title": "UV-Vis"}, "UV-Vis 光谱图")
        )
        m_spec.addAction("从 CSV / TXT 实验数据直接导入矢量光谱…").triggered.connect(self._act_import_spectrum_csv_dialog)
        m_spec.addSeparator()
        m_spec.addAction("为所选分子生成 2D 蛋白-配体作用图 (LigPlot / MOE)").triggered.connect(self._act_insert_ligplot_selected)
        m_spec.addAction("插入环肽 / 二硫键 / HELM 宏环多肽…").triggered.connect(self._act_insert_cyclic_peptide_dialog)
        m_tpl.addSeparator()
        for d_key, d_title, _ in TEMPLATE_DISCIPLINES:
            m_tpl.addAction(d_title).triggered.connect(lambda _=False, k=d_key: self._open_discipline_gallery(k))

        m_ai = mb.addMenu("AI 协作(&A)")
        m_ai.addAction("打开 AI 协作侧边栏（待办与红笔）", lambda: self._toggle_right_drawer(0))
        m_ai.addAction("管理 AI 已记住的画风", lambda: self._toggle_right_drawer(1))
        m_ai.addSeparator()
        m_ai.addAction("切换图纸…", self._open_session_menu)
        m_ai.addAction("拿起红笔圈改给 AI (R)", lambda: self._select_tool("redpen"))
        m_ai.addAction("把刚才的微调教给 AI…", self._open_teach_dialog)
        m_ai.addSeparator()
        m_ai.addAction("导出课题组一键分享包 (.csmith-pack，含缩写 / 素材 / 画风)…", self._act_export_team_pack)
        m_ai.addAction("导入同门分享的课题组配置包 (.csmith-pack)…", self._act_import_team_pack)

        m_hlp = mb.addMenu("帮助(&H)")
        m_hlp.addAction("重播 15 秒新手引导演示", self._start_live_demo)
        m_hlp.addAction("连接本机 AI 助手（DSH / Cursor / Claude / 反重力）…", self._act_reintegrate_ai_hosts)
        m_hlp.addAction("让我的 AI 现场教我 2 分钟上手…", self._act_open_welcome_onboarding)
        m_hlp.addSeparator()
        m_hlp.addAction("高级：配置直连视觉识图 API Key…", self._act_open_vision_settings)

    # ---- Top Row 1: Ultra-Clean Primary Bar (7 obvious actions, zero clutter) ----

    def _build_top_row1(self) -> QFrame:
        bar = QFrame()
        bar.setObjectName("topRow1")
        bar.setFixedHeight(44)
        lay = QHBoxLayout(bar)
        lay.setContentsMargins(10, 0, 10, 0)
        lay.setSpacing(6)

        logo = QLabel()
        logo.setPixmap(self._app_icon.pixmap(22, 22))
        lay.addWidget(logo)

        self.btn_session_pill = QPushButton("● 加载中…")
        self.btn_session_pill.setObjectName("sessionPill")
        self.btn_session_pill.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_session_pill.setToolTip("点击看图切换其他图纸、给图纸起中文名或新建空白画布")
        self.btn_session_pill.clicked.connect(self._open_session_menu)
        lay.addWidget(self.btn_session_pill)

        lay.addSpacing(2)
        for txt, slot, tip in (
            ("撤销", self._act_undo, "撤销上一步 (Ctrl+Z)"),
            ("重做", self._act_redo, "重做 (Ctrl+Y)"),
        ):
            b = QPushButton(txt)
            b.setObjectName("topGhost")
            b.setToolTip(tip)
            b.clicked.connect(slot)
            lay.addWidget(b)

        self._add_vsep(lay)

        for txt, slot, tip in (
            ("截屏识图", self._act_screenshot_to_vector, "全屏框选文献里的反应或分子，新开画布交给 AI 还原为矢量 (Ctrl+Shift+S)"),
            ("输入结构", self._act_open_generator, "输入 SMILES、多肽序列（如 Ala-Gly-Phe-Ser）或常见骨架名一键生成 (Ctrl+Shift+N)"),
        ):
            b = QPushButton(txt)
            b.setObjectName("topOutline")
            b.setToolTip(tip)
            b.setCursor(Qt.CursorShape.PointingHandCursor)
            b.clicked.connect(slot)
            lay.addWidget(b)

        self.cb_preset = QComboBox()
        self.cb_preset.setObjectName("topCombo")
        for lbl, key in PRESET_CHOICES:
            self.cb_preset.addItem(lbl, key)
        self.cb_preset.setToolTip("切换论文 / 期刊 / PPT 版面样式（自动等比缩放键长与字号）")
        self.cb_preset.currentIndexChanged.connect(self._on_preset_combo_changed)
        lay.addWidget(self.cb_preset)

        lay.addStretch()

        b_cp = QPushButton("复制进 ChemDraw / PPT")
        b_cp.setObjectName("topPrimary")
        b_cp.setCursor(Qt.CursorShape.PointingHandCursor)
        b_cp.setToolTip("复制当前结构或图纸，可直接 Ctrl+V 贴进 ChemDraw 或 PPT (Ctrl+C)")
        b_cp.clicked.connect(self._act_copy)
        lay.addWidget(b_cp)

        b_ex = QPushButton("导出")
        b_ex.setObjectName("topOutline")
        b_ex.setCursor(Qt.CursorShape.PointingHandCursor)
        b_ex.setToolTip("导出高清图片 (PNG / 透明底 / JPG / SVG)、另存 .cdx 或直接用 ChemDraw 打开")
        ex_menu = QMenu(b_ex)
        ex_menu.addAction("导出高清图片 (PNG，白底 300 DPI)…").triggered.connect(lambda: self._act_export_as("png", dpi=300, transparent=False))
        ex_menu.addAction("导出透明底图片 (PNG，适合 PPT 600 DPI)…").triggered.connect(lambda: self._act_export_as("png", dpi=600, transparent=True))
        ex_menu.addAction("导出高清图片 (JPG，300 DPI)…").triggered.connect(lambda: self._act_export_as("jpg", dpi=300, transparent=False))
        ex_menu.addAction("导出无损矢量图 (SVG)…").triggered.connect(lambda: self._act_export_as("svg"))
        ex_menu.addAction("另存为 ChemDraw 文件 (.cdx)…").triggered.connect(lambda: self._act_export_as("cdx"))
        ex_menu.addSeparator()
        ex_menu.addAction("导出安全裁白高清图（防 Word 跨页白海）…").triggered.connect(self._act_export_safe_crop)
        ex_menu.addAction("导出为可编辑 PPT 图册 (.pptx)…").triggered.connect(lambda: self._act_export_office("pptx"))
        ex_menu.addAction("导出为可编辑 Word 图册 (.docx，安全裁白锁宽)…").triggered.connect(lambda: self._act_export_office("docx"))
        ex_menu.addSeparator()
        ex_menu.addAction("在 ChemDraw 中打开当前图").triggered.connect(self._act_open_in_chemdraw)
        ex_menu.addAction("一键导出全套文件 (CDX + PNG + SVG)").triggered.connect(self._act_export)
        b_ex.setMenu(ex_menu)
        lay.addWidget(b_ex)

        self._add_vsep(lay)

        b_docks = QToolButton()
        b_docks.setText("浮窗")
        b_docks.setObjectName("topOutline")
        b_docks.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        b_docks.setToolTip("打开或拖出「分子信息」「常用工具」「对齐与微调」独立小窗")
        dk_menu = QMenu(b_docks)
        dk_menu.addAction("分子信息（分子式 / 分子量 / HRMS）").triggered.connect(
            lambda: self._toggle_floating_dock("analysis_dock", not self.analysis_dock.isVisible())
        )
        dk_menu.addAction("常用工具（你和 AI 共享定制）").triggered.connect(
            lambda: self._toggle_floating_dock("custom_tools_dock", not self.custom_tools_dock.isVisible())
        )
        dk_menu.addAction("对齐与微调（拖出来顺手修排版）").triggered.connect(
            lambda: self._toggle_floating_dock("layout_micro_dock", not self.layout_micro_dock.isVisible())
        )
        dk_menu.addAction("元素属性（尺寸 / 线宽 / 颜色 / 箭头 / 拆散）").triggered.connect(
            lambda: self._toggle_floating_dock("element_props_dock", not self.element_props_dock.isVisible())
        )
        dk_menu.addSeparator()
        dk_menu.addAction("自定义常用工具…").triggered.connect(self._act_customize_toolbar_dialog)
        b_docks.setMenu(dk_menu)
        lay.addWidget(b_docks)

        self.btn_ai_connect_status = QPushButton("连接 AI")
        self.btn_ai_connect_status.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_ai_connect_status.setToolTip("管理本机 AI 助手连接（DSH、Cursor、Claude 等）")
        self.btn_ai_connect_status.clicked.connect(self._act_reintegrate_ai_hosts)
        lay.addWidget(self.btn_ai_connect_status)
        self._refresh_ai_host_badge()

        self.btn_ai_hub = QPushButton("AI 协作")
        self.btn_ai_hub.setObjectName("topOutline")
        self.btn_ai_hub.setCheckable(True)
        self.btn_ai_hub.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn_ai_hub.setToolTip("打开右侧 AI 协作面板：查看待画箱与红笔意见、绑定常用 AI 助手、管理 AI 画风习惯")
        self.btn_ai_hub.clicked.connect(lambda: self._toggle_right_drawer(self._right_tab_idx))
        lay.addWidget(self.btn_ai_hub)

        return bar

    # ---- Top Row 2: ChemDraw-Style Toggleable Object Alignment & Cleanup Bar ----

    def _build_top_row2(self) -> QFrame:
        bar = QFrame()
        bar.setObjectName("topRow2")
        bar.setFixedHeight(36)
        lay = QHBoxLayout(bar)
        lay.setContentsMargins(10, 0, 10, 0)
        lay.setSpacing(4)

        # Group 1: ChemDraw-familiar alignment & distribution strip (active when >= 2 selected)
        self._obj_align_btns: List[QPushButton] = []
        for txt, slot, tip, attr in (
            ("水平居中", lambda: self._act_align("cy"), "所选元素沿同一水平中线对齐", None),
            ("垂直居中", lambda: self._act_align("cx"), "所选元素沿同一垂直中线对齐", None),
            ("顶对齐", lambda: self._act_align("top"), "所选元素顶部对齐", None),
            ("底对齐", lambda: self._act_align("bottom"), "所选元素底部对齐", None),
            ("等距横排", lambda: self._act_pack("x"), "水平等间距排布所选元素", None),
            ("等距纵排", lambda: self._act_pack("y"), "垂直等间距排布所选元素", None),
            ("对齐母核", self._act_align_scaffold, "按公共化学骨架自动对齐多个相似分子", "btn_align_core"),
        ):
            b = QPushButton(txt)
            b.setObjectName("topGhost")
            b.setToolTip(tip)
            b.clicked.connect(slot)
            lay.addWidget(b)
            self._obj_align_btns.append(b)
            if attr:
                setattr(self, attr, b)

        self._add_vsep(lay)

        # Group 2: Single-molecule / structure orientation & template-safe Clean Up (Ctrl+Shift+K)
        self._obj_mol_btns: List[QPushButton] = []
        for txt, slot, tip in (
            ("规整结构", lambda: self._act_clean_selected(enforce_chair=False), "规整歪斜的键长键角，同时自动保护糖环椅式与 3D 骨架不变形 (Ctrl+Shift+K)"),
            ("左转", lambda: self._act_rotate_selected(-15.0), "逆时针旋转 15°"),
            ("右转", lambda: self._act_rotate_selected(15.0), "顺时针旋转 15°"),
            ("水平翻", self._act_flip_h_selected, "左右镜像翻转"),
            ("垂直翻", self._act_flip_v_selected, "上下镜像翻转"),
            ("置灰", self._act_dim_selected, "标为失败反应（淡灰色）"),
            ("HRMS", self._act_open_hrms, "查看精确分子量与 4 位小数高分辨质谱理论值 (Ctrl+I)"),
        ):
            b = QPushButton(txt)
            b.setObjectName("topGhost")
            b.setToolTip(tip)
            b.clicked.connect(slot)
            lay.addWidget(b)
            self._obj_mol_btns.append(b)

        self._add_vsep(lay)

        # Group 3: Quick color swatches & universal actions
        self._obj_any_btns: List[QWidget] = []
        self.btn_obj_clone = QPushButton("克隆")
        self.btn_obj_clone.setObjectName("topGhost")
        self.btn_obj_clone.setToolTip("复制一份所选对象 (Ctrl+D)")
        self.btn_obj_clone.clicked.connect(self._act_duplicate)
        lay.addWidget(self.btn_obj_clone)
        self._obj_any_btns.append(self.btn_obj_clone)

        self.btn_obj_lock = QPushButton("🔒 锁定")
        self.btn_obj_lock.setObjectName("topGhost")
        self.btn_obj_lock.setToolTip("物理锁定已审对象，防止 AI 改旁边时连带误伤")
        self.btn_obj_lock.clicked.connect(self._act_toggle_lock_selected)
        lay.addWidget(self.btn_obj_lock)
        self._obj_any_btns.append(self.btn_obj_lock)

        self.btn_obj_edit_txt = QPushButton("改文字 / 字号")
        self.btn_obj_edit_txt.setObjectName("topGhost")
        self.btn_obj_edit_txt.clicked.connect(self._act_edit_selected_text)
        self.btn_obj_edit_txt.setVisible(False)
        lay.addWidget(self.btn_obj_edit_txt)

        self.btn_refit = QPushButton("贴合外框")
        self.btn_refit.setObjectName("topGhost")
        self.btn_refit.clicked.connect(self._act_refit)
        self.btn_refit.setVisible(False)
        lay.addWidget(self.btn_refit)

        self.ctx_colors_w = QWidget()
        c_lay = QHBoxLayout(self.ctx_colors_w)
        c_lay.setContentsMargins(2, 0, 0, 0)
        c_lay.setSpacing(2)
        for cname, hex_c in COLOR_SWATCHES:
            sb = QToolButton()
            sb.setIcon(make_swatch_icon(hex_c, 14))
            sb.setFixedSize(22, 22)
            sb.setToolTip(f"设为{cname}")
            sb.setStyleSheet("QToolButton { border:none; border-radius:11px; } QToolButton:hover { background:#e2e8f0; }")
            sb.clicked.connect(lambda _=False, c=hex_c: self._act_color_selected(c))
            c_lay.addWidget(sb)
        lay.addWidget(self.ctx_colors_w)
        self._obj_any_btns.append(self.ctx_colors_w)

        lay.addStretch()

        # Onion-skin reference screenshot comparison strip (shown automatically when a reference image is attached)
        self.ctx_ref_w = QWidget()
        rf_lay = QHBoxLayout(self.ctx_ref_w)
        rf_lay.setContentsMargins(0, 0, 0, 0)
        rf_lay.setSpacing(4)
        self.chk_ref_vis = QCheckBox("原图叠底")
        self.chk_ref_vis.setStyleSheet("font-size:11px; color:#1e293b;")
        self.chk_ref_vis.toggled.connect(self._on_ref_overlay_changed)
        rf_lay.addWidget(self.chk_ref_vis)
        self.sld_ref_op = QSlider(Qt.Orientation.Horizontal)
        self.sld_ref_op.setRange(10, 85)
        self.sld_ref_op.setValue(32)
        self.sld_ref_op.setFixedWidth(68)
        self.sld_ref_op.setToolTip("调整原文献截图叠底透明度")
        self.sld_ref_op.valueChanged.connect(self._on_ref_overlay_changed)
        rf_lay.addWidget(self.sld_ref_op)
        b_side = QPushButton("左右对照")
        b_side.setObjectName("topGhost")
        b_side.clicked.connect(self._open_side_by_side_ref)
        rf_lay.addWidget(b_side)
        b_promote = QPushButton("转为正式导出图")
        b_promote.setObjectName("topGhost")
        b_promote.setToolTip("把这张实测核磁谱图或照片转为正式图层，导出时高清保留")
        b_promote.clicked.connect(self._act_promote_ref_to_formal)
        rf_lay.addWidget(b_promote)
        b_clr_ref = QPushButton("清除原图")
        b_clr_ref.setObjectName("topGhost")
        b_clr_ref.clicked.connect(self._act_clear_reference_image)
        rf_lay.addWidget(b_clr_ref)
        self.ctx_ref_w.setVisible(False)
        lay.addWidget(self.ctx_ref_w)

        return bar

    @staticmethod
    def _add_vsep(lay: QHBoxLayout) -> None:
        sep = QFrame()
        sep.setFrameShape(QFrame.Shape.VLine)
        sep.setStyleSheet("color:#e2e8f0;")
        sep.setFixedHeight(18)
        lay.addWidget(sep)

    # ---- ChemDraw-Style Sleek Single-Column Left Rail with Expandable Flyout Sub-Palettes ----

    def _build_left_palette(self) -> QFrame:
        pal = QFrame()
        pal.setObjectName("toolPalette")
        pal.setFixedWidth(64)
        lay = QVBoxLayout(pal)
        lay.setContentsMargins(6, 8, 6, 8)
        lay.setSpacing(5)
        self._flyout_groups: Dict[str, ToolFlyoutButton] = {}
        self._option_to_group: Dict[str, str] = {}

        def _make_direct_btn(tid: str, lbl: str, tip: str, *, is_red: bool = False) -> QToolButton:
            btn = QToolButton()
            btn.setObjectName("palRedBtn" if is_red else "palBtn")
            btn.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextUnderIcon)
            btn.setText(lbl)
            btn.setIcon(make_tool_icon(tid, 19))
            btn.setIconSize(QtCore.QSize(19, 19))
            btn.setFixedSize(50, 46)
            btn.setToolTip(tip)
            btn.setCursor(Qt.CursorShape.PointingHandCursor)
            btn.setCheckable(True)
            btn.clicked.connect(lambda _=False, k=tid: self._select_tool(k))
            self._pal_buttons[tid] = btn
            return btn

        def _add_flyout_group(
            group_key: str,
            title: str,
            options: List[Dict[str, Any]],
            *,
            columns: int = 3,
            footer_text: str = "",
            footer_slot: Any = None,
        ) -> None:
            fb = ToolFlyoutButton(title, options, columns=columns, footer_text=footer_text, parent=pal)
            fb.activatedOption.connect(lambda opt, gk=group_key: self._activate_flyout_option(gk, opt))
            if footer_slot is not None:
                fb.footerActionTriggered.connect(footer_slot)
            self._pal_buttons[group_key] = fb
            self._flyout_groups[group_key] = fb
            for opt in options:
                self._option_to_group[str(opt["id"])] = group_key
            lay.addWidget(fb)

        # 1. Pointer & Red Pen (direct, zero extra clicks)
        lay.addWidget(_make_direct_btn("select", "指针", "选择、拖框多选与拖动微调 (V)"))
        lay.addWidget(_make_direct_btn("redpen", "红笔", "拿起红笔在图上画圈留言给 AI (R)", is_red=True))

        # 2. Bonds Flyout (6 bond types)
        _add_flyout_group(
            "group_bonds",
            "化学键（点原子拉键 / 点键改型）",
            [
                {"id": "bond_single", "tool": "bond_single", "label": "单键", "icon": "bond_single", "tip": "单键（点原子长新键或拖拽闭环）"},
                {"id": "bond_double", "tool": "bond_double", "label": "双键", "icon": "bond_double", "tip": "双键"},
                {"id": "bond_triple", "tool": "bond_triple", "label": "三键", "icon": "bond_triple", "tip": "三键"},
                {"id": "bond_wedge", "tool": "bond_wedge", "label": "实楔键", "icon": "bond_wedge", "tip": "朝前立体实楔键"},
                {"id": "bond_hash", "tool": "bond_hash", "label": "虚楔键", "icon": "bond_hash", "tip": "朝后立体虚楔键"},
                {"id": "bond_wavy", "tool": "bond_wavy", "label": "波浪键", "icon": "bond_wavy", "tip": "不确定立体构型波浪键"},
            ],
            columns=3,
        )

        # 3. Unified Template & Ring Library Flyout (single clean entry: Benzene by default, expands into full library!)
        default_ring = TEMPLATE_DISCIPLINES[0][2][0]
        self.btn_template_rail = TemplateRailButton(default_ring, pal)
        self.btn_template_rail.activateTemplate.connect(lambda entry: self._select_tool("stamp", entry, rail_key="group_templates"))
        self.btn_template_rail.openLibraryRequested.connect(self._open_template_flyout)
        self._pal_buttons["group_templates"] = self.btn_template_rail
        lay.addWidget(self.btn_template_rail)

        # 4. Atoms / Functional Groups / Charges Flyout (Custom dialog + 1-click quick stamp!)
        atom_opts: List[Dict[str, Any]] = [
            {"id": "atom", "tool": "atom", "label": "改基团", "icon": "atom", "tip": "点原子弹窗自由输入任意基团"},
        ]
        for g_lbl, hk in (
            ("O", "O"), ("N", "N"), ("F", "F"), ("Cl", "Cl"), ("Br", "Br"),
            ("Me", "Me"), ("OH", "OH"), ("OMe", "OMe"), ("OBn", "OBn"), ("OAc", "OAc"), ("CF3", "CF3"),
        ):
            atom_opts.append(
                {
                    "id": f"atom_hk_{g_lbl}",
                    "tool": "atom_stamp",
                    "label": g_lbl,
                    "icon": f"badge:{g_lbl}",
                    "tip": f"点击任意原子一键改为 {g_lbl}",
                    "tpl": {"title": g_lbl, "hotkey": hk},
                }
            )
        for b_lbl, b_sym, b_key in (("自由基", "·", "radical"), ("正电", "⊕", "plus"), ("负电", "⊖", "minus")):
            atom_opts.append(
                {
                    "id": f"atom_bg_{b_key}",
                    "tool": "atom_stamp",
                    "label": b_lbl,
                    "icon": f"badge:{b_sym}",
                    "tip": f"点击任意原子标上 {b_lbl}",
                    "tpl": {"title": b_lbl, "badge": b_key},
                }
            )
        _add_flyout_group("group_atoms", "改基团与电荷（点原子一键盖章）", atom_opts, columns=4)

        # 5. Arrows Flyout (5 arrow & curved mechanism styles)
        _add_flyout_group(
            "group_arrows",
            "反应箭头与机理弧线（依次点起点和终点）",
            [
                {"id": "arrow_rxn", "tool": "arrow_rxn", "label": "箭头", "icon": "arrow_rxn", "tip": "标准反应箭头 →"},
                {"id": "arrow_eq", "tool": "arrow_eq", "label": "可逆", "icon": "arrow_eq", "tip": "可逆平衡箭头 ⇌"},
                {"id": "arrow_retro", "tool": "arrow_retro", "label": "逆合成", "icon": "arrow_retro", "tip": "逆合成箭头 ⇒"},
                {"id": "arrow_no", "tool": "arrow_no", "label": "无反应", "icon": "arrow_no", "tip": "叉掉无反应箭头 ↛"},
                {"id": "arc_link", "tool": "arc_link", "label": "弧线", "icon": "arc_link", "tip": "机理弧线 / NOESY 关联线"},
            ],
            columns=3,
        )

        # 6. Text, Brackets & Visual Emphasis Flyout
        _add_flyout_group(
            "group_markup",
            "文字、括号与强调",
            [
                {"id": "text", "tool": "text", "label": "文字", "icon": "text", "tip": "在画布任意位置添加文字或条件标注 (T)"},
                {"id": "bracket", "action": lambda: self._act_wrap_selected("ts"), "label": "过渡态", "icon": "bracket", "tip": "为当前所选结构套过渡态方括号 [ ]‡"},
                {"id": "box", "action": lambda: self._act_wrap_selected("broken_frame"), "label": "分组框", "icon": "box", "tip": "为当前所选内容套干净分组外框"},
                {"id": "dim", "tool": "dim", "label": "置灰刷", "icon": "dim", "tip": "点击任意失败结构一键标灰"},
                {"id": "halo", "tool": "halo", "label": "高亮刷", "icon": "halo", "tip": "点击原子标记彩色高亮光晕"},
            ],
            columns=3,
        )

        # 7. Eraser (direct)
        lay.addWidget(_make_direct_btn("eraser", "删除", "点击任意元素即可删除"))

        lay.addStretch()
        return pal

    def _activate_flyout_option(self, group_key: str, opt: Dict[str, Any]) -> None:
        if "action" in opt and callable(opt["action"]):
            opt["action"]()
            return
        tool_id = str(opt.get("tool") or "select")
        self._select_tool(tool_id, opt.get("tpl"), rail_key=group_key)

    def _select_tool(self, tool_id: str, template: Optional[Dict[str, Any]] = None, *, rail_key: Optional[str] = None) -> None:
        eff_key = rail_key or self._option_to_group.get(tool_id, tool_id)
        if eff_key in self._flyout_groups:
            self._flyout_groups[eff_key].select_option_by_id(tool_id)
        for k, b in self._pal_buttons.items():
            b.setChecked(k == eff_key)
        self.canvas_view.set_tool(tool_id, template)

    # ---- Unified Flyout Multi-Discipline Template Library (single entry, zero duplication) ----

    def _build_template_gallery(self) -> QFrame:
        panel = QFrame(self, Qt.WindowType.Popup | Qt.WindowType.FramelessWindowHint)
        panel.setObjectName("galleryPanel")
        panel.setFixedSize(308, 448)
        panel.setStyleSheet(
            "QFrame#galleryPanel { background:#ffffff; border:1px solid #cbd5e1; border-radius:11px; }"
        )
        lay = QVBoxLayout(panel)
        lay.setContentsMargins(12, 10, 12, 10)
        lay.setSpacing(8)

        head = QHBoxLayout()
        t_lbl = QLabel("化学模板库（选好即盖章）")
        t_lbl.setStyleSheet("font-size:13px; font-weight:700; color:#0f172a; border:none; background:transparent;")
        b_hide = QPushButton("关闭")
        b_hide.setObjectName("topGhost")
        b_hide.clicked.connect(panel.hide)
        head.addWidget(t_lbl)
        head.addStretch()
        head.addWidget(b_hide)
        lay.addLayout(head)

        self.cb_discipline = QComboBox()
        self.cb_discipline.setObjectName("topCombo")
        for d_key, d_title, _ in TEMPLATE_DISCIPLINES:
            self.cb_discipline.addItem(d_title, d_key)
        self.cb_discipline.currentIndexChanged.connect(self._on_discipline_changed)
        lay.addWidget(self.cb_discipline)

        self.ed_search = QLineEdit()
        self.ed_search.setObjectName("gallerySearch")
        self.ed_search.setPlaceholderText("搜索苯环、氨基酸、配体、3D骨架、糖环…")
        self.ed_search.setClearButtonEnabled(True)
        self.ed_search.textChanged.connect(self._rebuild_gallery_grid)
        lay.addWidget(self.ed_search)

        self.btn_pep_quick = QPushButton("+ 输入多肽序列一键生成结构")
        self.btn_pep_quick.setObjectName("topOutline")
        self.btn_pep_quick.setVisible(False)
        self.btn_pep_quick.clicked.connect(lambda: (panel.hide(), self._act_open_generator()))
        lay.addWidget(self.btn_pep_quick)

        self.lbl_gallery_tip = QLabel("点击卡片自动收起，再去白纸上点一下放置（点键自动并环）")
        self.lbl_gallery_tip.setStyleSheet("font-size:11px; color:#64748b; border:none; background:transparent;")
        lay.addWidget(self.lbl_gallery_tip)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setStyleSheet("background:transparent;")
        container = QWidget()
        container.setStyleSheet("background:transparent;")
        self._gallery_grid = QGridLayout(container)
        self._gallery_grid.setContentsMargins(0, 2, 4, 8)
        self._gallery_grid.setSpacing(8)
        scroll.setWidget(container)
        lay.addWidget(scroll, 1)

        for d_key, _, entries in TEMPLATE_DISCIPLINES:
            for entry in entries:
                card = TemplateCard(entry)
                card.clicked.connect(self._on_template_clicked)
                self._all_cards.append((d_key, card))

        self._rebuild_gallery_grid()
        return panel

    def _open_template_flyout(self) -> None:
        pos = self.btn_template_rail.mapToGlobal(QtCore.QPoint(self.btn_template_rail.width() + 5, -24))
        scr = QApplication.screenAt(pos) or QApplication.primaryScreen()
        if scr is not None:
            ag = scr.availableGeometry()
            y = min(max(ag.top() + 8, pos.y()), ag.bottom() - self.gallery_popup.height() - 8)
            pos = QtCore.QPoint(pos.x(), y)
        self.gallery_popup.move(pos)
        self.gallery_popup.show()
        self._queue_visible_thumbnails()

    def _toggle_gallery_panel(self) -> None:
        if self.gallery_popup.isVisible():
            self.gallery_popup.hide()
        else:
            self._open_template_flyout()

    def _open_discipline_gallery(self, d_key: str) -> None:
        idx = self.cb_discipline.findData(d_key)
        if idx >= 0:
            self.cb_discipline.setCurrentIndex(idx)
        self._open_template_flyout()

    def _on_discipline_changed(self, idx: int) -> None:
        self._active_disc_key = str(self.cb_discipline.itemData(idx) or "general")
        self.btn_pep_quick.setVisible(self._active_disc_key == "peptides")
        self.lbl_gallery_tip.setText(
            "先点选画布上的分子，再点下方保护基一键替换"
            if self._active_disc_key == "pg"
            else "点击卡片自动收起，再去白纸上点一下放置（点键自动并环）"
        )
        self._rebuild_gallery_grid()

    def _rebuild_gallery_grid(self) -> None:
        q = self.ed_search.text().strip().lower()
        while self._gallery_grid.count():
            item = self._gallery_grid.takeAt(0)
            w = item.widget()
            if w is not None:
                w.setParent(None)
        shown: List[TemplateCard] = []
        for d_key, card in self._all_cards:
            e = card.entry
            if q:
                hay = f"{e.get('title', '')} {e.get('sub', '')} {e.get('tags', '')} {e.get('spec', '')}".lower()
                if q in hay:
                    shown.append(card)
            elif d_key == self._active_disc_key:
                shown.append(card)
        for idx, card in enumerate(shown):
            self._gallery_grid.addWidget(card, idx // 2, idx % 2)
        self._gallery_grid.setRowStretch(len(shown) // 2 + 1, 1)
        if hasattr(self, "gallery_popup") and self.gallery_popup.isVisible():
            self._queue_visible_thumbnails(shown)

    def _queue_visible_thumbnails(self, cards: Optional[Sequence[TemplateCard]] = None) -> None:
        """Lazily render thumbnails only for the currently visible discipline/search results."""
        if cards is None:
            cards = [
                self._gallery_grid.itemAt(i).widget()
                for i in range(self._gallery_grid.count())
                if isinstance(self._gallery_grid.itemAt(i).widget(), TemplateCard)
            ]
        for c in cards:
            if c.entry["kind"] == "mol" and not c._thumb_loaded and c not in self._thumb_queue:
                self._thumb_queue.append(c)
        if self._thumb_queue and not self._thumb_timer_running:
            self._thumb_timer_running = True
            QTimer.singleShot(15, self._drain_thumbnail_queue)

    def _drain_thumbnail_queue(self) -> None:
        if not self._thumb_queue:
            self._thumb_timer_running = False
            return
        card = self._thumb_queue.pop(0)
        if not card._thumb_loaded:
            entry = card.entry
            try:
                from .live import Canvas as LiveCanvas, Mol as LiveMol

                cv = LiveCanvas("acs", use_local_prefs=False)
                m = LiveMol(entry["spec"], protect=entry.get("protect"), c1=entry.get("c1"))
                cv.add(m, at=(0.0, 0.0))
                svg_txt, sw, sh, _, _, _ = StudioState._wb_to_svg_geometry(cv._wb, margin_pt=4.0)
                w_px, h_px = 104, 60
                pm = QPixmap(w_px, h_px)
                pm.fill(Qt.GlobalColor.transparent)
                rend = QSvgRenderer(svg_txt.encode("utf-8"))
                p = QPainter(pm)
                p.setRenderHint(QPainter.RenderHint.Antialiasing)
                scale = min((w_px - 8) / max(1.0, sw), (h_px - 6) / max(1.0, sh))
                dw, dh = sw * scale, sh * scale
                rend.render(p, QRectF((w_px - dw) * 0.5, (h_px - dh) * 0.5, dw, dh))
                p.end()
                card.set_preview(pm)
            except Exception:
                card._thumb_loaded = True
        QTimer.singleShot(12, self._drain_thumbnail_queue)

    def _on_template_clicked(self, entry: Dict[str, Any]) -> None:
        self.gallery_popup.hide()
        if entry["kind"] == "pg":
            mols = [
                n for n in self.canvas_view.selected_names
                if any(i["name"] == n and i["type"] == "mol" for i in (self.canvas_view.snap.get("items") or []))
            ]
            if not mols:
                self._on_status(f"请先点选画布上的一个分子，再点「{entry['title']}」一键换保护基")
                return
            for mn in mols:
                self.state.protect_mol(mn, entry["spec"])
            self.canvas_view.reload_from_state()
            self._refresh_ui_state()
            self._on_status(f"已为所选分子替换为 {entry['spec']}")
            return
        self.btn_template_rail.set_entry(entry)
        self._select_tool("stamp", entry, rail_key="group_templates")

    # ---- Unified Single Right Drawer ("AI 协作": Pending Tasks + Red-Pen Notes + Learned Habits) ----

    def _build_right_drawer(self) -> QFrame:
        drawer = QFrame()
        drawer.setObjectName("rightDrawer")
        drawer.setFixedWidth(316)
        lay = QVBoxLayout(drawer)
        lay.setContentsMargins(14, 12, 14, 12)
        lay.setSpacing(10)

        head = QHBoxLayout()
        t_lbl = QLabel("AI 协作")
        t_lbl.setStyleSheet("font-size:14px; font-weight:700; color:#0f172a;")
        b_demo = QPushButton("演示")
        b_demo.setObjectName("topGhost")
        b_demo.setToolTip("重新查看 3 步功能演示")
        b_demo.clicked.connect(self._start_live_demo)
        b_close = QPushButton("收起")
        b_close.setObjectName("topGhost")
        b_close.clicked.connect(self._close_right_drawer)
        head.addWidget(t_lbl)
        head.addStretch()
        head.addWidget(b_demo)
        head.addWidget(b_close)
        lay.addLayout(head)

        # Live host shell connection card (shown when a live host or background shell is detected; zero cold "单机模式")
        self.shell_status_box = QFrame()
        self.shell_status_box.setStyleSheet("QFrame { background:#f0fdf4; border:1px solid #bbf7d0; border-radius:8px; }")
        sl = QVBoxLayout(self.shell_status_box)
        sl.setContentsMargins(10, 8, 10, 8)
        sl.setSpacing(2)
        sh_top = QHBoxLayout()
        sh_top.setContentsMargins(0, 0, 0, 0)
        self.lbl_drawer_assistant = QLabel("")
        self.lbl_drawer_assistant.setStyleSheet("font-size:12px; font-weight:700; color:#166534; border:none; background:transparent;")
        self.btn_switch_other_ai = QPushButton("换连其他 AI")
        self.btn_switch_other_ai.setObjectName("topGhost")
        self.btn_switch_other_ai.setStyleSheet("font-size:10.5px; color:#15803d; padding:1px 5px;")
        self.btn_switch_other_ai.clicked.connect(self._toggle_manual_drag_tile)
        sh_top.addWidget(self.lbl_drawer_assistant, 1)
        sh_top.addWidget(self.btn_switch_other_ai)
        self.lbl_drawer_shell_sub = QLabel("")
        self.lbl_drawer_shell_sub.setWordWrap(True)
        self.lbl_drawer_shell_sub.setStyleSheet("font-size:11px; color:#15803d; border:none; background:transparent;")
        sl.addLayout(sh_top)
        sl.addWidget(self.lbl_drawer_shell_sub)
        self.shell_status_box.setVisible(False)
        lay.addWidget(self.shell_status_box)

        # Universal zero-glue drag-to-any-AI-chat connect block (works with Antigravity, DSH, Claude, Cursor, Web AI)
        self.connect_drag_box = QWidget()
        cd_lay = QVBoxLayout(self.connect_drag_box)
        cd_lay.setContentsMargins(0, 0, 0, 0)
        cd_lay.setSpacing(5)
        self.connect_drag_tile = _ConnectDragTile(self._get_real_doc_path, home=self.state.home, parent=self.connect_drag_box)
        self.connect_drag_tile.dragCompleted.connect(self._on_connect_tile_dragged)
        self.connect_drag_tile.clickedHint.connect(
            lambda: self._on_status("按住上方卡片拖进 AI 聊天窗即可，也可以点下方「复制连接口令」")
        )
        cd_lay.addWidget(self.connect_drag_tile)

        cd_links = QHBoxLayout()
        cd_links.setContentsMargins(2, 0, 2, 0)
        cd_links.setSpacing(8)
        self.btn_copy_connect_card = QPushButton("复制连接口令")
        self.btn_copy_connect_card.setObjectName("topGhost")
        self.btn_copy_connect_card.setStyleSheet("font-size:11px; color:#2563eb; padding:1px 2px;")
        self.btn_copy_connect_card.clicked.connect(self._act_copy_connect_card)
        cd_links.addWidget(self.btn_copy_connect_card)
        cd_links.addStretch()
        self.btn_reintegrate_hosts = QPushButton("连接管理")
        self.btn_reintegrate_hosts.setObjectName("topGhost")
        self.btn_reintegrate_hosts.setStyleSheet("font-size:11px; color:#0f766e; padding:1px 2px;")
        self.btn_reintegrate_hosts.setToolTip("查看和连接本机 AI 助手")
        self.btn_reintegrate_hosts.clicked.connect(self._act_reintegrate_ai_hosts)
        cd_links.addWidget(self.btn_reintegrate_hosts)
        cd_lay.addLayout(cd_links)
        lay.addWidget(self.connect_drag_box)

        # Clean 2-tab segmented switcher
        tab_row = QHBoxLayout()
        tab_row.setSpacing(6)
        self.btn_tab_tasks = QPushButton("对话与批注")
        self.btn_tab_tasks.setObjectName("drawerTabBtn")
        self.btn_tab_tasks.setCheckable(True)
        self.btn_tab_tasks.clicked.connect(lambda: self._switch_drawer_tab(0))
        self.btn_tab_prefs = QPushButton("画风习惯")
        self.btn_tab_prefs.setObjectName("drawerTabBtn")
        self.btn_tab_prefs.setCheckable(True)
        self.btn_tab_prefs.clicked.connect(lambda: self._switch_drawer_tab(1))
        tab_row.addWidget(self.btn_tab_tasks, 1)
        tab_row.addWidget(self.btn_tab_prefs, 1)
        lay.addLayout(tab_row)

        # Tab 0: Direct AI composer + on-demand queue (hidden cleanly when empty!)
        self.page_tasks = QWidget()
        lt = QVBoxLayout(self.page_tasks)
        lt.setContentsMargins(0, 0, 0, 0)
        lt.setSpacing(8)

        self.unified_queue_box = QWidget()
        ql = QVBoxLayout(self.unified_queue_box)
        ql.setContentsMargins(0, 0, 0, 0)
        ql.setSpacing(6)
        lbl_q_title = QLabel("待处理批注")
        lbl_q_title.setStyleSheet("color:#475569; font-size:11px; font-weight:600;")
        ql.addWidget(lbl_q_title)
        self.list_unified = QListWidget()
        self.list_unified.itemDoubleClicked.connect(self._open_unified_item)
        ql.addWidget(self.list_unified, 1)
        ur = QHBoxLayout()
        b_u_done = QPushButton("标为已处理")
        b_u_del = QPushButton("移除")
        b_u_done.clicked.connect(self._resolve_selected_unified)
        b_u_del.clicked.connect(self._delete_selected_unified)
        ur.addWidget(b_u_done)
        ur.addWidget(b_u_del)
        ql.addLayout(ur)
        self.unified_queue_box.setVisible(False)
        lt.addWidget(self.unified_queue_box, 1)

        self.lbl_composer_hint = QLabel("输入画图或修改要求，按回车发送；画布上的红笔批注会自动附带。")
        self.lbl_composer_hint.setWordWrap(True)
        self.lbl_composer_hint.setStyleSheet("color:#64748b; font-size:11px;")
        lt.addWidget(self.lbl_composer_hint)

        in_add = QHBoxLayout()
        self.ed_inbox_req = QLineEdit()
        self.ed_inbox_req.setObjectName("gallerySearch")
        self.ed_inbox_req.setPlaceholderText("输入要画的内容，如 Suzuki 偶联…")
        self.ed_inbox_req.returnPressed.connect(self._dispatch_unified_to_assistant)
        b_in_add = QPushButton("暂存")
        b_in_add.setObjectName("topOutline")
        b_in_add.setToolTip("加入待办列表，攒齐后一起交给 AI")
        b_in_add.clicked.connect(self._add_manual_inbox_task)
        in_add.addWidget(self.ed_inbox_req, 1)
        in_add.addWidget(b_in_add)
        lt.addLayout(in_add)

        self.btn_inbox_dispatch = QPushButton("复制指令")
        self.btn_inbox_dispatch.setObjectName("primaryBtn")
        self.btn_inbox_dispatch.clicked.connect(self._dispatch_unified_to_assistant)
        lt.addWidget(self.btn_inbox_dispatch)

        self.btn_inbox_copy = QPushButton("复制到剪贴板")
        self.btn_inbox_copy.setObjectName("topOutline")
        self.btn_inbox_copy.clicked.connect(self._copy_unified_handoff)
        lt.addWidget(self.btn_inbox_copy)

        self._tasks_idle_spacer = QWidget()
        self._tasks_idle_spacer.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        lt.addWidget(self._tasks_idle_spacer)

        lay.addWidget(self.page_tasks, 1)

        # Tab 1: Learned Drawing Habits
        self.page_prefs = QWidget()
        lp = QVBoxLayout(self.page_prefs)
        lp.setContentsMargins(0, 0, 0, 0)
        lp.setSpacing(8)
        hint_p = QLabel("AI 每次新开会话画图都会自动记住并遵守下面这些画风习惯：")
        hint_p.setWordWrap(True)
        hint_p.setStyleSheet("color:#64748b; font-size:11px;")
        lp.addWidget(hint_p)
        self.list_prefs = QListWidget()
        lp.addWidget(self.list_prefs, 1)
        add_r = QHBoxLayout()
        self.ed_new_habit = QLineEdit()
        self.ed_new_habit.setObjectName("gallerySearch")
        self.ed_new_habit.setPlaceholderText("直接写一条习惯教给 AI…")
        b_add = QPushButton("记住")
        b_add.setObjectName("primaryBtn")
        b_add.clicked.connect(self._add_manual_habit)
        add_r.addWidget(self.ed_new_habit, 1)
        add_r.addWidget(b_add)
        lp.addLayout(add_r)
        pr = QHBoxLayout()
        b_tog = QPushButton("启用 / 停用")
        b_rm = QPushButton("移除")
        b_tog.clicked.connect(self._toggle_selected_pref)
        b_rm.clicked.connect(self._delete_selected_pref)
        pr.addWidget(b_tog)
        pr.addWidget(b_rm)
        lp.addLayout(pr)
        lay.addWidget(self.page_prefs, 1)

        self._switch_drawer_tab(0)
        return drawer

    def _switch_drawer_tab(self, tab_idx: int) -> None:
        self._right_tab_idx = 1 if tab_idx == 1 else 0
        self.page_tasks.setVisible(self._right_tab_idx == 0)
        self.page_prefs.setVisible(self._right_tab_idx == 1)
        self.btn_tab_tasks.setChecked(self._right_tab_idx == 0)
        self.btn_tab_prefs.setChecked(self._right_tab_idx == 1)

    def _toggle_right_drawer(self, tab_idx: int) -> None:
        eff_tab = 1 if tab_idx == 1 else 0
        if self.right_drawer.isVisible() and self._right_tab_idx == eff_tab:
            self._close_right_drawer()
            return
        self._switch_drawer_tab(eff_tab)
        self.right_drawer.setVisible(True)
        self.btn_ai_hub.setChecked(True)

    def _close_right_drawer(self) -> None:
        self.right_drawer.setVisible(False)
        self.btn_ai_hub.setChecked(False)

    def _setup_system_tray(self) -> None:
        self._tray: Optional[QSystemTrayIcon] = None
        if not QSystemTrayIcon.isSystemTrayAvailable():
            return
        tray = QSystemTrayIcon(self._app_icon, self)
        tray.setToolTip("ChemSmith — 给 AI 用的 ChemDraw")
        menu = QMenu()
        menu.addAction("打开 ChemSmith 画板").triggered.connect(self._bring_to_front)
        menu.addAction("切换活跃 AI 会话图纸…").triggered.connect(lambda: (self._bring_to_front(), self._open_session_menu()))
        menu.addSeparator()
        menu.addAction("彻底退出 ChemSmith").triggered.connect(self._quit_app)
        tray.setContextMenu(menu)
        tray.activated.connect(self._on_tray_activated)
        tray.show()
        self._tray = tray

    def _on_tray_activated(self, reason: QSystemTrayIcon.ActivationReason) -> None:
        if reason in (QSystemTrayIcon.ActivationReason.Trigger, QSystemTrayIcon.ActivationReason.DoubleClick):
            self._bring_to_front()

    def _bring_to_front(self) -> None:
        self.showNormal()
        self.raise_()
        self.activateWindow()
        if os.name == "nt":
            try:
                hwnd = int(self.winId())
                ctypes.windll.user32.ShowWindow(hwnd, 9)
                ctypes.windll.user32.SetForegroundWindow(hwnd)
            except Exception:
                pass

    def _quit_app(self) -> None:
        self._really_quit = True
        if self._tray is not None:
            self._tray.hide()
        try:
            for w in list(QApplication.topLevelWidgets()):
                if w is not self and w.isVisible():
                    w.close()
        except Exception:
            pass
        self.close()
        QApplication.quit()

    def _install_shortcuts(self) -> None:
        def _bind(seq: Any, slot: Any) -> None:
            act = QAction(self)
            act.setShortcut(seq)
            act.triggered.connect(slot)
            self.addAction(act)

        # Single-letter tool keys (V/R/T/Esc) are routed through ChemCanvasView.keyPressEvent
        # so ChemDraw hover hotkeys on atoms/bonds (O/N/R=Br/1/2/3/Space) always take priority!
        _bind(QKeySequence("Left"), lambda: self._nudge_selected(-0.1, 0.0))
        _bind(QKeySequence("Right"), lambda: self._nudge_selected(0.1, 0.0))
        _bind(QKeySequence("Up"), lambda: self._nudge_selected(0.0, -0.1))
        _bind(QKeySequence("Down"), lambda: self._nudge_selected(0.0, 0.1))
        _bind(QKeySequence("Shift+Left"), lambda: self._nudge_selected(-0.5, 0.0))
        _bind(QKeySequence("Shift+Right"), lambda: self._nudge_selected(0.5, 0.0))
        _bind(QKeySequence("Shift+Up"), lambda: self._nudge_selected(0.0, -0.5))
        _bind(QKeySequence("Shift+Down"), lambda: self._nudge_selected(0.0, 0.5))

    # ---- Live Session Menu & Toolbar/Menu Handlers ----

    def _render_doc_thumbnail(self, doc_path: Path) -> Optional[QPixmap]:
        """Render a crisp 96x56 lossless preview thumbnail for a `.csmith.json` figure (cached by mtime)."""
        try:
            st = doc_path.stat()
            key = (str(doc_path).lower(), int(st.st_mtime_ns))
            if key in self._doc_thumb_cache:
                return self._doc_thumb_cache[key]
            from .live import Canvas as LiveCanvas

            cv = LiveCanvas.open(doc_path, use_local_prefs=False)
            if not cv._wb._items:
                return None
            svg_txt, sw, sh, _, _, _ = StudioState._wb_to_svg_geometry(cv._wb, margin_pt=8.0, transparent_bg=True)
            w_px, h_px = 92, 52
            pm = QPixmap(w_px, h_px)
            pm.fill(Qt.GlobalColor.white)
            rend = QSvgRenderer(svg_txt.encode("utf-8"))
            p = QPainter(pm)
            p.setRenderHint(QPainter.RenderHint.Antialiasing)
            scale = min((w_px - 6) / max(1.0, sw), (h_px - 6) / max(1.0, sh))
            dw, dh = sw * scale, sh * scale
            rend.render(p, QRectF((w_px - dw) * 0.5, (h_px - dh) * 0.5, dw, dh))
            p.end()
            self._doc_thumb_cache[key] = pm
            return pm
        except Exception:
            return None

    def _open_session_menu(self) -> None:
        recent = list_live_docs(home=self.state.home, limit=10)
        cur_norm = str(self.state.doc_path).lower()
        if not any(str(i["doc"]).lower() == cur_norm for i in recent) and self.state.doc_path.is_file():
            info = summarize_doc_for_human(self.state.doc_path)
            recent.insert(
                0,
                {
                    "doc": str(self.state.doc_path),
                    "title": info["display_name"],
                    "chem_summary": info["chem_summary"],
                    "open_review_count": info["open_review_count"],
                    "updated_ts": int(time.time()),
                },
            )
        if self._session_popup is None:
            self._session_popup = SessionPickerPopup(self)
            self._session_popup.docChosen.connect(self._switch_to_session_doc)
            self._session_popup.renameChosen.connect(self._rename_session_doc)
            self._session_popup.removeChosen.connect(self._remove_session_doc)
            self._session_popup.openFileRequested.connect(self._act_open)
            self._session_popup.newFileRequested.connect(self._act_new)
            self._session_popup.quitRequested.connect(self._quit_app)
        self._session_popup.populate(recent, self.state.doc_path, self._render_doc_thumbnail)
        pos = self.btn_session_pill.mapToGlobal(QtCore.QPoint(0, self.btn_session_pill.height() + 5))
        self._session_popup.move(pos)
        self._session_popup.show()

    def _rename_session_doc(self, doc_path: str, cur_title: str) -> None:
        new_t, ok = QInputDialog.getText(
            self,
            "给图纸起中文名",
            "输入好认的名字（如：图 1-1、Suzuki 偶联、催化循环、筛选表）：",
            text=cur_title,
        )
        if ok and set_doc_display_title(Path(doc_path), new_t):
            self._update_session_pill()
            self._on_status(f"已将图纸命名为「{new_t.strip() or '默认'}」")

    def _remove_session_doc(self, doc_path: str) -> None:
        if remove_live_doc(doc_path, home=self.state.home):
            self._open_session_menu()
            self._on_status("已从最近列表移出")

    def _switch_to_session_doc(self, doc_path: str) -> None:
        if self._demo_active:
            self._cleanup_demo_state(restore_orig=False)
        self._other_session_notice = ""
        self.state.switch_doc(doc_path)
        self._ipc.update_doc(self.state.doc_path)
        self._last_sync_ts = int(time.time())
        self.canvas_view.selected_names.clear()
        self.canvas_view.reload_from_state(fit=True)
        self._refresh_ui_state()
        self._on_status(f"已切换到图纸：{self.state.doc_path.name}")

    def _on_status(self, msg: str) -> None:
        self.statusBar().showMessage(msg, 5000)

    def _act_toggle_object_bar(self, checked: bool) -> None:
        self._pin_object_bar = bool(checked)
        self.btn_toggle_obj_bar.blockSignals(True)
        self.btn_toggle_obj_bar.setChecked(self._pin_object_bar)
        self.btn_toggle_obj_bar.blockSignals(False)
        self.act_view_obj_bar.blockSignals(True)
        self.act_view_obj_bar.setChecked(self._pin_object_bar)
        self.act_view_obj_bar.blockSignals(False)
        self._on_selection_changed(list(self.canvas_view.selected_names))

    def _on_selection_changed(self, names: List[str]) -> None:
        items = self.canvas_view.snap.get("items") or []
        sel_items = [i for i in items if i["name"] in names]
        mols = [i for i in sel_items if i["type"] == "mol"]
        cnt = len(sel_items)
        has_ref = self.ctx_ref_w.isVisible()

        # ChemDraw-style toggleable object/alignment bar: always shown when pinned, or auto-shown on selection / ref overlay
        self.top_row2.setVisible(self._pin_object_bar or cnt >= 1 or has_ref)

        for b in self._obj_align_btns:
            b.setEnabled(cnt >= 2)
        self.btn_align_core.setEnabled(len(mols) >= 2)
        has_mol = len(mols) >= 1
        for b in self._obj_mol_btns:
            b.setEnabled(has_mol)
        for w in self._obj_any_btns:
            w.setEnabled(cnt >= 1)

        is_txt = cnt == 1 and sel_items[0]["type"] in ("text", "arrow")
        is_box = cnt == 1 and sel_items[0]["type"] == "box"
        self.btn_obj_edit_txt.setVisible(is_txt)
        self.btn_refit.setVisible(is_box)

        # Live ChemDraw-style molecular formula / MW / HRMS readout on bottom status bar + floating docks
        self._update_analysis_dock(mols)
        self._update_element_props_dock(sel_items)
        if len(mols) == 1:
            info = self.state.analyze_molecule(mols[0]["name"])
            if info.get("ok"):
                self._last_analysis_text = f"{info['formula']} | MW {info['mw']:.2f} | [M+Na]+ {info['m_plus_na']:.4f}"
                self.lbl_analysis.setText(f"分子式 {info['formula']}  ·  MW {info['mw']:.2f}  ·  [M+Na]+ {info['m_plus_na']:.4f}")
                self.btn_copy_hrms.setVisible(True)
                return
        self.lbl_analysis.setText("")
        self.btn_copy_hrms.setVisible(False)

    def _act_edit_selected_text(self) -> None:
        items = self.canvas_view.snap.get("items") or []
        for it in items:
            if it["name"] in self.canvas_view.selected_names and it["type"] in ("text", "arrow"):
                self.canvas_view._open_text_dialog_for(it)
                return

    def _copy_review_handoff_to_ai(self) -> None:
        s = self.canvas_view.snap or {}
        open_n = int(s.get("open_review_count", 0))
        dp = str(self.state.doc_path)
        if open_n > 0:
            msg = f'我已在 ChemSmith 画板中标好了 {open_n} 处红笔意见，请运行 cs inspect --doc "{dp}" 查看红笔框并按要求修改。'
        else:
            msg = f'我已在 ChemSmith 画板中微调好图纸，请运行 cs inspect --doc "{dp}" 查看最新状态并继续。'
        QApplication.clipboard().setText(msg)
        self._on_status("已复制修改指令：切回聊天框直接按 Ctrl+V 发送给 AI 即可")

    def _update_session_pill(self) -> None:
        info = summarize_doc_for_human(self.state.doc_path)
        name_s = info["display_name"]
        sum_s = info["chem_summary"]
        extra = f" · {self._other_session_notice}" if self._other_session_notice else ""
        raw_pill = f"● {name_s}（{sum_s}{extra}）"
        if len(raw_pill) > 34:
            raw_pill = raw_pill[:33] + "…"
        self.btn_session_pill.setText(raw_pill)
        self.btn_session_pill.setToolTip(f"{name_s}（{sum_s}{extra}）\n点击看图切换其他图纸、给图纸起中文名或新建空白画布")
        self.setWindowTitle(f"ChemSmith — {name_s}")

    def _refresh_ui_state(self) -> None:
        s = self.canvas_view.snap or {}
        self._last_mtime_ns = int(s.get("mtime_ns", 0))
        self._update_session_pill()
        self._on_selection_changed(list(self.canvas_view.selected_names))

        # Sync preset combobox silently
        cur_p = str(s.get("preset") or "paper")
        p_map = {"thesis_a4": "thesis", "slide_16_9": "slide"}
        p_key = p_map.get(cur_p, cur_p)
        idx = self.cb_preset.findData(p_key)
        if idx >= 0 and idx != self.cb_preset.currentIndex():
            self.cb_preset.blockSignals(True)
            self.cb_preset.setCurrentIndex(idx)
            self.cb_preset.blockSignals(False)

        open_n = int(s.get("open_review_count", 0))
        prefs = s.get("learned_prefs") or []
        from .assistant_hub import list_inbox_tasks

        self._refresh_shell_status()

        inbox_items = list_inbox_tasks(status="open", home=self.state.home)
        notes = list(s.get("review_notes") or [])
        total_open = len(inbox_items) + open_n
        self.btn_ai_hub.setText(f"AI 协作 ({total_open})" if total_open else "AI 协作")
        self.btn_tab_tasks.setText(f"对话与批注 ({total_open})" if total_open else "对话与批注")
        self.btn_tab_prefs.setText(f"画风习惯 ({len(prefs)})" if prefs else "画风习惯")

        self.list_unified.clear()
        for n in notes:
            st_lbl = "待改" if n.get("status") == "open" else "已改"
            li = QListWidgetItem(f"[红笔 · {st_lbl}] {n.get('instruction', '')}")
            li.setData(Qt.ItemDataRole.UserRole, {"source": "redpen", "id": n.get("id")})
            li.setForeground(QColor("#b91c1c") if n.get("status") == "open" else QColor("#94a3b8"))
            self.list_unified.addItem(li)
        for t in inbox_items:
            tag_k = "截屏" if t.get("kind") == "screenshot" else "需求"
            li = QListWidgetItem(f"[{tag_k}] {t.get('title') or t.get('instruction')}")
            li.setData(Qt.ItemDataRole.UserRole, {"source": "inbox", "task": t})
            self.list_unified.addItem(li)
        has_queue = self.list_unified.count() > 0
        self.unified_queue_box.setVisible(has_queue)
        self._tasks_idle_spacer.setVisible(not has_queue)

        # Quietly show ground-glint sparks ONLY when canvas is completely empty and not in onboarding demo
        items_cnt = len(s.get("items") or [])
        show_sparks = (items_cnt == 0) and (not self._demo_active) and (not self._empty_spark_dismissed)
        self.empty_spark_bar.setVisible(show_sparks)

        self.list_prefs.clear()
        for p in prefs:
            prefix = "" if p.get("enabled", True) else "[已停用] "
            li = QListWidgetItem(f"{prefix}{p.get('summary', '')}")
            li.setData(Qt.ItemDataRole.UserRole, p.get("id"))
            if not p.get("enabled", True):
                li.setForeground(QColor("#94a3b8"))
            self.list_prefs.addItem(li)

        edits_list = s.get("live_edits") or []
        ecnt = len(edits_list)
        edit_sig = tuple(str(e.get("summary") or "") for e in edits_list)
        if ecnt > 0 and not getattr(self, "_demo_active", False) and edit_sig != self._teach_dismissed_sig:
            self.lbl_teach.setText(f"你刚才手动微调了 {ecnt} 处，要让 AI 以后都按这个习惯画吗？")
            self.teach_bar.setVisible(True)
        else:
            self.teach_bar.setVisible(False)
            if ecnt == 0:
                self._teach_dismissed_sig = ()

        cfs_list = s.get("conflicts") or []
        if cfs_list and not getattr(self, "_demo_active", False):
            self.btn_conflict_alert.setText(f"重叠 ({len(cfs_list)})")
            self.btn_conflict_alert.setVisible(True)
        else:
            self.btn_conflict_alert.setVisible(False)
            if self.canvas_view.show_conflict_boxes:
                self.canvas_view.show_conflict_boxes = False
                self.btn_conflict_alert.blockSignals(True)
                self.btn_conflict_alert.setChecked(False)
                self.btn_conflict_alert.blockSignals(False)

        self._sync_demo_story_ui(s)

        self.ai_bar.setVisible(self.canvas_view._ai_playing)

        # Update physical audit alert button & live valence warning on bottom bar
        phys = s.get("physical_facts") or {}
        icnt = int(phys.get("issue_count", 0))
        if icnt > 0 and not getattr(self, "_demo_active", False):
            self.btn_audit_alert.setText(f"体检提醒 ({icnt})")
            self.btn_audit_alert.setVisible(True)
        else:
            self.btn_audit_alert.setVisible(False)

        verrs = s.get("valence_errors") or []
        if verrs:
            self.lbl_valence_warn.setText(f"⚠ {verrs[0].get('message', '检测到化合价异常')}（共 {len(verrs)} 处）")
            self.lbl_valence_warn.setVisible(True)
        else:
            self.lbl_valence_warn.setVisible(False)

        # Show AI Visual Diff ribbon quietly when a fresh pre-AI checkpoint has diffs
        ai_diff = s.get("ai_diff") or {}
        d_cnt = int(ai_diff.get("changed_count", 0))
        d_ts = ai_diff.get("saved_ts")
        if d_cnt > 0 and d_ts != getattr(self, "_diff_dismissed_ts", None):
            self.lbl_diff_info.setText(f"AI 刚改动了 {d_cnt} 处（可按住对比改前轮廓或一键撤回）")
            self.diff_ribbon.setVisible(True)
        else:
            self.diff_ribbon.setVisible(False)

        # Sync reference screenshot onion-skin control strip
        ref_meta = s.get("reference_image")
        has_ref = isinstance(ref_meta, dict) and bool(ref_meta.get("path")) and Path(str(ref_meta["path"])).is_file()
        self.ctx_ref_w.setVisible(has_ref)
        if has_ref:
            self.chk_ref_vis.blockSignals(True)
            self.sld_ref_op.blockSignals(True)
            self.chk_ref_vis.setChecked(bool(ref_meta.get("visible", True)))
            self.sld_ref_op.setValue(max(10, min(85, int(round(float(ref_meta.get("opacity", 0.32)) * 100)))))
            self.chk_ref_vis.blockSignals(False)
            self.sld_ref_op.blockSignals(False)
        self._on_selection_changed(list(self.canvas_view.selected_names))

    def _on_preset_combo_changed(self, idx: int) -> None:
        key = str(self.cb_preset.itemData(idx) or "paper")
        self._act_change_preset(key)

    def _act_change_preset(self, preset_key: str) -> None:
        snap = self.state.change_preset(preset_key)
        self.canvas_view.reload_from_state(snap, fit=True)
        self._refresh_ui_state()
        self._on_status(f"已切换样式表为 {preset_key}")

    def _act_new(self) -> None:
        fp, _ = QFileDialog.getSaveFileName(self, "新建 ChemSmith 图纸", str(self.state.doc_path.parent / "untitled.csmith.json"), "ChemSmith 图纸 (*.csmith.json)")
        if not fp:
            return
        if not fp.endswith(".csmith.json"):
            fp += ".csmith.json"
        self._switch_to_session_doc(fp)

    def _act_open(self) -> None:
        fp, _ = QFileDialog.getOpenFileName(self, "打开化学图纸", str(self.state.doc_path.parent), "化学图纸 (*.csmith.json *.cdx *.cdxml);;所有文件 (*.*)")
        if not fp:
            return
        try:
            snap = self.state.import_local_file(fp)
            self._ipc.update_doc(self.state.doc_path)
            self._last_sync_ts = int(time.time())
            self.canvas_view.reload_from_state(snap, fit=True)
            self._refresh_ui_state()
        except Exception as exc:
            QMessageBox.warning(self, "打开失败", str(exc))

    def _act_export(self) -> None:
        res = self.state.export_files()
        if res.get("ok"):
            self._on_status(f"已导出全套文件（CDX / PNG / SVG）：{res.get('cdx') or res.get('cdxml')}")
        else:
            QMessageBox.warning(self, "导出失败", str(res.get("error", "未知错误")))

    def _act_export_as(self, kind: str, *, dpi: int = 300, transparent: bool = False) -> None:
        base_stem = self.state.doc_path.name.replace(".csmith.json", "")
        meta = {
            "png": ("导出高清 PNG 图片", f"{base_stem}{'_transparent' if transparent else ''}.png", "PNG 图片 (*.png)"),
            "jpg": ("导出高清 JPG 图片", f"{base_stem}.jpg", "JPG 图片 (*.jpg *.jpeg)"),
            "svg": ("导出无损矢量 SVG", f"{base_stem}.svg", "矢量图 (*.svg)"),
            "cdx": ("另存为 ChemDraw 文件", f"{base_stem}.cdx", "ChemDraw 文件 (*.cdx)"),
        }
        dlg_title, def_name, flt = meta.get(kind, ("导出文件", f"{base_stem}.{kind}", "所有文件 (*.*)"))
        fp, _ = QFileDialog.getSaveFileName(self, dlg_title, str(self.state.doc_path.parent / def_name), flt)
        if not fp:
            return
        try:
            res = self.state.export_single_file(kind, fp, dpi=dpi, transparent=transparent)
            if res.get("ok"):
                self._on_status(f"已导出：{res.get('path')}")
            else:
                QMessageBox.warning(self, "导出失败", str(res.get("error", "未知错误")))
        except Exception as exc:
            QMessageBox.warning(self, "导出失败", str(exc))

    def _act_open_in_chemdraw(self) -> None:
        try:
            res = self.state.prepare_chemdraw_open()
            if not res.get("ok"):
                QMessageBox.warning(self, "打开失败", str(res.get("error", "无法生成 CDX 文件")))
                return
            cdx_p = Path(str(res["path"]))
            if os.name == "nt":
                try:
                    os.startfile(str(cdx_p))  # type: ignore[attr-defined]
                    self._on_status(f"已导出并用本机 ChemDraw 打开：{cdx_p.name}")
                except OSError:
                    subprocess.Popen(["explorer", "/select,", str(cdx_p)])
                    self._on_status(f"已导出 {cdx_p.name}（未检测到默认 ChemDraw 关联，已为你打开所在文件夹）")
            else:
                QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(str(cdx_p)))
                self._on_status(f"已导出并打开：{cdx_p.name}")
        except Exception as exc:
            QMessageBox.warning(self, "打开失败", str(exc))

    def _act_undo(self) -> None:
        self.state.undo()
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()
        self._on_status("已撤销")

    def _act_redo(self) -> None:
        snap = self.state.redo()
        self.canvas_view.reload_from_state(snap)
        self._refresh_ui_state()
        self._on_status("已重做")

    def _act_duplicate(self) -> None:
        if not self.canvas_view.selected_names:
            self._on_status("请先点选要克隆的分子或文字")
            return
        snap = self.state.duplicate_items(self.canvas_view.selected_names)
        self.canvas_view.reload_from_state(snap)
        self._refresh_ui_state()

    def _act_select_all(self) -> None:
        items = [i["name"] for i in (self.canvas_view.snap.get("items") or [])]
        if not items and self.canvas_view._ref_scene_rect is not None:
            items = ["__reference_image__"]
        self.canvas_view.selected_names = items
        self.canvas_view.selectionChanged.emit(list(self.canvas_view.selected_names))
        self.canvas_view.reload_from_state(self.canvas_view.snap)

    def _act_copy(self) -> None:
        res = self.state.copy_clipboard()
        self._on_status("已复制：直接去 ChemDraw 或 PPT 按 Ctrl+V 即可粘贴" if res.get("ok") else str(res.get("error", "复制失败")))

    def _grab_clipboard_image_path(self) -> Optional[Path]:
        img = QApplication.clipboard().image()
        if img.isNull():
            return None
        buf = QBuffer()
        buf.open(QIODevice.OpenModeFlag.WriteOnly)
        img.save(buf, "PNG")
        raw = bytes(buf.data())
        if not raw:
            return None
        return self.state.save_reference_image_bytes(raw, stem="clipboard_shot")

    def _act_paste(self) -> None:
        # Smart paste: ChemDraw structure first; if clipboard holds a screenshot image, launch Screenshot-to-Vector!
        res = self.state.paste_clipboard()
        if res.get("ok"):
            self.canvas_view.reload_from_state()
            self._refresh_ui_state()
            self._on_status("已从 ChemDraw 粘入当前画布")
            return
        shot_p = self._grab_clipboard_image_path()
        if shot_p is not None:
            self._open_screenshot_convert_flow(str(shot_p))
            return
        self._on_status("剪贴板里没有 ChemDraw 结构或截图（可先按 Win+Shift+S 截一张化学图再 Ctrl+V）")

    def _act_screenshot_to_vector(self) -> None:
        """InDraw-style native full-screen crosshair snipping: hide window -> crop region -> clean new canvas."""
        self.hide()
        QApplication.processEvents()
        QTimer.singleShot(180, self._begin_screen_snip)

    def _begin_screen_snip(self) -> None:
        scr = QApplication.screenAt(QtGui.QCursor.pos()) or QApplication.primaryScreen()
        if scr is None:
            self._bring_to_front()
            return
        pm = scr.grabWindow(0)
        ov = ScreenSnipOverlay(pm, scr.geometry())
        ov.captured.connect(self._on_screen_snipped)
        ov.cancelled.connect(self._bring_to_front)
        self._snip_overlay = ov
        ov.show()
        ov.raise_()
        ov.activateWindow()

    def _on_screen_snipped(self, cropped: QPixmap) -> None:
        self._snip_overlay = None
        self._bring_to_front()
        buf = QBuffer()
        buf.open(QIODevice.OpenModeFlag.WriteOnly)
        cropped.save(buf, "PNG")
        raw = bytes(buf.data())
        if not raw:
            return
        self._ingest_screenshot_bytes_to_clean_canvas(raw, stem="snip")

    def _act_pick_image_to_vector(self) -> None:
        fp, _ = QFileDialog.getOpenFileName(
            self,
            "选择化学截图或文献图片",
            str(self.state.doc_path.parent),
            "图片文件 (*.png *.jpg *.jpeg *.bmp *.webp);;所有文件 (*.*)",
        )
        if fp:
            self._open_screenshot_convert_flow(fp)

    def _ingest_screenshot_bytes_to_clean_canvas(self, raw_png: bytes, *, stem: str = "snip") -> None:
        cap_dir = Path.home() / "Documents" / "ChemSmith" / "captures"
        cap_dir.mkdir(parents=True, exist_ok=True)
        stamp = time.strftime("%H%M%S")
        new_doc = (cap_dir / f"capture_{stamp}.csmith.json").resolve()
        cur_preset = str((self.canvas_view.snap or {}).get("preset") or "paper")
        p_map = {"thesis_a4": "thesis", "slide_16_9": "slide"}
        self.state.switch_doc(new_doc, preset=p_map.get(cur_preset, cur_preset))
        set_doc_display_title(new_doc, f"截屏识别 {time.strftime('%H:%M')}")
        self._ipc.update_doc(self.state.doc_path)
        self.canvas_view.selected_names.clear()
        img_p = self.state.save_reference_image_bytes(raw_png, stem=stem)
        self._open_screenshot_convert_flow(str(img_p), already_clean_canvas=True)

    def _open_screenshot_convert_flow(self, image_path_str: str, *, already_clean_canvas: bool = False) -> None:
        from .assistant_hub import add_inbox_task, load_assistant_slot

        img_p = Path(image_path_str).expanduser().resolve()
        if not img_p.is_file():
            return
        # Always open a clean dedicated canvas if the current canvas already has structures (never mash onto an old scheme!)
        has_existing = bool((self.canvas_view.snap or {}).get("items"))
        if not already_clean_canvas and has_existing:
            raw_bytes = img_p.read_bytes()
            self._ingest_screenshot_bytes_to_clean_canvas(raw_bytes, stem=img_p.stem[:18] or "shot")
            return

        self._pending_snip_image = img_p
        self._pending_handoff_prompt = ""
        snap = self.state.set_reference_image(img_p, opacity=0.45, visible=True, mode="overlay", note="截屏原图")
        task = add_inbox_task(
            "将截取的文献化学图片完整还原为可编辑矢量图纸",
            kind="screenshot",
            title=f"截屏识图 {time.strftime('%H:%M')}",
            doc_path=self.state.doc_path,
            image_path=img_p,
            home=self.state.home,
        )
        self._pending_snip_task_id = str(task["id"])
        self.canvas_view.reload_from_state(snap, fit=True)
        self._refresh_ui_state()

        from .vision_import import load_vision_config

        vcfg = load_vision_config(home=self.state.home)
        if str(vcfg.get("api_key") or "").strip():
            self._act_snip_direct_convert()
            return

        sh = self._get_live_dispatch_shell()
        if sh is not None:
            hname = str(sh.get("host_name") or "AI 客户端")
            self.lbl_snip_msg.setText(f"已截屏并存入待画箱：点右侧直接发给 {hname} 当前会话开始还原")
            self.btn_snip_direct.setText(f"直接发给 {hname}")
            self.btn_snip_direct.setVisible(True)
        else:
            self.lbl_snip_msg.setText("已截屏并存入待画箱：点右侧复制指令贴进你的 AI 聊天窗，或在反重力 / DSH 开侧栏自动直连")
            self.btn_snip_direct.setVisible(False)
        self.btn_snip_agent.setText("复制指令（去聊天窗 Ctrl+V）")
        self.btn_snip_agent.setStyleSheet("")
        self.btn_snip_agent.setVisible(True)
        self.snip_bar.setVisible(True)
        self._on_status("截图已存入待画箱并铺入新画布，可立即发给 AI 或继续看文献")

    def _get_live_dispatch_shell(self) -> Optional[Dict[str, Any]]:
        from .shell_hub import get_preferred_dispatch_shell

        sh = get_preferred_dispatch_shell(home=self.state.home)
        if sh and "chat.sendMessage" in (sh.get("capabilities") or []):
            return sh
        return None

    def _get_real_doc_path(self) -> Path:
        if self._demo_active and self._demo_orig_doc_path is not None:
            return self._demo_orig_doc_path
        return self.state.doc_path

    def _toggle_manual_drag_tile(self) -> None:
        self._manual_show_drag_tile = not self._manual_show_drag_tile
        self._refresh_shell_status()

    def _on_connect_tile_dragged(self, info: Dict[str, Any]) -> None:
        if self._demo_active:
            self._exit_live_demo(silent=True)
        self._on_status("已拖出画布连接卡：在任意 AI 聊天窗松手发送后，AI 就会接管当前画布")

    def _act_copy_connect_card(self) -> None:
        from .shell_hub import write_canvas_connect_card

        info = write_canvas_connect_card(self._get_real_doc_path(), home=self.state.home)
        QApplication.clipboard().setText(info["drag_text"])
        if self._demo_active:
            self._exit_live_demo(silent=True)
        self.btn_copy_connect_card.setText("✓ 已复制连接口令（去任意 AI 聊天窗 Ctrl+V）")
        self.btn_copy_connect_card.setStyleSheet("font-size:11px; color:#15803d; font-weight:600; padding:1px 2px;")
        QTimer.singleShot(
            3200,
            lambda: (
                self.btn_copy_connect_card.setText("或点此复制连接口令"),
                self.btn_copy_connect_card.setStyleSheet("font-size:11px; color:#2563eb; padding:1px 2px;"),
            ),
        )
        self._on_status("✓ 已复制画布连接口令：去任意 AI 聊天窗粘贴发送即可接通")

    def _refresh_shell_status(self) -> None:
        from .shell_hub import list_active_shells

        sh = self._get_live_dispatch_shell()
        if sh is not None:
            hname = str(sh.get("host_name") or "AI 客户端")
            slabel = str(sh.get("session_label") or "当前会话")
            sig = ("dispatch", hname, slabel, bool(self._manual_show_drag_tile))
            if sig == self._last_shell_sig:
                return
            self._last_shell_sig = sig
            self.shell_status_box.setVisible(True)
            self.shell_status_box.setStyleSheet(
                "QFrame { background:#f0fdf4; border:1px solid #bbf7d0; border-radius:8px; }"
            )
            self.lbl_drawer_assistant.setText(f"● 已直连：{hname} · {slabel}")
            self.lbl_drawer_assistant.setStyleSheet(
                "font-size:12px; font-weight:700; color:#166534; border:none; background:transparent;"
            )
            self.lbl_drawer_shell_sub.setText("直接写下要求回车发送，无需切换窗口或复制粘贴")
            self.lbl_drawer_shell_sub.setStyleSheet(
                "font-size:11px; color:#15803d; border:none; background:transparent;"
            )
            self.btn_switch_other_ai.setVisible(True)
            self.btn_switch_other_ai.setText("收起磁贴" if self._manual_show_drag_tile else "换连其他 AI")
            self.connect_drag_box.setVisible(self._manual_show_drag_tile)
            self.btn_inbox_dispatch.setText(f"直接发给 {hname}")
            self.btn_inbox_copy.setVisible(True)
            return

        # No push-capable shell yet: check if a background host or MCP server is alive
        live_any = list_active_shells(home=self.state.home)
        if live_any:
            hname = str(live_any[0].get("host_name") or "AI 客户端")
            sig = ("live_any", hname)
            if sig == self._last_shell_sig:
                return
            self._last_shell_sig = sig
            self.shell_status_box.setVisible(True)
            self.shell_status_box.setStyleSheet(
                "QFrame { background:#f0f9ff; border:1px solid #bae6fd; border-radius:8px; }"
            )
            self.lbl_drawer_assistant.setText(f"○ 已检测到 {hname} 在运行")
            self.lbl_drawer_assistant.setStyleSheet(
                "font-size:12px; font-weight:700; color:#0369a1; border:none; background:transparent;"
            )
            self.lbl_drawer_shell_sub.setText("拖下方卡片进对话即可接管本画布；AI 画图时本窗口会自动刷新")
            self.lbl_drawer_shell_sub.setStyleSheet(
                "font-size:11px; color:#0284c7; border:none; background:transparent;"
            )
            self.btn_switch_other_ai.setVisible(False)
        else:
            sig = ("none",)
            if sig == self._last_shell_sig:
                return
            self._last_shell_sig = sig
            self.shell_status_box.setVisible(False)

        self.connect_drag_box.setVisible(True)
        self.btn_inbox_dispatch.setText("复制指令")
        self.btn_inbox_copy.setVisible(False)

    def _refresh_ai_host_badge(self) -> List[str]:
        """Update top-bar live AI host status badge using real disk-verified detection."""
        hosts = self._detect_local_ai_hosts()
        if not hasattr(self, "btn_ai_connect_status"):
            return hosts
        if hosts:
            lbl = f"已连接 {hosts[0]}" if len(hosts) == 1 else f"已连接 {len(hosts)} 个 AI"
            self.btn_ai_connect_status.setText(lbl)
            self.btn_ai_connect_status.setStyleSheet(
                "QPushButton { background:#f0fdf4; color:#15803d; border:1px solid #bbf7d0; "
                "border-radius:6px; padding:4px 10px; font-size:12px; font-weight:500; }"
                "QPushButton:hover { background:#dcfce7; }"
            )
        else:
            self.btn_ai_connect_status.setText("连接 AI")
            self.btn_ai_connect_status.setStyleSheet(
                "QPushButton { background:#eff6ff; color:#1d4ed8; border:1px solid #bfdbfe; "
                "border-radius:6px; padding:4px 10px; font-size:12px; font-weight:500; }"
                "QPushButton:hover { background:#dbeafe; }"
            )
        return hosts

    def _act_reintegrate_ai_hosts(self) -> None:
        dlg = AiHostConnectDialog(self.state.home, self, doc_path=self.state.doc_path)
        dlg.hostsChanged.connect(self._refresh_ai_host_badge)
        dlg.exec()
        self._refresh_ai_host_badge()

    def _send_prompt_via_shell_or_clipboard(
        self,
        prompt: str,
        *,
        button: Optional[QPushButton] = None,
        ribbon_label: Optional[QLabel] = None,
        restore_btn_text: Optional[str] = None,
    ) -> bool:
        """Send directly into the active thin host shell with real delivery confirmation; fallback cleanly to clipboard."""
        from .shell_hub import enqueue_shell_message, get_shell_message

        sh = self._get_live_dispatch_shell()
        if sh is None:
            QApplication.clipboard().setText(prompt)
            if button is not None:
                orig = restore_btn_text or button.text()
                button.setText("✓ 已复制（去聊天窗 Ctrl+V）")
                button.setStyleSheet("background:#dcfce7; border:1px solid #86efac; color:#166534; font-weight:600;")
                QTimer.singleShot(
                    3200,
                    lambda b=button, t=orig: (b.setText(t), b.setStyleSheet(""), self._refresh_shell_status()),
                )
            if ribbon_label is not None:
                ribbon_label.setText("✓ 指令已复制进剪贴板：切回你的任意 AI 聊天窗按 Ctrl+V 回车即可")
            self._on_status("✓ 已复制指令：切回任意 AI 聊天窗按 Ctrl+V 回车即可")
            return False

        hname = str(sh.get("host_name") or "AI 客户端")
        msg = enqueue_shell_message(
            prompt,
            doc_path=self.state.doc_path,
            target_shell_id=str(sh.get("shell_id") or ""),
            source="desktop",
            home=self.state.home,
        )
        msg_id = str(msg["id"])
        if button is not None:
            button.setText(f"正在送进 {hname}…")
            button.setEnabled(False)
        if ribbon_label is not None:
            ribbon_label.setText(f"正在免切换送进 {hname} 当前会话…")
        self._on_status(f"正在送进 {hname} 当前会话…")

        attempts = {"n": 0}

        def _check_ack() -> None:
            attempts["n"] += 1
            cur = get_shell_message(msg_id, home=self.state.home) or {}
            st = str(cur.get("status") or "pending")
            if st == "delivered":
                if button is not None:
                    button.setEnabled(True)
                    button.setText(f"✓ 已直达 {hname}")
                    button.setStyleSheet("background:#dcfce7; border:1px solid #86efac; color:#166534; font-weight:600;")
                    QTimer.singleShot(
                        2800,
                        lambda b=button: (b.setStyleSheet(""), self._refresh_shell_status()),
                    )
                if ribbon_label is not None:
                    ribbon_label.setText(f"✓ 已直接送进 {hname} 当前会话，AI 马上就会开始画")
                self._on_status(f"✓ 已直接送进 {hname} 当前会话，无需切换窗口")
                return
            if st == "failed" or attempts["n"] >= 14:
                QApplication.clipboard().setText(prompt)
                if button is not None:
                    button.setEnabled(True)
                    button.setText("已复制到剪贴板（Ctrl+V）")
                    QTimer.singleShot(3000, lambda b=button: (b.setStyleSheet(""), self._refresh_shell_status()))
                if ribbon_label is not None:
                    ribbon_label.setText(f"{hname} 侧栏暂未应答，已自动复制指令，去聊天窗 Ctrl+V 即可")
                self._on_status(f"{hname} 侧栏暂未应答，已自动复制到剪贴板")
                return
            QTimer.singleShot(240, _check_ack)

        QTimer.singleShot(240, _check_ack)
        return True

    def _act_snip_dispatch_assistant(self) -> None:
        from .assistant_hub import build_inbox_handoff_prompt
        from .vision_import import load_vision_config

        if str(load_vision_config(home=self.state.home).get("api_key") or "").strip():
            self._act_snip_direct_convert()
            return
        task_stub = {
            "id": self._pending_snip_task_id or "t1",
            "image_path": str(self._pending_snip_image) if self._pending_snip_image else "",
            "doc_path": str(self.state.doc_path),
            "instruction": "将截取的化学图还原为可编辑矢量",
        }
        prompt = build_inbox_handoff_prompt(single_task=task_stub, home=self.state.home)
        self._send_prompt_via_shell_or_clipboard(prompt, button=self.btn_snip_direct, ribbon_label=self.lbl_snip_msg)

    def _act_snip_direct_convert(self) -> None:
        from .vision_import import convert_screenshot_via_api, load_vision_config

        if self._pending_snip_image is None or not self._pending_snip_image.is_file():
            ref_m = (self.canvas_view.snap or {}).get("reference_image")
            if isinstance(ref_m, dict) and ref_m.get("path"):
                self._pending_snip_image = Path(str(ref_m["path"]))
        if self._pending_snip_image is None or not self._pending_snip_image.is_file():
            return
        cfg = load_vision_config(home=self.state.home)
        if not cfg.get("api_key", "").strip():
            self._act_open_assistant_slot()
            return
        self.lbl_snip_msg.setText("正在识别截图里的化学结构与反应条件，请稍候几秒…")
        self.btn_snip_direct.setVisible(False)
        self.btn_snip_agent.setVisible(False)
        self.snip_bar.setVisible(True)
        img_p = self._pending_snip_image
        doc_p = self.state.doc_path
        cur_p = str((self.canvas_view.snap or {}).get("preset") or "paper")
        p_map = {"thesis_a4": "thesis", "slide_16_9": "slide"}
        preset_key = p_map.get(cur_p, cur_p)

        def _worker() -> None:
            res = convert_screenshot_via_api(img_p, doc_p, preset=preset_key, home=self.state.home)
            self.visionConvertDone.emit(res)

        threading.Thread(target=_worker, daemon=True).start()

    def _on_vision_api_done(self, res: Dict[str, Any]) -> None:
        if res.get("ok"):
            if self._pending_snip_task_id:
                try:
                    from .assistant_hub import resolve_inbox_task

                    resolve_inbox_task(self._pending_snip_task_id, reply="视觉 API 直出完成", home=self.state.home)
                except Exception:
                    pass
                self._pending_snip_task_id = None
            self.snip_bar.setVisible(False)
            self.canvas_view.reload_from_state(fit=True)
            self._refresh_ui_state()
            self._on_status("截屏已转为可编辑矢量，已保留原图半透明叠底方便核对")
        else:
            self.lbl_snip_msg.setText(f"直连识别未完成：{res.get('error', '请检查接口')}（也可直接点右侧复制给任意 AI）")
            self.btn_snip_direct.setVisible(True)
            self.btn_snip_agent.setVisible(True)
            self.snip_bar.setVisible(True)

    def _act_snip_handoff_agent(self) -> None:
        from .assistant_hub import build_inbox_handoff_prompt

        prompt = ""
        img_p = self._pending_snip_image
        if img_p is None:
            ref_m = (self.canvas_view.snap or {}).get("reference_image")
            if isinstance(ref_m, dict) and ref_m.get("path"):
                img_p = Path(str(ref_m["path"]))
        if self._pending_handoff_prompt:
            prompt = self._pending_handoff_prompt
        elif img_p is not None and img_p.is_file():
            task_stub = {
                "id": self._pending_snip_task_id or "t1",
                "image_path": str(img_p),
                "doc_path": str(self.state.doc_path),
            }
            prompt = build_inbox_handoff_prompt(single_task=task_stub, home=self.state.home)
        else:
            prompt = self._build_unified_handoff_prompt()
        QApplication.clipboard().setText(prompt)
        self.btn_snip_agent.setText("✓ 已复制！切回聊天窗 Ctrl+V")
        self.btn_snip_agent.setStyleSheet("background:#dcfce7; border:1px solid #86efac; color:#166534; font-weight:600;")
        self.lbl_snip_msg.setText("✓ 指令已复制进剪贴板：切回你的任意 AI 聊天窗按 Ctrl+V 回车，AI 就会往这张画布直播画图")
        self._on_status("✓ 已复制到剪贴板：切回聊天窗按 Ctrl+V 回车即可")

    def _maybe_show_first_run_welcome(self) -> None:
        from .assistant_hub import is_onboarding_dismissed

        if not self._force_demo and is_onboarding_dismissed(home=self.state.home):
            return
        # Never interrupt when launched directly onto an existing populated figure (unless --demo explicitly requested)
        if not self._force_demo:
            try:
                snap = self.state.snapshot()
                if snap.get("items"):
                    return
            except Exception:
                pass
        self._force_demo = False
        self._start_live_demo()

    def _dismiss_empty_spark(self) -> None:
        self._empty_spark_dismissed = True
        self.empty_spark_bar.setVisible(False)

    def _act_copy_stoich_spark(self) -> None:
        phrase = "帮我把这套反应式按 0.5 mmol 算一份实验投料表，包含折叠缩写、催化剂毫克数和溶剂毫升数。"
        QApplication.clipboard().setText(phrase)
        self._switch_drawer_tab(0)
        self.right_drawer.setVisible(True)
        self.btn_ai_hub.setChecked(True)
        self.connect_drag_tile.flash_highlight()
        self._on_status("✓ 已复制口语指令，直接粘进你的 AI 聊天窗发给它就行")

    def eventFilter(self, obj: QtCore.QObject, ev: QtCore.QEvent) -> bool:
        if (
            hasattr(self, "canvas_view")
            and obj is self.canvas_view.viewport()
            and ev.type() in (QtCore.QEvent.Type.Resize, QtCore.QEvent.Type.Show)
        ):
            self._reposition_tour_overlay()
        return super().eventFilter(obj, ev)

    def _update_tour_step_pills(self, step_idx: int) -> None:
        """Update minimal step indicator pills (1, 2, 3) on the floating onboarding card."""
        labels = ("1 画反应", "2 圈改与投料", "3 连接 AI")
        for i, pl in enumerate(self._tour_step_pills):
            step_num = i + 1
            if step_num < step_idx:
                pl.setText(f"{labels[i]} ✓")
                pl.setStyleSheet(
                    "background:#f0fdf4; color:#15803d; border-radius:6px; "
                    "padding:2px 9px; font-size:11.5px; font-weight:600;"
                )
            elif step_num == step_idx:
                pl.setText(labels[i])
                pl.setStyleSheet(
                    "background:#eff6ff; color:#1d4ed8; border:1px solid #bfdbfe; border-radius:6px; "
                    "padding:2px 9px; font-size:11.5px; font-weight:600;"
                )
            else:
                pl.setText(labels[i])
                pl.setStyleSheet(
                    "background:#f8fafc; color:#94a3b8; border-radius:6px; "
                    "padding:2px 9px; font-size:11.5px; font-weight:500;"
                )

    def _reposition_tour_overlay(self) -> None:
        """Position the 3-step onboarding card centered over canvas (Step 1) or docked cleanly at bottom (Steps 2–3)."""
        if not hasattr(self, "canvas_view") or not hasattr(self, "demo_chat_strip"):
            return
        vp = self.canvas_view.viewport()
        if vp is None:
            return
        vw, vh = max(320, vp.width()), max(240, vp.height())
        if hasattr(self, "_tour_backdrop"):
            self._tour_backdrop.setGeometry(0, 0, vw, vh)
        if not self._demo_active or not self.demo_chat_strip.isVisible():
            return
        if self._demo_stage == 0:
            card_w = min(500, max(360, vw - 48))
            self.demo_chat_strip.setFixedWidth(card_w)
            self.demo_chat_strip.layout().activate()
            self.demo_chat_strip.adjustSize()
            sh_h = self.demo_chat_strip.sizeHint().height()
            hfw = self.demo_chat_strip.heightForWidth(card_w)
            card_h = min(vh - 32, max(172, max(sh_h, hfw) + 14))
            cx = max(12, (vw - card_w) // 2)
            cy = max(16, (vh - card_h) // 2 - 8)
            self.demo_chat_strip.setGeometry(cx, cy, card_w, card_h)
            self._tour_backdrop.setVisible(True)
            self._tour_backdrop.raise_()
            self.demo_chat_strip.raise_()
            self.canvas_view._demo_bottom_reserve_px = 0
        else:
            card_w = min(560, max(380, vw - 36))
            self.demo_chat_strip.setFixedWidth(card_w)
            self.demo_chat_strip.layout().activate()
            self.demo_chat_strip.adjustSize()
            sh_h = self.demo_chat_strip.sizeHint().height()
            hfw = self.demo_chat_strip.heightForWidth(card_w)
            card_h = min(int(vh * 0.42), max(126, max(sh_h, hfw) + 14))
            cx = max(12, (vw - card_w) // 2)
            cy = max(16, vh - card_h - 18)
            self.demo_chat_strip.setGeometry(cx, cy, card_w, card_h)
            self._tour_backdrop.setVisible(False)
            self.demo_chat_strip.raise_()
            self.canvas_view._demo_bottom_reserve_px = card_h + 72

    def _act_copy_tour_connect_prompt(self) -> None:
        from .assistant_hub import get_first_run_copy_prompt

        QApplication.clipboard().setText(get_first_run_copy_prompt())
        self.btn_tour_copy_link.setText("已复制，去粘贴")
        self.connect_drag_tile.flash_highlight()
        self._on_status("已复制连接口令，粘贴发给你的 AI 即可")

    def _detect_local_ai_hosts(self) -> List[str]:
        from .host_integrate import inspect_host_integrations

        st = inspect_host_integrations()
        hosts: List[str] = []
        if st.get("dsh_mcp_profiles") and st.get("dsh_cmd_valid"):
            hosts.append("DSH")
        if st.get("cursor_mcp") and st.get("cursor_cmd_valid"):
            hosts.append("Cursor")
        if (st.get("claude_mcp") and st.get("claude_cmd_valid")) or st.get("claude_skill"):
            hosts.append("Claude")
        if st.get("antigravity_mcp") and st.get("antigravity_cmd_valid"):
            hosts.append("Antigravity")
        if st.get("codex_skill"):
            hosts.append("Codex")
        return hosts

    def _start_live_demo(self) -> None:
        """Clean 3-step interactive onboarding floating over the canvas (never touches user files)."""
        from .workbench.canvas import Canvas
        from .workbench.paths import get_chemsmith_home

        if not self._demo_active:
            self._demo_orig_doc_path = self.state.doc_path
        self._demo_active = True
        self._demo_completed = False
        self._demo_stage = 0
        self._demo_wb = Canvas(preset="slide")
        self.empty_spark_bar.setVisible(False)
        self.canvas_view._demo_zoom_cap = 1.24
        self.canvas_view._demo_bottom_reserve_px = 0

        self._switch_drawer_tab(0)
        self.right_drawer.setVisible(True)
        self.btn_ai_hub.setChecked(True)

        # Keep canvas clean: hide heavy black top banner during quiet spotlight card onboarding
        self.demo_banner.setVisible(False)

        self._update_tour_step_pills(1)
        self.lbl_tour_title.setText("快速了解 ChemSmith")
        self.lbl_tour_title.setVisible(True)
        self.lbl_demo_human.setText("在 AI 聊天窗里直接描述结构或反应，画布会同步画出，之后随时可以拖动微调或用红笔圈改。")
        self.lbl_demo_ai.setVisible(False)
        self.btn_demo_prompt.setText("演示：画一组 Suzuki 偶联反应")
        self.btn_demo_prompt.setVisible(True)
        self.btn_tour_skip_top.setVisible(True)
        self._tour_step3_row.setVisible(False)
        self._tour_footer_row.setVisible(True)
        self.btn_tour_copy_link.setText("复制连接口令")
        self.demo_chat_strip.setVisible(True)

        try:
            demo_doc_p = get_chemsmith_home(self.state.home) / "_onboarding_demo.csmith.json"
            self._demo_wb.save_doc(demo_doc_p)
            self.state.switch_doc(demo_doc_p, preset="slide")
            remove_live_doc(demo_doc_p, home=self.state.home)
            self._update_session_pill()

            self.canvas_view._ai_queue.clear()
            self.canvas_view._ai_anim.stop()
            self.canvas_view._ai_dwell_timer.stop()
            self.canvas_view._ai_playing = False
            blank_svg = '<svg xmlns="http://www.w3.org/2000/svg" width="520" height="240" viewBox="0 0 520 240"></svg>'
            self.canvas_view._render_svg_onto_scene(blank_svg, 520.0, 240.0, draw_overlays=False)
            self.canvas_view.fit_to_window()
            self.canvas_view._fitted_once = True
            self._reposition_tour_overlay()
            QTimer.singleShot(30, self._reposition_tour_overlay)
        except Exception as exc:
            self._exit_live_demo(silent=True)
            self._on_status(f"演示启动跳过：{exc}")

    def _advance_zelda_demo_step(self) -> None:
        """Execute step 1 (oral reaction drawing) or step 2 (in-place STol + full stoichiometry table) on user click."""
        if not self._demo_active:
            return
        from .publishing import generate_reaction_stoich_table
        from .reaction_workflow import derive_reaction_step
        from .surgical import grow_substituent
        from .workbench.mol import Mol
        from .workbench.paths import get_chemsmith_home

        wb = self._demo_wb
        bl = max(1.0, float(wb.bond_length))
        demo_doc_p = get_chemsmith_home(self.state.home) / "_onboarding_demo.csmith.json"

        try:
            if self._demo_stage == 0:
                self._demo_stage = 1
                self.btn_demo_prompt.setVisible(False)
                self.lbl_tour_title.setVisible(False)
                self._tour_footer_row.setVisible(False)
                self.lbl_tour_badge.setText("演示中…")
                self.lbl_demo_human.setText("正在演示：绘制 Suzuki 偶联反应式与条件标注。")
                self.lbl_demo_ai.setVisible(False)
                self._reposition_tour_overlay()

                sm = Mol.stamp("Brc1ccccc1")
                h_sm = wb.place(sm, at=(0.0, 0.0), name="PhBr (1a)")
                wb.text("1a", below=h_sm, gap=0.38 * bl, name="demo_lbl_1a")
                bb1 = h_sm.bbox
                frame1 = StudioState.render_doc_to_svg_frame(
                    wb.to_doc(),
                    label="绘制底物 1a",
                    target_bbox_bl=[bb1[0] / bl, bb1[1] / bl, bb1[2] / bl, bb1[3] / bl],
                )
                frame1["anim_ms"] = 780
                frame1["dwell_ms"] = 450

                derive_reaction_step(
                    wb,
                    "PhBr (1a)",
                    product_name="Product (2a)",
                    replace={"Br": "Ph"},
                    above="Pd(PPh3)4 (5 mol%), K2CO3 (2.0 eq)",
                    below="PhB(OH)2, THF (0.1 M), 80 °C",
                    product_label="2a",
                    yield_note="92%",
                )
                wb.save_doc(demo_doc_p)
                self.state.switch_doc(demo_doc_p, preset="slide")
                remove_live_doc(demo_doc_p, home=self.state.home)
                self._update_session_pill()

                bb2 = wb.get("Product (2a)").bbox
                frame2 = StudioState.render_doc_to_svg_frame(
                    wb.to_doc(),
                    label="补全反应箭头与产物 2a",
                    target_bbox_bl=[bb2[0] / bl, bb2[1] / bl, bb2[2] / bl, bb2[3] / bl],
                )
                frame2["anim_ms"] = 820
                frame2["dwell_ms"] = 350

                self.canvas_view.enqueue_ai_step(frame1)
                self.canvas_view.enqueue_ai_step(frame2)

            elif self._demo_stage == 2:
                self._demo_stage = 3
                self.btn_demo_prompt.setVisible(False)
                self._tour_footer_row.setVisible(False)
                self.lbl_tour_badge.setText("演示中…")
                self.lbl_demo_human.setText("正在演示：按红笔批注修改产物对位并生成 0.5 mmol 投料表。")
                self.lbl_demo_ai.setVisible(False)
                self._reposition_tour_overlay()

                prod_mol = wb.get("Product (2a)").mol
                para_nid = max(
                    prod_mol._nodes.items(),
                    key=lambda kv: float(kv[1].get("x", 0.0)),
                )[0]
                p_nd = prod_mol._nodes[para_nid]
                px_r, py_r = float(p_nd["x"]), float(p_nd["y"])
                wb.add_review_note(
                    "把对位改挂蓝色 STol 并算投料",
                    kind="redpen",
                    target="Product (2a)",
                    bbox_bl=[(px_r - 18.0) / bl, (py_r - 18.0) / bl, (px_r + 18.0) / bl, (py_r + 18.0) / bl],
                    category="structure_edit",
                )
                frame_red = StudioState.render_doc_to_svg_frame(
                    wb.to_doc(),
                    label="标记产物对位修改",
                    target_bbox_bl=[(px_r - 22.0) / bl, (py_r - 22.0) / bl, (px_r + 22.0) / bl, (py_r + 22.0) / bl],
                )
                frame_red["anim_ms"] = 620
                frame_red["dwell_ms"] = 520

                for rn in getattr(wb, "review_notes", ()):
                    if isinstance(rn, dict):
                        rn["status"] = "resolved"
                grow_substituent(wb, "Product (2a)", para_nid, "STol", color="#1D4ED8")
                generate_reaction_stoich_table(wb, limiting_mmol=0.50, place_on_canvas=True)
                wb.save_doc(demo_doc_p)
                self.state.switch_doc(demo_doc_p, preset="slide")
                remove_live_doc(demo_doc_p, home=self.state.home)
                self._update_session_pill()

                tbl_bb = wb.get("stoichiometry_table").bbox
                frame3 = StudioState.render_doc_to_svg_frame(
                    wb.to_doc(),
                    label="添加对位 STol 并生成投料表",
                    target_bbox_bl=[tbl_bb[0] / bl, tbl_bb[1] / bl, tbl_bb[2] / bl, tbl_bb[3] / bl],
                )
                frame3["anim_ms"] = 850
                frame3["dwell_ms"] = 350
                self.canvas_view.enqueue_ai_step(frame_red)
                self.canvas_view.enqueue_ai_step(frame3)
        except Exception as exc:
            self._on_status(f"演示步骤跳过：{exc}")
            self._finish_zelda_demo()

    def _finish_zelda_demo(self) -> None:
        self._demo_stage = 4
        self._demo_completed = True
        self.btn_demo_prompt.setVisible(False)
        self.btn_tour_skip_top.setVisible(False)
        self.lbl_tour_title.setVisible(False)
        self._tour_footer_row.setVisible(False)
        self._tour_step3_row.setVisible(True)
        try:
            from .assistant_hub import mark_onboarding_dismissed

            mark_onboarding_dismissed(True, home=self.state.home)
        except Exception:
            pass
        self._update_tour_step_pills(3)
        self.demo_banner.setVisible(False)
        hosts = self._refresh_ai_host_badge()
        if hosts:
            self.lbl_demo_human.setText(f"已连接 {'、'.join(hosts)}。回到聊天窗直接描述想画的结构或反应即可开始。")
            self.btn_tour_connect_center.setText("管理连接")
        else:
            self.lbl_demo_human.setText("点「连接 AI」接入本机助手，或将右侧蓝色卡片拖进任意聊天窗。")
            self.btn_tour_connect_center.setText("连接 AI")
        self.lbl_demo_ai.setVisible(False)
        self._reposition_tour_overlay()
        self.canvas_view.fit_to_window()
        self.connect_drag_tile.flash_highlight()
        self._on_status("引导已完成，可以开始画图")

    def _on_ai_step_started(self, step: Dict[str, Any]) -> None:
        if self._demo_active:
            if step.get("demo_human"):
                self.lbl_demo_human.setText(str(step["demo_human"]))
            if step.get("demo_ai"):
                self.lbl_demo_ai.setText(str(step["demo_ai"]))
            self._reposition_tour_overlay()

    def _on_ai_queue_finished(self) -> None:
        if not self._demo_active or self._demo_completed:
            return
        if self._demo_stage == 1:
            self._demo_stage = 2
            self._update_tour_step_pills(2)
            self.lbl_demo_human.setText("画好的分子随时可以拖动微调，也可以用左侧红笔圈出局部让 AI 修改。")
            self.lbl_demo_ai.setVisible(False)
            self.btn_demo_prompt.setText("演示：红笔圈改基团并生成投料表")
            self.btn_demo_prompt.setVisible(True)
            self._tour_footer_row.setVisible(False)
            self._reposition_tour_overlay()
            self.canvas_view.fit_to_window()
            self._on_status("点击按钮演示红笔圈改与投料表生成")
        elif self._demo_stage == 3:
            self._finish_zelda_demo()

    def _on_proposal_accepted(self, prop: Dict[str, Any]) -> None:
        if not self._demo_active:
            return
        self._finish_zelda_demo()

    def _cleanup_demo_state(self, *, restore_orig: bool) -> None:
        from .assistant_hub import mark_onboarding_dismissed
        from .workbench.paths import get_chemsmith_home

        self._demo_active = False
        self._demo_completed = False
        self._demo_stage = 0
        self.canvas_view._demo_zoom_cap = None
        self.canvas_view._demo_bottom_reserve_px = 0
        self.demo_banner.setVisible(False)
        self.demo_chat_strip.setVisible(False)
        self.btn_demo_prompt.setVisible(False)
        self._tour_step3_row.setVisible(False)
        if hasattr(self, "_tour_backdrop"):
            self._tour_backdrop.setVisible(False)
        if self.canvas_view._ai_playing:
            self.canvas_view.skip_ai_playback()
        try:
            mark_onboarding_dismissed(True, home=self.state.home)
        except Exception:
            pass
        demo_doc_p = get_chemsmith_home(self.state.home) / "_onboarding_demo.csmith.json"
        remove_live_doc(demo_doc_p, home=self.state.home)
        if restore_orig and self._demo_orig_doc_path is not None:
            orig_p = self._demo_orig_doc_path
            self._demo_orig_doc_path = None
            # Guard against legacy leftover _onboarding_demo path
            if orig_p.name == "_onboarding_demo.csmith.json":
                orig_p = _resolve_initial_doc(None, self.state.home)
            self.state.switch_doc(orig_p)
            self._ipc.update_doc(self.state.doc_path)
            self.canvas_view.selected_names.clear()
            self.canvas_view.reload_from_state(fit=True)
            self._refresh_ui_state()
        else:
            self._demo_orig_doc_path = None
        try:
            demo_doc_p.unlink(missing_ok=True)
        except Exception:
            pass

    def _exit_live_demo(self, *, silent: bool = False) -> None:
        if not self._demo_active:
            self.demo_banner.setVisible(False)
            return
        self._cleanup_demo_state(restore_orig=True)
        if not silent:
            self._on_status("已清空演示画布：现在可直接手画，或把右侧蓝色卡片拖进任意 AI 聊天窗开始画真图")

    def _act_open_welcome_onboarding(self) -> None:
        dlg = WelcomeOnboardingDialog(self.state.home, self)
        dlg.bindAssistantRequested.connect(self._act_open_assistant_slot)
        dlg.exec()

    def _act_open_assistant_slot(self) -> None:
        dlg = AssistantSlotDialog(self.state.home, self)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self._refresh_ui_state()
            from .assistant_hub import load_assistant_slot

            slot = load_assistant_slot(home=self.state.home)
            if slot.get("mode"):
                self._on_status(f"已绑定默认 AI 助手：{slot.get('name')}")
            else:
                self._on_status("已解除默认 AI 助手绑定")

    def _act_open_vision_settings(self) -> None:
        dlg = VisionApiSettingsDialog(self.state.home, self)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self._refresh_ui_state()
            self._on_status("已更新视觉识图 API 设置")

    def _add_manual_inbox_task(self) -> None:
        from .assistant_hub import add_inbox_task

        txt = self.ed_inbox_req.text().strip()
        if not txt:
            return
        add_inbox_task(txt, kind="request", doc_path=self.state.doc_path, home=self.state.home)
        self.ed_inbox_req.clear()
        self._refresh_ui_state()
        self._on_status("已加入离线待画箱")

    def _open_unified_item(self, item: QListWidgetItem) -> None:
        data = item.data(Qt.ItemDataRole.UserRole)
        if not isinstance(data, dict):
            return
        if data.get("source") == "inbox":
            t = data.get("task") or {}
            if t.get("doc_path") and Path(str(t["doc_path"])).is_file():
                self._switch_to_session_doc(str(t["doc_path"]))

    def _resolve_selected_unified(self) -> None:
        from .assistant_hub import resolve_inbox_task

        it = self.list_unified.currentItem()
        if not it:
            return
        data = it.data(Qt.ItemDataRole.UserRole)
        if not isinstance(data, dict):
            return
        if data.get("source") == "redpen" and data.get("id"):
            self.state.resolve_note(str(data["id"]))
            self.canvas_view.reload_from_state()
            self._refresh_ui_state()
        elif data.get("source") == "inbox":
            t = data.get("task") or {}
            if t.get("id"):
                resolve_inbox_task(str(t["id"]), home=self.state.home)
                self._refresh_ui_state()

    def _delete_selected_unified(self) -> None:
        from .assistant_hub import delete_inbox_task

        it = self.list_unified.currentItem()
        if not it:
            return
        data = it.data(Qt.ItemDataRole.UserRole)
        if not isinstance(data, dict):
            return
        if data.get("source") == "redpen" and data.get("id"):
            self.state.delete_note(str(data["id"]))
            self.canvas_view.reload_from_state()
            self._refresh_ui_state()
        elif data.get("source") == "inbox":
            t = data.get("task") or {}
            if t.get("id"):
                delete_inbox_task(str(t["id"]), home=self.state.home)
                self._refresh_ui_state()

    def _build_unified_handoff_prompt(self, *, extra_text: str = "") -> str:
        from .assistant_hub import build_inbox_handoff_prompt, list_inbox_tasks

        parts: List[str] = []
        s = self.canvas_view.snap or {}
        open_n = int(s.get("open_review_count", 0))
        dp = str(self._get_real_doc_path())
        typed = str(extra_text or "").strip()
        if typed:
            parts.append(f'请围绕 ChemSmith 画布图纸 "{dp}" 完成以下需求：{typed}')
        if open_n > 0:
            parts.append(f'我已在 ChemSmith 画板中标好了 {open_n} 处红笔意见，请运行 cs inspect --doc "{dp}" 查看红笔框并按要求修改。')
        inbox_items = list_inbox_tasks(status="open", home=self.state.home)
        if inbox_items:
            parts.append(build_inbox_handoff_prompt(home=self.state.home))
        if not parts:
            parts.append(f'我已在 ChemSmith 画板中准备好图纸，请运行 cs inspect --doc "{dp}" 查看当前状态并继续。')
        return "\n".join(parts)

    def _dispatch_unified_to_assistant(self) -> None:
        typed = self.ed_inbox_req.text().strip()
        prompt = self._build_unified_handoff_prompt(extra_text=typed)
        if typed:
            self.ed_inbox_req.clear()
        if self._demo_active:
            self._exit_live_demo(silent=True)
        self._send_prompt_via_shell_or_clipboard(prompt, button=self.btn_inbox_dispatch)

    def _copy_unified_handoff(self) -> None:
        typed = self.ed_inbox_req.text().strip()
        prompt = self._build_unified_handoff_prompt(extra_text=typed)
        if typed:
            self.ed_inbox_req.clear()
        if self._demo_active:
            self._exit_live_demo(silent=True)
        QApplication.clipboard().setText(prompt)
        self.btn_inbox_copy.setText("✓ 已复制！去聊天窗 Ctrl+V")
        self.btn_inbox_copy.setStyleSheet("background:#dcfce7; border:1px solid #86efac; color:#166534; font-weight:600;")
        QTimer.singleShot(
            3500,
            lambda: (
                self.btn_inbox_copy.setText("复制指令（去聊天窗 Ctrl+V）"),
                self.btn_inbox_copy.setStyleSheet(""),
            ),
        )
        self._on_status("✓ 已复制指令：切回任意 AI 聊天窗按 Ctrl+V 回车即可处理")

    def _act_clean_selected(self, *, enforce_chair: bool = False) -> None:
        mols = [
            n
            for n in self.canvas_view.selected_names
            if any(i["name"] == n and i["type"] == "mol" for i in (self.canvas_view.snap.get("items") or []))
        ]
        if not mols:
            # If nothing selected, clean all molecules on canvas cleanly (ChemDraw-like convenience)
            mols = [i["name"] for i in (self.canvas_view.snap.get("items") or []) if i["type"] == "mol"]
        if not mols:
            self._on_status("画布上还没有可规整的分子结构")
            return
        res = self.state.clean_structure(mols, preserve_templates=True, enforce_chair=enforce_chair)
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()
        self._on_status(str(res.get("summary") or "已完成结构规整"))

    def _on_ref_overlay_changed(self) -> None:
        ref_meta = (self.canvas_view.snap or {}).get("reference_image")
        if not isinstance(ref_meta, dict) or not ref_meta.get("path"):
            return
        snap = self.state.set_reference_image(
            ref_meta["path"],
            opacity=float(self.sld_ref_op.value()) / 100.0,
            visible=bool(self.chk_ref_vis.isChecked()),
            mode=str(ref_meta.get("mode") or "overlay"),
            note=str(ref_meta.get("note") or ""),
        )
        self.canvas_view.reload_from_state(snap)

    def _open_side_by_side_ref(self) -> None:
        ref_meta = (self.canvas_view.snap or {}).get("reference_image")
        if not isinstance(ref_meta, dict) or not ref_meta.get("path"):
            return
        img_p = Path(str(ref_meta["path"]))
        if not img_p.is_file():
            return
        if self._side_ref_dlg is None:
            self._side_ref_dlg = SideBySideRefDialog(img_p, self)
        else:
            self._side_ref_dlg.set_image(img_p)
        self._side_ref_dlg.show()
        self._side_ref_dlg.raise_()

    def _act_clear_reference_image(self) -> None:
        snap = self.state.clear_reference_image()
        self._pending_snip_image = None
        self.snip_bar.setVisible(False)
        if self._side_ref_dlg is not None:
            self._side_ref_dlg.hide()
        self.canvas_view.selected_names = [n for n in self.canvas_view.selected_names if n != "__reference_image__"]
        self.canvas_view.reload_from_state(snap)
        self._refresh_ui_state()
        self._on_status("已删除参考原图")

    def _act_open_generator(self) -> None:
        dlg = GenerateStructureDialog(self)
        if dlg.exec() != QDialog.DialogCode.Accepted:
            return
        raw_txt = dlg.ed_input.text().strip()
        if not raw_txt:
            return
        res = self.state.generate_or_handoff_ai(raw_txt, mode=dlg.selected_mode())
        if res.get("route") == "local":
            self.canvas_view.reload_from_state(res, fit=True)
            self._refresh_ui_state()
            self._on_status("已秒出结构并放入画布")
            return
        if res.get("route") == "ai_handoff":
            prompt = str(res.get("prompt") or "")
            self._pending_handoff_prompt = prompt
            self._pending_snip_image = None
            self._refresh_ui_state()
            sh = self._get_live_dispatch_shell()
            if sh is not None:
                self.btn_snip_direct.setVisible(False)
                self.btn_snip_agent.setText("复制指令备用")
                self.btn_snip_agent.setStyleSheet("")
                self.btn_snip_agent.setVisible(True)
                self.snip_bar.setVisible(True)
                self._send_prompt_via_shell_or_clipboard(prompt, ribbon_label=self.lbl_snip_msg)
                return
            QApplication.clipboard().setText(prompt)
            self._switch_drawer_tab(0)
            self.right_drawer.setVisible(True)
            self.btn_ai_hub.setChecked(True)
            self.lbl_snip_msg.setText(f"✓ 「{raw_txt[:22]}」已转为 AI 指令并复制进剪贴板！切回聊天窗按 Ctrl+V 回车即可画进本画布")
            self.btn_snip_direct.setVisible(False)
            self.btn_snip_agent.setText("✓ 已复制（切回聊天窗 Ctrl+V）")
            self.btn_snip_agent.setStyleSheet("background:#dcfce7; border:1px solid #86efac; color:#166534; font-weight:600;")
            self.btn_snip_agent.setVisible(True)
            self.snip_bar.setVisible(True)
            self._on_status("✓ 已自动转交 AI 并复制指令：切回聊天窗 Ctrl+V 回车即可")

    def _act_open_hrms(self) -> None:
        mols = [n for n in self.canvas_view.selected_names if any(i["name"] == n and i["type"] == "mol" for i in (self.canvas_view.snap.get("items") or []))]
        if not mols:
            self._on_status("请先点选画布上的一个分子再查看 HRMS")
            return
        res = self.state.analyze_molecule(mols[0])
        if res.get("ok"):
            MoleculeAnalysisDialog(res, self).exec()
        else:
            QMessageBox.information(self, "性质分析", str(res.get("error", "无法计算")))

    def _act_open_stoich(self) -> None:
        init_smi = ""
        mols = [n for n in self.canvas_view.selected_names if any(i["name"] == n and i["type"] == "mol" for i in (self.canvas_view.snap.get("items") or []))]
        if mols:
            info = self.state.analyze_molecule(mols[0])
            if info.get("ok"):
                init_smi = str(info.get("smiles") or "")
        StoichCalcDialog(init_smi, self).exec()

    def _act_color_selected(self, hex_c: str) -> None:
        if not self.canvas_view.selected_names:
            self._on_status("请先点选要变色的元素")
            return
        for n in self.canvas_view.selected_names:
            self.state.edit(n, color=hex_c)
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _act_align(self, mode: str) -> None:
        if len(self.canvas_view.selected_names) < 2:
            self._on_status("按住 Shift 点选 2 个以上元素即可对齐")
            return
        self.state.layout(list(self.canvas_view.selected_names), align=mode)
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _act_pack(self, axis: str) -> None:
        if len(self.canvas_view.selected_names) < 2:
            self._on_status("按住 Shift 点选 2 个以上元素即可等距排布")
            return
        self.state.layout(list(self.canvas_view.selected_names), pack=axis, gap=1.2)
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _act_align_scaffold(self) -> None:
        if len(self.canvas_view.selected_names) < 2:
            return
        self.state.layout(list(self.canvas_view.selected_names), align="scaffold")
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()
        self._on_status("已完成同族分子公共骨架对齐")

    def _act_refit(self) -> None:
        if not self.canvas_view.selected_names:
            return
        items = self.canvas_view.snap.get("items") or []
        box_names = [n for n in self.canvas_view.selected_names if any(i["name"] == n and i.get("type") == "box" for i in items)]
        if not box_names:
            self._on_status("请先选中一个分组标题框，再点「重新贴合外框」")
            return
        self.state.layout([box_names[0]], refit=True)
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _act_rotate_selected(self, deg: float) -> None:
        if not self.canvas_view.selected_names:
            return
        res = self.state.core_gesture(
            {"op": "transform_item", "targets": list(self.canvas_view.selected_names), "rotate_deg": float(deg), "anchor": "center"}
        )
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()

    def _act_flip_h_selected(self) -> None:
        if not self.canvas_view.selected_names:
            return
        res = self.state.core_gesture(
            {"op": "transform_item", "targets": list(self.canvas_view.selected_names), "flip_h": True, "anchor": "center"}
        )
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()

    def _act_flip_v_selected(self) -> None:
        if not self.canvas_view.selected_names:
            return
        res = self.state.core_gesture(
            {"op": "transform_item", "targets": list(self.canvas_view.selected_names), "flip_v": True, "anchor": "center"}
        )
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()

    def _act_terminal_me_selected(self) -> None:
        for n in self.canvas_view.selected_names:
            self.state.toggle_terminal_me(n)
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _act_dim_selected(self) -> None:
        for n in self.canvas_view.selected_names:
            self.state.edit(n, dim=True)
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _act_polymer_bracket_selected(self) -> None:
        for n in self.canvas_view.selected_names:
            self.state.add_polymer_bracket(n, "n")
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _act_wrap_selected(self, style: str) -> None:
        if not self.canvas_view.selected_names:
            self._on_status("请先在画布上选中一个或多个元素，再套括号或外框")
            return
        title = None
        if style == "broken_frame":
            dlg = TextEditDialog("输入分组框标题（可留空）", "", 14, self)
            if dlg.exec() == QDialog.DialogCode.Accepted:
                title = dlg.ed_main.text().strip() or None
        snap = self.state.add_container(self.canvas_view.selected_names, style=style, title=title)
        self.canvas_view.reload_from_state(snap)
        self._refresh_ui_state()

    def _act_toggle_grid(self) -> None:
        self.canvas_view.show_grid = self.btn_grid.isChecked()
        self.canvas_view.reload_from_state()

    def _act_toggle_grid_menu(self) -> None:
        self.btn_grid.setChecked(not self.btn_grid.isChecked())
        self._act_toggle_grid()

    def _act_set_page_grid(self, cols: int, rows: int, page_w: float, page_h: float, label: str) -> None:
        snap = self.state.set_canvas_page_grid(cols, rows, page_w=page_w, page_h=page_h, label=label)
        self.canvas_view.reload_from_state(snap, fit=True)
        self._refresh_ui_state()
        self._on_status(f"画板已切换为：{label}（直接滚轮上下翻页，Ctrl + 滚轮缩放）")

    def _act_custom_page_grid_dialog(self) -> None:
        dlg = QDialog(self)
        dlg.setWindowTitle("自定义拼接画板页数（列 × 行）")
        dlg.resize(340, 175)
        lay = QVBoxLayout(dlg)
        lay.addWidget(QLabel("按标准 A4（595 × 842 pt）设置超大画板拼接页数，支持直接滚轮上下翻页："))
        grid = QGridLayout()
        grid.addWidget(QLabel("横向页数（列）："), 0, 0)
        sp_c = QSpinBox()
        sp_c.setRange(1, 12)
        sp_c.setValue(2)
        grid.addWidget(sp_c, 0, 1)
        grid.addWidget(QLabel("纵向页数（行）："), 1, 0)
        sp_r = QSpinBox()
        sp_r.setRange(1, 20)
        sp_r.setValue(3)
        grid.addWidget(sp_r, 1, 1)
        lay.addLayout(grid)
        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        lay.addWidget(btns)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            c, r = int(sp_c.value()), int(sp_r.value())
            self._act_set_page_grid(c, r, 595.0, 842.0, f"自定义 {c} × {r} A4 超大画板")

    def _act_toggle_lock_selected(self) -> None:
        sel = [n for n in self.canvas_view.selected_names if n != "__reference_image__"]
        if not sel:
            self._on_status("请先点选需要锁定或解锁的分子/元素")
            return
        items = self.canvas_view.snap.get("items") or []
        any_unlocked = any(not bool(i.get("locked", False)) for i in items if i.get("name") in sel)
        snap = self.state.set_locked(sel, any_unlocked)
        self.canvas_view.reload_from_state(snap)
        self._refresh_ui_state()
        self._on_status(f"已物理锁定 {len(sel)} 处对象（AI 修改时将禁止触碰）" if any_unlocked else f"已解锁 {len(sel)} 处对象")

    def _on_ghost_diff_press(self) -> None:
        self.canvas_view._show_ghost_diff = True
        self.canvas_view._rebuild_overlays()

    def _on_ghost_diff_release(self) -> None:
        self.canvas_view._show_ghost_diff = False
        self.canvas_view._rebuild_overlays()

    def _act_revert_last_ai(self) -> None:
        res = self.state.revert_last_ai()
        if res.get("ok"):
            self.canvas_view._show_ghost_diff = False
            self.canvas_view.reload_from_state(res)
            self._refresh_ui_state()
            self._on_status("✓ 已整轮撤回至 AI 动笔前的图纸")
        else:
            self._on_status(str(res.get("error") or "没有可撤回的 AI 检查点"))

    def _act_revert_selected_item(self) -> None:
        sel = [n for n in self.canvas_view.selected_names if n != "__reference_image__"]
        if not sel:
            self._on_status("请先在画布上点选一个要单独复原的对象")
            return
        res = self.state.revert_single_item(sel[0])
        if res.get("ok"):
            self.canvas_view.reload_from_state(res)
            self._refresh_ui_state()
            self._on_status(f"✓ 已将「{sel[0]}」单独恢复到 AI 修改前的样子")
        else:
            self._on_status(str(res.get("error") or "未能恢复该对象"))

    def _act_show_physical_audit(self) -> None:
        phys = (self.canvas_view.snap or {}).get("physical_facts") or {}
        issues = phys.get("issues") or []
        if not issues:
            QMessageBox.information(self, "物理体检", "当前图纸未检测到硬几何或化学异常。")
            return
        lines = [f"• {iss.get('message', '')}" for iss in issues[:12]]
        min_pt = phys.get("min_print_font_pt")
        if min_pt:
            lines.append(f"\n按目标幅宽缩放后最小字号：{min_pt} pt")
        QMessageBox.information(self, f"物理放大镜体检提醒（共 {len(issues)} 处）", "\n".join(lines))

    def _act_insert_formal_image(self) -> None:
        fp, _ = QFileDialog.getOpenFileName(
            self,
            "选择真实核磁谱图或实验照片（随图高清导出）",
            str(self.state.doc_path.parent),
            "图片文件 (*.png *.jpg *.jpeg *.bmp *.webp);;所有文件 (*.*)",
        )
        if not fp:
            return
        snap = self.state.insert_formal_image(fp, flatten_white_bg=True)
        self.canvas_view.reload_from_state(snap, fit=True)
        self._refresh_ui_state()
        self._on_status("已插入正式实验图（已自动合成纯白底，导出时高清保留）")

    def _act_promote_ref_to_formal(self) -> None:
        res = self.state.convert_reference_to_formal_image(flatten_white_bg=True)
        if res.get("ok"):
            self.canvas_view.reload_from_state(res, fit=True)
            self._refresh_ui_state()
            self._on_status("已将参考图转为正式实验图（可随图导出并叠加矢量标注）")
        else:
            self._on_status(str(res.get("error") or "转换失败"))

    def _act_insert_citation(self) -> None:
        dlg = QDialog(self)
        dlg.setWindowTitle("插入规范文献角标")
        dlg.resize(380, 210)
        gl = QGridLayout(dlg)
        ed_j = QLineEdit()
        ed_j.setPlaceholderText("如：J. Am. Chem. Soc.")
        ed_y = QLineEdit()
        ed_y.setPlaceholderText("如：2024")
        ed_v = QLineEdit()
        ed_v.setPlaceholderText("如：146")
        ed_p = QLineEdit()
        ed_p.setPlaceholderText("如：1234-1240")
        ed_a = QLineEdit()
        ed_a.setPlaceholderText("可选，如：Zhang et al.")
        gl.addWidget(QLabel("期刊缩写："), 0, 0)
        gl.addWidget(ed_j, 0, 1)
        gl.addWidget(QLabel("年份："), 1, 0)
        gl.addWidget(ed_y, 1, 1)
        gl.addWidget(QLabel("卷号："), 2, 0)
        gl.addWidget(ed_v, 2, 1)
        gl.addWidget(QLabel("页码："), 3, 0)
        gl.addWidget(ed_p, 3, 1)
        gl.addWidget(QLabel("作者（可选）："), 4, 0)
        gl.addWidget(ed_a, 4, 1)
        row = QHBoxLayout()
        b_ok = QPushButton("插入画布")
        b_ok.setObjectName("primaryBtn")
        b_ok.clicked.connect(dlg.accept)
        b_cn = QPushButton("取消")
        b_cn.clicked.connect(dlg.reject)
        row.addStretch()
        row.addWidget(b_ok)
        row.addWidget(b_cn)
        gl.addLayout(row, 5, 0, 1, 2)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            res = self.state.insert_citation(ed_j.text(), ed_y.text(), ed_v.text(), ed_p.text(), authors=ed_a.text())
            if res.get("ok"):
                self.canvas_view.reload_from_state(res)
                self._refresh_ui_state()
                self._on_status("已插入规范斜体/加粗文献角标")

    def _act_export_safe_crop(self) -> None:
        base_stem = self.state.doc_path.name.replace(".csmith.json", "")
        fp, _ = QFileDialog.getSaveFileName(
            self,
            "导出安全裁白图（锁横宽裁上下白边）",
            str(self.state.doc_path.parent / f"{base_stem}_a4crop.png"),
            "PNG 图片 (*.png)",
        )
        if not fp:
            return
        res = self.state.export_office("safe_crop", Path(fp).with_suffix(""))
        if res.get("ok"):
            self._on_status(f"✓ 已导出安全裁白图（横宽锁定 {res.get('locked_width_pt')} pt，高 {res.get('cropped_height_pt')} pt）")

    def _act_export_office(self, kind: str) -> None:
        base_stem = self.state.doc_path.name.replace(".csmith.json", "")
        ext = "pptx" if kind == "pptx" else "docx"
        flt = "PowerPoint 演示文稿 (*.pptx)" if kind == "pptx" else "Word 文档 (*.docx)"
        fp, _ = QFileDialog.getSaveFileName(
            self,
            f"导出可双击进 ChemDraw 编辑的 .{ext}",
            str(self.state.doc_path.parent / f"{base_stem}.{ext}"),
            flt,
        )
        if not fp:
            return
        res = self.state.export_office(kind, fp, crop_vertical_white=(kind == "docx"))
        if res.get("ok"):
            self._on_status(f"✓ 已导出可编辑 .{ext}（双击图件可直接呼出 ChemDraw 编辑）：{Path(fp).name}")
        else:
            QMessageBox.warning(self, "导出失败", str(res.get("error") or "未知错误"))

    def _act_export_pub(self, fmt: str) -> None:
        base_stem = self.state.doc_path.name.replace(".csmith.json", "")
        flt_map = {
            "tiff": ("高清投稿 TIFF (*.tiff)", ".tiff"),
            "pdf": ("无损矢量 PDF (*.pdf)", ".pdf"),
            "eps": ("无损矢量 EPS (*.eps)", ".eps"),
        }
        flt, ext = flt_map.get(fmt, ("所有文件 (*.*)", f".{fmt}"))
        fp, _ = QFileDialog.getSaveFileName(self, f"导出期刊投稿 {fmt.upper()}", str(self.state.doc_path.parent / f"{base_stem}{ext}"), flt)
        if not fp:
            return
        res = self.state.core_gesture({"op": "export_pub", "out": str(Path(fp).with_suffix("")), "formats": [fmt], "dpi": 600})
        if res.get("ok"):
            self._on_status(f"✓ 已导出投稿级 {fmt.upper()}：{Path(fp).name}")
        else:
            QMessageBox.warning(self, "导出失败", str(res.get("error") or "未知错误"))

    def _act_auto_reflow(self) -> None:
        res = self.state.core_gesture({"op": "reflow", "respect_locked": True})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(f"✓ 已自动避障：调整 {res.get('moved_count', 0)} 个元素，剩余冲突 {res.get('remaining_conflicts', 0)} 处")

    def _act_ripple_selected(self) -> None:
        sel = self.canvas_view.selected_names
        if not sel:
            self._on_status("请先点选一个分子或反应箭头作为连锁顺推起点")
            return
        try:
            res = self.state.core_gesture({"op": "ripple", "anchor": sel[0], "dx_bl": 1.2})
            if res.get("ok"):
                self.canvas_view.reload_from_state(res.get("snapshot"))
                self._refresh_ui_state()
                self._on_status(f"✓ 已顺推右侧 {len(res.get('shifted_items') or [])} 个对象")
        except Exception as exc:
            self._on_status(f"顺推未执行：{exc}")

    def _act_toggle_focus_fence(self) -> None:
        cp = (self.canvas_view.snap or {}).get("copresence") or {}
        if cp.get("focus_active"):
            res = self.state.core_gesture({"op": "focus_exit"})
            if res.get("ok"):
                self.canvas_view.reload_from_state(res.get("snapshot"))
                self._refresh_ui_state()
                self._on_status("已退出聚焦微调，其余对象已恢复原始锁定状态")
            return
        sel = self.canvas_view.selected_names
        if not sel:
            self._on_status("请先点选或圈选要聚焦微调的对象")
            return
        res = self.state.core_gesture({"op": "focus_enter", "selected_names": list(sel)})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(f"已开启聚焦微调：已临时冻结其余 {res.get('temp_frozen_count', 0)} 个对象，防误伤已定稿区域")

    def _act_apply_last_demo(self) -> None:
        sel = self.canvas_view.selected_names
        if not sel:
            self._on_status("请先选中要复用刚才手调示范的目标对象")
            return
        try:
            res = self.state.core_gesture({"op": "apply_demo", "target_names": list(sel)})
            if res.get("ok"):
                self.canvas_view.reload_from_state(res.get("snapshot"))
                self._refresh_ui_state()
                self._on_status(f"✓ 已按刚才的示范调整 {len(res.get('applied_items') or [])} 个对象")
            else:
                QMessageBox.information(self, "复用示范", str(res.get("error") or "暂无可复用的手调示范"))
        except Exception as exc:
            QMessageBox.information(self, "复用示范", str(exc))

    def _act_annotate_cip_selected(self) -> None:
        sel = self.canvas_view.selected_names
        if not sel:
            self._on_status("请先选中一个分子")
            return
        res = self.state.core_gesture({"op": "cip", "mol": sel[0], "annotate": True})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(
                f"✓ 已标定 {len(res.get('chiral_centers') or [])} 处手性中心与 {len(res.get('double_bonds') or [])} 处双键构型"
            )

    def _act_show_elemental_analysis(self) -> None:
        sel = self.canvas_view.selected_names
        target = sel[0] if sel else None
        if not target:
            mols = [x["name"] for x in (self.canvas_view.snap.get("items") or []) if x.get("type") == "mol"]
            target = mols[0] if mols else None
        if not target:
            QMessageBox.information(self, "元素分析", "当前画布没有可分析的分子。")
            return
        try:
            res = self.state.core_gesture({"op": "elemental_analysis", "mol": target})
            if not res.get("ok"):
                raise ValueError(str(res.get("error") or "计算失败"))
            si_txt = str(res["si_text"])
            hrms_s = "\n".join(f"  {k}: {v:.4f}" for k, v in (res.get("hrms") or {}).items())
            msg = f"分子式：{res['formula']}\n分子量：{res['molecular_weight']:.2f}\n精确质量：{res['exact_mass']:.4f}\n\n支持信息 (SI) 元素分析：\n{si_txt}\n\n高分辨质谱 (HRMS)：\n{hrms_s}"
            mb = QMessageBox(self)
            mb.setWindowTitle("理论元素分析与 HRMS")
            mb.setText(msg)
            b_copy = mb.addButton("复制 SI 元素分析语句", QMessageBox.ButtonRole.AcceptRole)
            mb.addButton("关闭", QMessageBox.ButtonRole.RejectRole)
            mb.exec()
            if mb.clickedButton() == b_copy:
                QApplication.clipboard().setText(si_txt)
                self._on_status("✓ 已复制 SI 元素分析语句到剪贴板")
        except Exception as exc:
            QMessageBox.warning(self, "元素分析", str(exc))

    def _act_show_reaction_stoich_table(self) -> None:
        dlg_in = QDialog(self)
        dlg_in.setWindowTitle("反应式当量与实验投料换算（自动展开缩写 & 解析箭头条件）")
        dlg_in.resize(460, 230)
        fl = QVBoxLayout(dlg_in)
        fl.addWidget(QLabel("支持自动展开画布上的内置/个人自定义缩写（如 STol、ABz），并解析箭头上写的催化剂 mol%、碱当量、液体密度和溶剂浓度 (M)："))
        r1 = QHBoxLayout()
        rb_mmol = QRadioButton("按限量底物毫摩尔 (mmol)：")
        rb_mmol.setChecked(True)
        sp_mmol = QDoubleSpinBox()
        sp_mmol.setRange(0.001, 100000.0)
        sp_mmol.setDecimals(3)
        sp_mmol.setValue(0.500)
        r1.addWidget(rb_mmol)
        r1.addWidget(sp_mmol)
        fl.addLayout(r1)

        r2 = QHBoxLayout()
        rb_mg = QRadioButton("或按已称量质量反推 (mg)：")
        sp_mg = QDoubleSpinBox()
        sp_mg.setRange(0.1, 1000000.0)
        sp_mg.setDecimals(1)
        sp_mg.setValue(100.0)
        r2.addWidget(rb_mg)
        r2.addWidget(sp_mg)
        fl.addLayout(r2)

        r3 = QHBoxLayout()
        r3.addWidget(QLabel("实得产物质量（可选，填 >0 自动反算产率 %）："))
        sp_act = QDoubleSpinBox()
        sp_act.setRange(0.0, 1000000.0)
        sp_act.setDecimals(1)
        sp_act.setValue(0.0)
        r3.addWidget(sp_act)
        fl.addLayout(r3)

        chk_place = QCheckBox("同时在画布反应式下方生成三线投料表")
        fl.addWidget(chk_place)

        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.accepted.connect(dlg_in.accept)
        btns.rejected.connect(dlg_in.reject)
        fl.addWidget(btns)
        if dlg_in.exec() != QDialog.DialogCode.Accepted:
            return

        payload: Dict[str, Any] = {"op": "reaction_table", "place_on_canvas": chk_place.isChecked()}
        if rb_mg.isChecked():
            payload["limiting_mass_mg"] = sp_mg.value()
        else:
            payload["limiting_mmol"] = sp_mmol.value()
        if sp_act.value() > 0:
            payload["actual_yield_mg"] = sp_act.value()

        try:
            res = self.state.core_gesture(payload)
            if not res.get("ok"):
                raise ValueError(str(res.get("error") or "无法生成投料表"))
            if chk_place.isChecked():
                self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
                self._refresh_ui_state()
            dlg = QDialog(self)
            dlg.setWindowTitle("画布反应式实验投料表")
            dlg.resize(740, 420)
            lay = QVBoxLayout(dlg)
            extra_notes = []
            if res.get("actual_yield_pct") is not None:
                extra_notes.append(f"实测产率：{res['actual_yield_pct']}%")
            warns = res.get("warnings") or []
            if warns:
                extra_notes.extend(str(w) for w in warns)
            else:
                unres = res.get("unresolved_reagents") or []
                if unres:
                    names_u = "、".join(str(u.get("name", "")) for u in unres)
                    extra_notes.append(f"以下自制/罕见试剂未查到分子量（可让 AI 补录或写入自定义缩写库）：{names_u}")
            if extra_notes:
                lbl_n = QLabel("\n".join(extra_notes))
                lbl_n.setWordWrap(True)
                warn_style = (
                    "color:#9a3412; background:#fff7ed; border:1px solid #fed7aa; padding:6px 8px; border-radius:6px; font-size:12px;"
                    if warns
                    else "color:#1e40af; background:#eff6ff; padding:6px 8px; border-radius:6px; font-size:12px;"
                )
                lbl_n.setStyleSheet(warn_style)
                lay.addWidget(lbl_n)
            te = QTextEdit()
            te.setReadOnly(True)
            te.setPlainText(res["markdown"])
            lay.addWidget(te, 1)
            row = QHBoxLayout()
            b_tsv = QPushButton("复制为 Excel / Word 表格 (TSV)")
            b_md = QPushButton("复制 Markdown")
            b_close = QPushButton("关闭")
            b_tsv.clicked.connect(lambda: (QApplication.clipboard().setText(res["tsv"]), self._on_status("✓ 已复制 TSV 投料表，可直接粘进 Excel/Word")))
            b_md.clicked.connect(lambda: (QApplication.clipboard().setText(res["markdown"]), self._on_status("✓ 已复制 Markdown 投料表")))
            b_close.clicked.connect(dlg.accept)
            row.addWidget(b_tsv)
            row.addWidget(b_md)
            row.addStretch(1)
            row.addWidget(b_close)
            lay.addLayout(row)
            dlg.exec()
        except Exception as exc:
            QMessageBox.warning(self, "实验投料表", str(exc))

    def _act_open_reagent_inventory(self) -> None:
        dlg = ReagentInventoryDialog(home=self.state.home, canvas_state=self.state, parent=self)
        dlg.exec()

    def _act_apply_stylesheet(self, style_id: str, style_name: str) -> None:
        res = self.state.core_gesture({"op": "apply_stylesheet", "style_id": style_id, "rescale_geometry": True})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已一键切换整图样式表：{style_name}（键长 {res.get('new_bond_length_pt')} pt）")

    def _act_renumber_compounds(self) -> None:
        prefix, ok = QInputDialog.getText(
            self,
            "全图化合物自动编号重排",
            "留空按 1, 2, 3… 连续重排；输入前缀如 3 则按 3a, 3b, 3c… 重排：",
            text="",
        )
        if not ok:
            return
        pf = prefix.strip()
        payload = {
            "op": "renumber",
            "start": 1,
            "series_prefix": pf,
            "style": "lettered" if pf else "numeric",
            "create_missing": True,
            "update_text_refs": True,
        }
        res = self.state.core_gesture(payload)
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(f"✓ 已按阅读顺序重排 {res.get('count', 0)} 个化合物编号（同步更新 {res.get('refs_updated', 0)} 处引用）")

    def _act_check_structure_full(self) -> None:
        res = self.state.core_gesture({"op": "check_structure"})
        if not res.get("ok"):
            QMessageBox.warning(self, "结构体检", str(res.get("error") or "体检失败"))
            return
        issues = res.get("issues") or []
        if not issues:
            QMessageBox.information(self, "全项结构质量体检", "✓ 全部结构通过检查：无化合价错误、无非键原子重叠、无键长/键角异常、无未定义手性中心。")
            return
        lines = [f"共检出 {res.get('error_count', 0)} 处错误、{res.get('warning_count', 0)} 处提醒：\n"]
        for i, iss in enumerate(issues[:20], start=1):
            tag = "【错误】" if iss.get("severity") == "error" else "【提醒】"
            lines.append(f"{i}. {tag} {iss.get('message')} — {iss.get('suggestion', '')}")
        QMessageBox.information(self, "全项结构质量体检", "\n".join(lines))

    def _act_show_chem_properties(self) -> None:
        sel = self.canvas_view.selected_names
        target = sel[0] if sel else None
        if not target:
            mols = [x["name"] for x in (self.canvas_view.snap.get("items") or []) if x.get("type") == "mol"]
            target = mols[0] if mols else None
        if not target:
            QMessageBox.information(self, "理化与成药性", "当前画布没有可分析的分子。")
            return
        try:
            p = self.state.core_gesture({"op": "chem_properties", "mol": target})
            if not p.get("ok"):
                raise ValueError(str(p.get("error") or "计算失败"))
            ro5 = "✓ 符合 Lipinski 五规则" if p["lipinski_pass"] else ("✗ 违规：" + "；".join(p["lipinski_violations"]))
            veb = "✓ 符合 Veber 规则" if p["veber_pass"] else "✗ 超出 Veber 范围"
            txt = (
                f"分子式：{p['formula']}    MW：{p['molecular_weight']}    Exact Mass：{p['exact_mass']}\n"
                f"cLogP：{p['clogp']}    tPSA：{p['tpsa']} Å²    MR：{p['molar_refractivity']}\n"
                f"HBD / HBA：{p['hbd']} / {p['hba']}    可旋转键：{p['rotatable_bonds']}    Fsp³：{p['fsp3']}    QED：{p['qed']}\n"
                f"{ro5}    |    {veb}\n\n"
                f"SI 元素分析：{p['elemental_analysis']}\n"
                f"InChIKey：{p['inchikey']}\n"
                f"Canonical SMILES：{p['canonical_smiles']}"
            )
            mb = QMessageBox(self)
            mb.setWindowTitle("药物化学理化与成药性面板")
            mb.setText(txt)
            b_cp = mb.addButton("复制完整性质报告", QMessageBox.ButtonRole.AcceptRole)
            mb.addButton("关闭", QMessageBox.ButtonRole.RejectRole)
            mb.exec()
            if mb.clickedButton() == b_cp:
                QApplication.clipboard().setText(txt)
                self._on_status("✓ 已复制理化与成药性报告到剪贴板")
        except Exception as exc:
            QMessageBox.warning(self, "理化与成药性", str(exc))

    def _act_map_reaction_changes(self) -> None:
        mols = [x["name"] for x in (self.canvas_view.snap.get("items") or []) if x.get("type") == "mol"]
        sel_mols = [n for n in self.canvas_view.selected_names if n in mols]
        if len(sel_mols) >= 2:
            r_name, p_name = sel_mols[0], sel_mols[1]
        elif len(mols) >= 2:
            r_name, p_name = mols[0], mols[-1]
        else:
            QMessageBox.information(self, "反应原子映射", "请至少在画布上保留一个反应物和一个产物（或先 Shift 选中两个分子）。")
            return
        try:
            res = self.state.core_gesture({"op": "map_reaction", "reactant": r_name, "product": p_name, "highlight": True})
            if res.get("ok"):
                self.canvas_view.reload_from_state(res.get("snapshot"))
                self._refresh_ui_state()
                self._on_status(
                    f"✓ 反应映射完成（匹配 {res.get('mapped_atom_count', 0)} 个骨架原子）："
                    f"红标断裂键 {len(res.get('broken_bonds') or [])} 根，蓝标新成键 {len(res.get('formed_bonds') or [])} 根"
                )
        except Exception as exc:
            QMessageBox.warning(self, "反应原子映射", str(exc))

    def _act_build_biopolymer(self) -> None:
        seq, ok = QInputDialog.getText(
            self,
            "生成生物大分子（核酸 / 修饰肽 / 环肽）",
            "输入序列（如 5'-ATCG-3'、5'-AUCG-3'、Ac-Ala-Gly-Phe-NH2、cyclo(AGVP)）：",
            text="Ac-Ala-Gly-NH2",
        )
        if not ok or not seq.strip():
            return
        mode = "beads" if len(seq.strip()) > 14 and "'" in seq else "structure"
        try:
            res = self.state.core_gesture({"op": "biopolymer", "sequence": seq.strip(), "mode": mode})
            if res.get("ok"):
                self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
                self._refresh_ui_state()
                self._on_status(f"✓ 已生成生物大分子：{seq.strip()}")
            else:
                QMessageBox.warning(self, "生成失败", str(res.get("error") or "无法解析序列"))
        except Exception as exc:
            QMessageBox.warning(self, "生成失败", str(exc))

    def _act_import_mol_sdf(self) -> None:
        fp, _ = QFileDialog.getOpenFileName(
            self,
            "导入工业化学格式 (.mol / .sdf)",
            str(self.state.doc_path.parent),
            "MOL / SDF 文件 (*.mol *.sdf);;所有文件 (*.*)",
        )
        if not fp:
            return
        res = self.state.core_gesture({"op": "import_mol", "path": fp})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已导入 {res.get('imported_count', 0)} 个分子：{Path(fp).name}")
        else:
            QMessageBox.warning(self, "导入失败", str(res.get("error") or "未知错误"))

    def _act_export_mol_sdf(self) -> None:
        base_stem = self.state.doc_path.name.replace(".csmith.json", "")
        fp, _ = QFileDialog.getSaveFileName(
            self,
            "导出工业标准 MOL / SDF",
            str(self.state.doc_path.parent / f"{base_stem}.sdf"),
            "SDF 多分子库 (*.sdf);;MOL 单分子 (*.mol)",
        )
        if not fp:
            return
        res = self.state.core_gesture({"op": "export_mol", "out": fp})
        if res.get("ok"):
            self._on_status(f"✓ 已导出 {res.get('count', 0)} 个分子至 {Path(fp).name}")
        else:
            QMessageBox.warning(self, "导出失败", str(res.get("error") or "未知错误"))

    def _act_open_asset_vault(self) -> None:
        from .container_bridge import add_asset_to_vault, delete_vault_asset, import_to_asset_vault, list_vault_assets, rename_vault_asset

        dlg = QDialog(self)
        dlg.setWindowTitle("我的个人素材库（支持网图 / 抠图 / SVG / 旧 PPT / CDX 与 AI 共用）")
        dlg.resize(620, 460)
        lay = QVBoxLayout(dlg)
        top = QHBoxLayout()
        ed_q = QLineEdit()
        ed_q.setPlaceholderText("按别名、分类、标签、分子式或来源搜索…")
        b_add_img = QPushButton("+ 添加图片 / 抠图 / SVG…")
        b_add_img.setObjectName("primaryBtn")
        b_imp = QPushButton("导入 PPT / CDX…")
        b_imp.setObjectName("topOutline")
        top.addWidget(ed_q, 1)
        top.addWidget(b_add_img)
        top.addWidget(b_imp)
        lay.addLayout(top)

        lw = QListWidget()
        lay.addWidget(lw, 1)

        def _reload() -> None:
            lw.clear()
            for a in list_vault_assets(query=ed_q.text(), home=self.state.home):
                tag = {
                    "molecule": "分子", "sphere": "3D球", "scheme": "组合块",
                    "image": "图片/抠图", "svg": "SVG矢量",
                }.get(a.get("kind", ""), "素材")
                cat_s = f" · {a.get('category')}" if a.get("category") else ""
                it = QListWidgetItem(f"[{tag}{cat_s}] {a.get('alias')}  —  {a.get('formula') or a.get('source_file', '')}")
                it.setData(Qt.ItemDataRole.UserRole, a)
                lw.addItem(it)

        def _do_add_image() -> None:
            fp, _ = QFileDialog.getOpenFileName(
                dlg,
                "选择网图截屏、透明抠图或 SVG 矢量素材",
                str(self.state.doc_path.parent),
                "图片与矢量 (*.png *.jpg *.jpeg *.webp *.svg);;所有文件 (*.*)",
            )
            if not fp:
                return
            alias_s, ok = QInputDialog.getText(
                dlg, "给素材起个别名", "以后你和你的 AI 都能喊这个名字直接贴进画布：", text=Path(fp).stem
            )
            if not ok:
                return
            rm_bg = QMessageBox.question(
                dlg, "白底透明化", "需要顺手把纯白背景变透明吗？（已是透明抠图选「否」即可）",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            ) == QMessageBox.StandardButton.Yes
            r = add_asset_to_vault(fp, alias=alias_s.strip() or Path(fp).stem, remove_white_bg=rm_bg, home=self.state.home)
            _reload()
            if r.get("ok"):
                self._on_status(f"✓ 已收录个人素材「{alias_s.strip() or Path(fp).stem}」")

        def _do_import() -> None:
            fp, _ = QFileDialog.getOpenFileName(
                dlg,
                "选择旧组会 PPT / Word / ChemDraw 文件",
                str(self.state.doc_path.parent),
                "化学或 Office 文件 (*.pptx *.docx *.cdx *.cdxml *.csmith.json);;所有文件 (*.*)",
            )
            if not fp:
                return
            r = import_to_asset_vault(fp, dedup=True, home=self.state.home)
            _reload()
            QMessageBox.information(
                dlg,
                "素材导入完成",
                f"新增 {r.get('added', 0)} 个素材，自动合并去重 {r.get('deduplicated', 0)} 个重复结构，素材库共 {r.get('total_assets', 0)} 项。",
            )

        def _do_insert() -> None:
            cur = lw.currentItem()
            if not cur:
                return
            a = cur.data(Qt.ItemDataRole.UserRole)
            res = self.state.core_gesture({"op": "vault_place", "asset": a["id"]})
            if res.get("ok"):
                self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
                self._refresh_ui_state()
                self._on_status(f"已从素材库贴入「{a.get('alias')}」")
                dlg.accept()
            else:
                QMessageBox.warning(dlg, "贴入失败", str(res.get("error") or "无法放入画布"))

        def _do_rename() -> None:
            cur = lw.currentItem()
            if not cur:
                return
            a = cur.data(Qt.ItemDataRole.UserRole)
            txt, ok = QInputDialog.getText(dlg, "设置中文别名", "给这个常用素材起个好记的名字（AI 也能直接喊名字复用）：", text=str(a.get("alias") or ""))
            if ok and txt.strip():
                rename_vault_asset(a["id"], txt.strip(), home=self.state.home)
                _reload()

        def _do_delete() -> None:
            cur = lw.currentItem()
            if not cur:
                return
            a = cur.data(Qt.ItemDataRole.UserRole)
            delete_vault_asset(a["id"], home=self.state.home)
            _reload()

        ed_q.textChanged.connect(lambda _: _reload())
        b_add_img.clicked.connect(_do_add_image)
        b_imp.clicked.connect(_do_import)
        lw.itemDoubleClicked.connect(lambda _: _do_insert())

        bot = QHBoxLayout()
        b_ins = QPushButton("放入当前画布")
        b_ins.setObjectName("primaryBtn")
        b_ins.clicked.connect(_do_insert)
        b_ren = QPushButton("改中文别名…")
        b_ren.clicked.connect(_do_rename)
        b_del = QPushButton("删除")
        b_del.clicked.connect(_do_delete)
        b_cl = QPushButton("关闭")
        b_cl.clicked.connect(dlg.reject)
        bot.addWidget(b_ins)
        bot.addWidget(b_ren)
        bot.addWidget(b_del)
        bot.addStretch()
        bot.addWidget(b_cl)
        lay.addLayout(bot)
        _reload()
        dlg.exec()

    def _act_add_image_to_vault(self) -> None:
        from .container_bridge import add_asset_to_vault

        fp, _ = QFileDialog.getOpenFileName(
            self, "收录图片 / 抠图 / SVG 到个人素材库", str(self.state.doc_path.parent),
            "图片与矢量 (*.png *.jpg *.jpeg *.webp *.svg);;所有文件 (*.*)",
        )
        if not fp:
            return
        alias_s, ok = QInputDialog.getText(self, "素材别名", "起个好记的名字（人机通用）：", text=Path(fp).stem)
        if not ok:
            return
        r = add_asset_to_vault(fp, alias=alias_s.strip() or Path(fp).stem, home=self.state.home)
        if r.get("ok"):
            self._on_status(f"✓ 已收录素材「{alias_s.strip() or Path(fp).stem}」，随时可在素材库或让 AI 喊名字复用")

    def _act_save_selected_to_vault(self) -> None:
        ns = list(self.canvas_view.selected_names)
        if not ns:
            QMessageBox.information(self, "收藏素材", "请先在画布上选中一个或多个对象。")
            return
        self.canvas_view._save_selection_to_vault(ns)

    def _act_show_iupac_selected(self) -> None:
        mols = [x["name"] for x in (self.canvas_view.snap.get("items") or []) if x.get("type") == "mol"]
        sel = [n for n in self.canvas_view.selected_names if n in mols]
        tgt = sel[0] if sel else (mols[0] if mols else None)
        if not tgt:
            QMessageBox.information(self, "生成化学名", "当前画布没有分子结构。")
            return
        self.canvas_view._show_iupac_name(tgt)

    def _act_style_substructure_selected(self) -> None:
        mols = [x["name"] for x in (self.canvas_view.snap.get("items") or []) if x.get("type") == "mol"]
        sel = [n for n in self.canvas_view.selected_names if n in mols]
        tgt = sel[0] if sel else (mols[0] if mols else None)
        if not tgt:
            QMessageBox.information(self, "局部高亮着色", "请先在画布上放一个分子。")
            return
        self.canvas_view._prompt_substructure_style(tgt)

    def _act_enumerate_r_groups(self) -> None:
        mols = [x["name"] for x in (self.canvas_view.snap.get("items") or []) if x.get("type") == "mol"]
        sel = [n for n in self.canvas_view.selected_names if n in mols]
        tgt = sel[0] if sel else (mols[0] if mols else None)
        if not tgt:
            QMessageBox.information(self, "R 基团底物表", "请先选中一个带有 R / R1 占位基团的母核分子。")
            return
        spec_txt, ok = QInputDialog.getText(
            self,
            "从 R 基团母核一键展开底物表",
            "每项用分号隔开（格式：R=基团|label=编号|yield=产率）：",
            text="R=H|label=3a|yield=91%; R=OMe|label=3b|yield=95%; R=CF3|label=3c|yield=84%",
        )
        if not ok or not spec_txt.strip():
            return
        variants: List[Dict[str, Any]] = []
        for row in spec_txt.split(";"):
            row = row.strip()
            if not row:
                continue
            vd: Dict[str, Any] = {}
            for seg in row.split("|"):
                if "=" in seg:
                    vk, vv = seg.split("=", 1)
                    vd[vk.strip()] = vv.strip()
            if vd:
                variants.append(vd)
        if not variants:
            return
        res = self.state.core_gesture(
            {"op": "enumerate_r_groups", "template_mol": tgt, "variants": variants, "cols": 3, "highlight_color": "#1D4ED8"}
        )
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已从母核「{tgt}」一键展开 {res.get('count', 0)} 个底物")

    def _act_insert_spatial_shape(self, kind: str, color: str, label: str) -> None:
        tgt = self.canvas_view.selected_names[0] if self.canvas_view.selected_names else None
        res = self.state.core_gesture({"op": "spatial_shape", "kind": kind, "target": tgt, "color": color})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已放入「{label}」（默认压在分子底层，可拖拽或调整图层）")

    def _act_insert_biomed_motif(self, kind: str, label: str) -> None:
        tgt = self.canvas_view.selected_names[0] if self.canvas_view.selected_names else None
        res = self.state.core_gesture({"op": "biomed_motif", "kind": kind, "target": tgt})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已放入生化/药化矢量积木「{label}」")

    def _act_insert_materials_motif(self, kind: str, label: str) -> None:
        tgt = self.canvas_view.selected_names[0] if self.canvas_view.selected_names else None
        res = self.state.core_gesture({"op": "materials_motif", "kind": kind, "target": tgt})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已放入材料/电化学/高分子积木「{label}」（自带命名磁吸锚点）")

    def _act_derive_reaction_step(self) -> None:
        mols = [n for n in self.canvas_view.selected_names if any(it["name"] == n and it.get("type") == "mol" for it in (self.canvas_view.snap.get("items") or []))]
        if not mols:
            all_mols = [it["name"] for it in (self.canvas_view.snap.get("items") or []) if it.get("type") == "mol"]
            if not all_mols:
                self._on_status("请先选中一个分子再按 Ctrl+→ 向右派生反应产物")
                return
            src = all_mols[-1]
        else:
            src = mols[0]
        res = self.state.core_gesture({"op": "derive_step", "source": src})
        if res.get("ok"):
            self.canvas_view.selected_names = [res["product"]]
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已锁姿派生右侧反应产物 {res['product']} 与箭头（悬停原子敲热键即可改基团）")

    def _act_cleanup_reaction(self) -> None:
        names = list(self.canvas_view.selected_names) if len(self.canvas_view.selected_names) >= 2 else None
        res = self.state.core_gesture({"op": "cleanup_reaction", "names": names})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(
                f"✓ 已规整反应行：{res.get('aligned_count', 0)} 个组分齐平，自动拉伸 {res.get('arrows_resized', 0)} 个箭头"
            )

    def _act_align_substructure_dialog(self) -> None:
        sel = [n for n in self.canvas_view.selected_names]
        if len(sel) < 2:
            sel = [it["name"] for it in (self.canvas_view.snap.get("items") or []) if it.get("type") == "mol"]
        if len(sel) < 2:
            QMessageBox.information(self, "局部锚点对齐", "请先在画布上放至少 2 个分子（Shift 多选后效果更精准）。")
            return
        anc, ok = QInputDialog.getText(
            self,
            "跨分子局部锚点 / 公共骨架对齐",
            "输入对齐锚点（mcs = 自动找最大公共骨架质心；R1 = 主环中心；或原子/基团名如 CF3）：",
            text="mcs",
        )
        if not ok or not anc.strip():
            return
        res = self.state.core_gesture({"op": "align_substructure", "targets": sel, "anchor": anc.strip(), "axis": "y"})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(f"✓ 已按「{res.get('mode')}」把 {len(sel)} 个分子局部拉齐")

    def _act_open_periodic_table(self) -> None:
        dlg = PeriodicTableDialog(self)
        if dlg.exec() == QDialog.DialogCode.Accepted and dlg.selected_symbol:
            sym = dlg.selected_symbol
            # If hovering an atom, apply directly; otherwise switch to group tool prefilled with this element
            if self.canvas_view._hover_atom is not None:
                at = self.canvas_view._hover_atom
                snap = self.state.hotkey_atom(at["mol"], at["node_id"], sym)
                self.canvas_view.reload_from_state(snap)
                self._refresh_ui_state()
                self._on_status(f"✓ 已将原子替换为元素 {sym}")
            else:
                self.canvas_view.active_group_label = sym
                self._select_tool("group")
                self._on_status(f"✓ 已从周期表选用元素 {sym}：直接点击画布上的原子即可替换，点空白处可放入")

    def _act_open_custom_nicknames(self) -> None:
        dlg = CustomNicknamesDialog(home=self.state.home, parent=self)
        dlg.exec()

    def _prompt_register_mol_nickname(self, mol_name: str) -> None:
        abbr, ok = QInputDialog.getText(
            self,
            "注册为我的自定义化学缩写",
            f"为画布结构「{mol_name}」命名缩写（例如 ABz、BArF、L1，保存后自动支持原地展开、HRMS 与投料计算）：",
        )
        if not ok or not abbr.strip():
            return
        res = self.state.core_gesture({"op": "nickname_register", "mol": mol_name, "abbr": abbr.strip()})
        if res.get("ok"):
            self._on_status(f"✓ 已将「{abbr.strip()}」写入个人化学缩写词典（同时自动支持 O{abbr.strip()} 与左翻写法）")
        else:
            QMessageBox.warning(self, "注册自定义缩写", str(res.get("error") or "注册失败"))

    def _act_depth_fade_selected(self, *, reset: bool = False) -> None:
        if not self.canvas_view.selected_names:
            self._on_status("请先选中一个分子")
            return
        res = self.state.core_gesture({"op": "depth_fade", "mol": self.canvas_view.selected_names[0], "reset": reset})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status("✓ 已还原分子全黑" if reset else "✓ 已开启 3D 深度雾化透视")

    def _act_stereo_group_dialog(self) -> None:
        if not self.canvas_view.selected_names:
            self._on_status("请先选中一个分子")
            return
        choices = ["外消旋 (±)", "绝对构型 (abs)", "相对立体组 (&1)", "任选立体组 (or1)", "清除标注"]
        map_k = {"外消旋 (±)": "rac", "绝对构型 (abs)": "abs", "相对立体组 (&1)": "and", "任选立体组 (or1)": "or", "清除标注": "clear"}
        picked, ok = QInputDialog.getItem(self, "增强立体化学标注", "选择立体化学组（V3000 严格导出兼容）：", choices, 0, False)
        if not ok:
            return
        res = self.state.core_gesture({"op": "stereo_group", "mol": self.canvas_view.selected_names[0], "group_type": map_k[picked]})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(f"✓ 已更新立体化学标注：{picked}")

    def _act_batch_replace_dialog(self) -> None:
        dlg = QDialog(self)
        dlg.setWindowTitle("整图化学结构与条件批量查找替换")
        dlg.resize(440, 210)
        lay = QVBoxLayout(dlg)
        lay.addWidget(QLabel("自动同时替换结构缩写（智能保留左右翻转写法如 OBn/BnO → OBz/BzO）及反应箭头条件："))
        r1 = QHBoxLayout()
        r1.addWidget(QLabel("查找："))
        ed_old = QLineEdit()
        ed_old.setPlaceholderText("例如 OBn、DCM、Ph")
        r1.addWidget(ed_old, 1)
        lay.addLayout(r1)
        r2 = QHBoxLayout()
        r2.addWidget(QLabel("替换为："))
        ed_new = QLineEdit()
        ed_new.setPlaceholderText("例如 OBz、CH2Cl2、Tol")
        r2.addWidget(ed_new, 1)
        lay.addLayout(r2)
        cb_scope = QComboBox()
        cb_scope.addItem("全部（分子基团 + 箭头条件 + 文本）", "all")
        cb_scope.addItem("仅替换分子里的基团 / 原子", "molecules")
        cb_scope.addItem("仅替换反应条件与文本", "conditions")
        lay.addWidget(cb_scope)
        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        lay.addWidget(btns)
        if dlg.exec() != QDialog.DialogCode.Accepted or not ed_old.text().strip():
            return
        res = self.state.core_gesture({
            "op": "batch_replace",
            "old": ed_old.text().strip(),
            "new": ed_new.text().strip(),
            "scope": cb_scope.currentData(),
        })
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(
                f"✓ 全局替换完成：分子基团 {res.get('molecule_sites_replaced', 0)} 处，反应条件/文本 {len(res.get('conditions_modified') or [])} 处"
            )

    def _act_join_selected_mols(self) -> None:
        mols = [n for n in self.canvas_view.selected_names if any(it["name"] == n and it.get("type") == "mol" for it in (self.canvas_view.snap.get("items") or []))]
        if len(mols) < 2:
            QMessageBox.information(self, "合并分子", "请按住 Shift 选中画布上要拼接合并的两个分子。")
            return
        res = self.state.core_gesture({
            "op": "join_molecules",
            "mol_a": mols[0],
            "atom_a": "1",
            "mol_b": mols[1],
            "atom_b": "1",
            "replace_leaving": False,
        })
        if res.get("ok"):
            self.canvas_view.selected_names = [res["merged_mol"]]
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已将 {mols[0]} 与 {mols[1]} 合并为完整分子 {res['merged_mol']}")

    def _act_insert_chem_arrow(self, kind: str, label: str) -> None:
        sel = list(self.canvas_view.selected_names)
        if len(sel) >= 2:
            payload = {"op": "chem_arrow", "source": sel[0], "target": sel[1], "kind": kind}
        elif len(sel) == 1:
            payload = {"op": "chem_arrow", "source": sel[0], "kind": kind}
        else:
            payload = {"op": "chem_arrow", "source": [0.0, 0.0], "kind": kind}
        res = self.state.core_gesture(payload)
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已插入「{label}」")

    def _act_insert_mech_symbol(self, kind: str, label: str) -> None:
        tgt = self.canvas_view.selected_names[0] if self.canvas_view.selected_names else None
        res = self.state.core_gesture({"op": "mech_symbol", "kind": kind, "target": tgt, "side": "top"})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(f"✓ 已放置机理符号：{label}")

    def _act_insert_projection(self, payload: Dict[str, Any], label: str) -> None:
        tgt = self.canvas_view.selected_names[0] if self.canvas_view.selected_names else None
        req = dict(payload)
        if tgt and "target" not in req:
            req["target"] = tgt
        res = self.state.core_gesture(req)
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已插入「{label}」")

    def _act_insert_labware(self, kind: str, label: str) -> None:
        tgt = self.canvas_view.selected_names[0] if self.canvas_view.selected_names else None
        res = self.state.core_gesture({"op": "labware", "kind": kind, "target": tgt})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已放入实验器皿「{label}」（自带随动磁吸锚点）")

    def _act_chem3d_dialog(self) -> None:
        default_t = self.canvas_view.selected_names[0] if self.canvas_view.selected_names else "adamantane"
        txt, ok = QInputDialog.getText(
            self,
            "离线 Chem3D：3D 构象优化与立体投影",
            "输入画布分子名、化学名（如 adamantane / camphor）或 SMILES（将自动 MMFF94 优化并挑最佳视角投影）：",
            text=default_t,
        )
        if not ok or not txt.strip():
            return
        res = self.state.core_gesture({"op": "project_3d", "target": txt.strip(), "view": "auto", "depth_fade": True})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(
                f"✓ Chem3D 投影完成：{res.get('mol_name')}（{res.get('force_field')} 能量 {res.get('energy_kcal_mol')} kcal/mol，断口 {res.get('crossings_resolved')} 处）"
            )
        else:
            QMessageBox.warning(self, "离线 Chem3D", str(res.get("error") or "3D 优化失败"))

    def _act_tlc_plate_dialog(self) -> None:
        txt, ok = QInputDialog.getText(
            self,
            "绘制 TLC 薄层色谱板",
            "按「泳道名:Rf1,Rf2 ; ...」格式输入（如 SM:0.72 ; Co:0.72,0.34 ; Rxn:0.34）：",
            text="SM:0.72 ; Co:0.72,0.34 ; Rxn:0.34",
        )
        if not ok or not txt.strip():
            return
        lanes = []
        for seg in txt.split(";"):
            seg = seg.strip()
            if not seg:
                continue
            if ":" in seg:
                lbl, rfs = seg.split(":", 1)
                sp_list = [float(x.strip()) for x in rfs.split(",") if x.strip()]
                lanes.append({"label": lbl.strip(), "spots": sp_list})
            else:
                lanes.append({"label": f"L{len(lanes) + 1}", "spots": [float(x.strip()) for x in seg.split(",") if x.strip()]})
        if not lanes:
            return
        tgt = self.canvas_view.selected_names[0] if self.canvas_view.selected_names else None
        res = self.state.core_gesture({"op": "tlc_plate", "lanes": lanes, "eluent": "PE / EA = 4:1", "target": tgt})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已按 Rf 值精确生成 {len(lanes)} 泳道 TLC 薄层色谱板")

    def _act_insert_scientific_icon(self, icon_key: str, label: str) -> None:
        res = self.state.core_gesture({"op": "scientific_icon", "icon": icon_key})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已放入科研微图标「{label}」")

    def _act_insert_energy_profile(self) -> None:
        txt, ok = QInputDialog.getText(
            self,
            "插入 DFT 自由能台阶剖面图",
            "输入各态与相对能量（如 SM:0 | TS1:18.4 | Int1:-4.2 | Prod:-22.6）：",
            text="SM:0 | TS1:18.4 | Int1:-4.2 | TS2:14.1 | Prod:-22.6",
        )
        if not ok or not txt.strip():
            return
        states = []
        for seg in txt.split("|"):
            if ":" in seg:
                k, v = seg.split(":", 1)
                states.append([k.strip(), float(v.strip())])
        if len(states) < 2:
            return
        res = self.state.core_gesture({"op": "energy_profile", "paths": states, "title": "Free Energy Profile (kcal/mol)"})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status("✓ 已生成全矢量 DFT 自由能台阶图")

    def _act_insert_screening_table(self) -> None:
        txt, ok = QInputDialog.getText(
            self,
            "插入原生三线条件优化表",
            "列用 | 分隔，行用 ; 分隔（第一行为表头）：",
            text="Entry|Cat.|Ligand|Solvent|Yield; 1|Pd(OAc)2|PPh3|THF|62%; 2|Pd(OAc)2|XPhos|THF|95%; 3|None|XPhos|THF|N.D.",
        )
        if not ok or not txt.strip():
            return
        rows_raw = [[c.strip() for c in r.split("|")] for r in txt.split(";") if r.strip()]
        if len(rows_raw) < 2:
            return
        res = self.state.core_gesture(
            {"op": "screening_table", "headers": rows_raw[0], "rows": rows_raw[1:], "highlight_rows": [1], "zebra": True}
        )
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status("✓ 已生成原生可编辑三线条件筛选表")

    def _act_insert_scale_axis(self) -> None:
        txt, ok = QInputDialog.getText(
            self,
            "插入 1D 理化标尺 / 时间线轴",
            "格式「数值:名称」，用 | 分隔：",
            text="0.8:PhSH | 1.4:PhOH | 2.1:MeOH",
        )
        if not ok or not txt.strip():
            return
        entries = []
        for seg in txt.split("|"):
            if ":" in seg:
                k, v = seg.split(":", 1)
                entries.append([float(k.strip()), v.strip()])
        if len(entries) < 2:
            return
        res = self.state.core_gesture({"op": "scale_axis", "entries": entries, "unit": "V vs SCE", "title": "Redox Potential"})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status("✓ 已生成 1D 标尺轴")

    def _act_group_selected(self) -> None:
        if len(self.canvas_view.selected_names) < 2:
            self._on_status("请先选中至少 2 个对象再按 Ctrl+G 编组")
            return
        res = self.state.core_gesture({"op": "group", "names": list(self.canvas_view.selected_names)})
        if res.get("ok"):
            self._on_status(f"✓ 已编组：{res.get('group')}")

    def _act_ungroup_selected(self) -> None:
        if not self.canvas_view.selected_names:
            return
        res = self.state.core_gesture({"op": "ungroup", "target": self.canvas_view.selected_names[0]})
        if res.get("ok"):
            self._on_status("✓ 已解除编组")

    def _act_reorder_z(self, action: str) -> None:
        if not self.canvas_view.selected_names:
            self._on_status("请先选中对象再调整图层顺序")
            return
        res = self.state.core_gesture({"op": "reorder_z", "targets": list(self.canvas_view.selected_names), "action": action})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status("✓ 已更新对象图层顺序")

    def _act_align_pro(self, mode: str, label: str) -> None:
        if len(self.canvas_view.selected_names) < 2:
            self._on_status("请先按住 Shift 选中至少 2 个对象再对齐")
            return
        res = self.state.core_gesture({"op": "align_items", "names": list(self.canvas_view.selected_names), "mode": mode})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(f"✓ 已完成：{label}")

    def _act_distribute_pro(self, mode: str, label: str) -> None:
        if len(self.canvas_view.selected_names) < 2:
            self._on_status("请先选中至少 2 个对象再做等距分布")
            return
        res = self.state.core_gesture({"op": "distribute_items", "names": list(self.canvas_view.selected_names), "mode": mode})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(f"✓ 已完成：{label}")

    def _act_align_grid_pro(self) -> None:
        if len(self.canvas_view.selected_names) < 2:
            self._on_status("请先框选至少 2 个对象再规整网格")
            return
        cols, ok = QInputDialog.getInt(self, "按列规整为网格矩阵", "每行放几个对象：", 3, 1, 10, 1)
        if not ok:
            return
        res = self.state.core_gesture({"op": "align_grid", "names": list(self.canvas_view.selected_names), "cols": cols})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已按每行 {cols} 列规整为齐平矩阵")

    def _act_snap_attach_selected(self) -> None:
        if len(self.canvas_view.selected_names) < 2:
            self._on_status("请先按住 Shift 依次选中 2 个对象再磁吸连接/贴合")
            return
        src_n, dst_n = self.canvas_view.selected_names[0], self.canvas_view.selected_names[1]
        choice, ok = QInputDialog.getItem(
            self,
            "磁吸顶点贴合或连线",
            f"选择 {src_n} 与 {dst_n} 的磁吸方式：",
            [
                "化学键连接（左对象右沿 → 右对象左沿）",
                "虚线非共价连接（左对象右沿 → 右对象左沿）",
                "紧贴吸合（将第二对象贴靠到第一对象右侧）",
            ],
            0,
            False,
        )
        if not ok:
            return
        if choice.startswith("化学键"):
            payload = {"op": "snap_attach", "source": f"{src_n}:right", "target": f"{dst_n}:left", "mode": "connect_bond"}
        elif choice.startswith("虚线"):
            payload = {"op": "snap_attach", "source": f"{src_n}:right", "target": f"{dst_n}:left", "mode": "dashed", "color": "#2563EB"}
        else:
            payload = {"op": "snap_attach", "source": f"{dst_n}:left", "target": f"{src_n}:right", "mode": "move_to_anchor", "gap_bl": 0.15}
        res = self.state.core_gesture(payload)
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(f"✓ 已完成磁吸操作：{choice}")

    def _act_toggle_paper_ruler(self, checked: bool) -> None:
        self.canvas_view._show_paper_ruler = bool(checked)
        self.canvas_view._rebuild_overlays()
        self._on_status("已开启真纸尺预览（蓝虚线为 A4 / 16:9 真实版心宽）" if checked else "已关闭真纸尺预览")

    def _act_toggle_frame_bar(self, checked: bool) -> None:
        self.frame_bar.setVisible(bool(checked))
        self.canvas_view._show_frame_steps = bool(checked)
        if not checked:
            self._stop_demo_play()
            self.canvas_view._preview_frame_step = 0
            self.sld_frame_preview.setValue(0)
        else:
            self._update_demo_caption(int(self.sld_frame_preview.value()))
        self.canvas_view._rebuild_overlays()

    def _stop_demo_play(self) -> None:
        if hasattr(self, "_demo_play_timer") and self._demo_play_timer.isActive():
            self._demo_play_timer.stop()
        if hasattr(self, "btn_demo_play") and self.btn_demo_play.isChecked():
            self.btn_demo_play.blockSignals(True)
            self.btn_demo_play.setChecked(False)
            self.btn_demo_play.setText("▶ 自动播放")
            self.btn_demo_play.blockSignals(False)

    def _set_demo_preview_step(self, step_val: int) -> None:
        max_s = max(1, int(getattr(self, "_demo_max_step", 4) or 4))
        clamped = max(0, min(max_s, int(step_val)))
        if clamped > 0 and not self.frame_bar.isVisible():
            self.btn_frame_mode.blockSignals(True)
            self.btn_frame_mode.setChecked(True)
            self.btn_frame_mode.blockSignals(False)
            self.frame_bar.setVisible(True)
            self.canvas_view._show_frame_steps = True
        self.sld_frame_preview.setValue(clamped)

    def _act_demo_prev_step(self) -> None:
        self._stop_demo_play()
        cur = int(self.sld_frame_preview.value())
        max_s = max(1, int(getattr(self, "_demo_max_step", 4) or 4))
        nxt = max_s if cur <= 1 else cur - 1
        self._set_demo_preview_step(nxt)

    def _act_demo_next_step(self) -> None:
        self._stop_demo_play()
        cur = int(self.sld_frame_preview.value())
        max_s = max(1, int(getattr(self, "_demo_max_step", 4) or 4))
        nxt = 1 if cur >= max_s or cur <= 0 else cur + 1
        self._set_demo_preview_step(nxt)

    def _act_demo_toggle_play(self, checked: bool) -> None:
        if checked:
            self.btn_demo_play.setText("⏸ 暂停")
            max_s = max(1, int(getattr(self, "_demo_max_step", 4) or 4))
            cur = int(self.sld_frame_preview.value())
            if cur <= 0 or cur >= max_s:
                self._set_demo_preview_step(1)
            self._demo_play_timer.start()
        else:
            self._stop_demo_play()

    def _on_demo_play_tick(self) -> None:
        cur = int(self.sld_frame_preview.value())
        max_s = max(1, int(getattr(self, "_demo_max_step", 4) or 4))
        if cur >= max_s:
            self._stop_demo_play()
            return
        self._set_demo_preview_step(cur + 1)

    def _update_demo_caption(self, step_val: int) -> None:
        if not hasattr(self, "lbl_demo_caption"):
            return
        snap = self.canvas_view.snap or {}
        story = snap.get("demo_story") or {}
        steps = [st for st in (story.get("steps") or []) if isinstance(st, dict) and st.get("step")]
        max_s = max([int(st["step"]) for st in steps] + [int(i.get("frame_step") or 0) for i in (snap.get("items") or [])] + [0])
        if step_val <= 0:
            if steps:
                titles = " → ".join(str(st.get("title") or f"第{st['step']}步") for st in steps)
                self.lbl_demo_caption.setText(f"全览模式（共 {max_s} 步）：{titles}   ｜ 点击「下一步 ▶」或「▶ 自动播放」逐步演示")
            else:
                self.lbl_demo_caption.setText("提示：选中元素可编排出现次序；AI 演示机理时会自动在此同步每一步讲解。")
            return
        hit = next((st for st in steps if int(st["step"]) == int(step_val)), None)
        if hit:
            ttl = str(hit.get("title") or f"第 {step_val} 步")
            exp = str(hit.get("explanation") or "").strip()
            msg = f"【第 {step_val}/{max(max_s, step_val)} 步 · {ttl}】  {exp}" if exp else f"【第 {step_val}/{max(max_s, step_val)} 步 · {ttl}】"
            self.lbl_demo_caption.setText(msg)
        else:
            self.lbl_demo_caption.setText(f"【第 {step_val}/{max(max_s, step_val)} 步】  蓝色高亮框为本步新出现的结构与电子流向。")

    def _sync_demo_story_ui(self, snap: Dict[str, Any]) -> None:
        if not hasattr(self, "sld_frame_preview"):
            return
        story = snap.get("demo_story") or {}
        steps = [st for st in (story.get("steps") or []) if isinstance(st, dict) and st.get("step")]
        item_steps = [int(i.get("frame_step") or 0) for i in (snap.get("items") or []) if i.get("frame_step")]
        max_s = max([int(st["step"]) for st in steps] + item_steps + [0])
        self._demo_max_step = max(4, max_s) if max_s == 0 else max_s
        self.sld_frame_preview.blockSignals(True)
        self.sld_frame_preview.setRange(0, max(4, max_s) if max_s == 0 else max_s)
        self.sld_frame_preview.blockSignals(False)

        active = int(story.get("active_step") or 0)
        sig = (len(steps), max_s, active, tuple((st.get("step"), st.get("title"), st.get("explanation")) for st in steps))
        if max_s > 0 and sig != getattr(self, "_last_synced_demo_sig", ()):
            self._last_synced_demo_sig = sig
            # Auto-reveal demo bar when AI sends a mechanism story!
            if not self.frame_bar.isVisible():
                self.btn_frame_mode.blockSignals(True)
                self.btn_frame_mode.setChecked(True)
                self.btn_frame_mode.blockSignals(False)
                self.frame_bar.setVisible(True)
                self.canvas_view._show_frame_steps = True
            target_step = active if active > 0 else int(self.sld_frame_preview.value())
            self.sld_frame_preview.setValue(min(max_s, max(0, target_step)))
            self._update_demo_caption(int(self.sld_frame_preview.value()))
            self.canvas_view._rebuild_overlays()
        elif self.frame_bar.isVisible():
            self._update_demo_caption(int(self.sld_frame_preview.value()))

    def _act_set_frame_step_selected(self, step_val: int) -> None:
        sel = [n for n in self.canvas_view.selected_names if n != "__reference_image__"]
        if not sel:
            self._on_status("请先点选画布上要编排出现次序的元素")
            return
        snap = self.state.set_frame_step(sel, step_val if step_val > 0 else None)
        self.canvas_view.reload_from_state(snap)
        self._refresh_ui_state()

    def _act_audit_reaction_balance(self) -> None:
        res = self.state.core_gesture({"op": "audit_reaction"})
        if not res.get("ok"):
            QMessageBox.information(self, "反应守恒与原子经济性检查", str(res.get("error") or "当前画布暂无可检查的反应式。"))
            return
        r_f = res.get("reactant_formula_sum") or "—"
        p_f = res.get("product_formula_sum") or "—"
        ae = res.get("atom_economy_pct")
        ae_s = f"{ae:.1f}%" if isinstance(ae, (int, float)) else "—"
        byp = ", ".join(res.get("inferred_byproducts") or []) or "无"
        miss = ", ".join(res.get("inferred_missing_reagents") or []) or "无"
        summary = res.get("summary") or ("严格质量守恒" if res.get("balanced") else "存在未配平差值")
        QMessageBox.information(
            self,
            "反应质量守恒与原子经济性审计",
            f"结论：{summary}\n\n"
            f"反应物总分子式：{r_f}\n"
            f"产物总分子式：{p_f}\n"
            f"原子经济性 (AE)：{ae_s}\n"
            f"推断未写出副产物：{byp}\n"
            f"推断缺失共反应试剂：{miss}",
        )

    def _act_insert_v088_diagram(self, payload: Dict[str, Any], label: str) -> None:
        req = dict(payload)
        if req.get("op") in ("cv_curve", "gcd_curve", "chiral_hplc", "spectrum_plot") and self.canvas_view.selected_names:
            req["target"] = self.canvas_view.selected_names[0]
        res = self.state.core_gesture(req)
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已插入{label}")
        else:
            self._on_status(f"插入失败：{res.get('error', '')}")

    def _act_import_cif_pdb_dialog(self) -> None:
        fp, _ = QFileDialog.getOpenFileName(
            self, "选择单晶 .cif 或 .pdb 文件", str(self.state.doc_path.parent),
            "晶体与配体结构 (*.cif *.pdb);;所有文件 (*.*)",
        )
        if not fp:
            return
        style_choice, ok = QInputDialog.getItem(
            self, "选择单晶投影风格", "呈现风格：", ["ORTEP 热椭球出版风格 (ortep)", "CPK 球棍风格 (ball_stick)", "可编辑 2D/3D 线框分子 (wireframe)"], 0, False
        )
        if not ok:
            return
        st = "ortep" if "ortep" in style_choice else ("ball_stick" if "ball_stick" in style_choice else "wireframe")
        op = "import_pdb" if Path(fp).suffix.lower() == ".pdb" else "import_cif"
        res = self.state.core_gesture({"op": op, "path": fp, "style": st, "annotate_bonds": True})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已导入单晶结构「{Path(fp).name}」（{res.get('atom_count', 0)} 原子）")
        else:
            QMessageBox.warning(self, "导入失败", str(res.get("error") or "无法解析该晶体文件。"))

    def _act_hrms_isotope_plot_selected(self) -> None:
        mols = [x["name"] for x in (self.canvas_view.snap.get("items") or []) if x.get("type") == "mol"]
        sel = [n for n in self.canvas_view.selected_names if n in mols]
        tgt = sel[0] if sel else (mols[0] if mols else None)
        if not tgt:
            tgt, ok = QInputDialog.getText(self, "HRMS 同位素峰簇模拟", "输入分子式或 SMILES（如 C12H10BrClO）：", text="Brc1ccccc1")
            if not ok or not tgt.strip():
                return
        res = self.state.core_gesture({"op": "hrms_plot", "mol": tgt, "adduct": "M+H", "target_anchor": sel[0] if sel else None})
        if res.get("ok"):
            self.canvas_view.reload_from_state(res.get("snapshot"), fit=True)
            self._refresh_ui_state()
            self._on_status(f"✓ 已生成 HRMS 同位素峰簇图（理论主峰 {res.get('base_peak_mz')}）")

    def _act_insert_hplc_dialog(self) -> None:
        ee_val, ok = QInputDialog.getDouble(self, "手性 HPLC 双峰图", "输入对映体过量值 ee (%)（填 0 绘制消旋对照）：", 94.0, 0.0, 99.9, 1)
        if not ok:
            return
        self._act_insert_v088_diagram(
            {"op": "chiral_hplc", "rt_major": 12.4, "rt_minor": 15.8, "ee_pct": ee_val, "racemic": ee_val <= 0.05, "title": "Chiral HPLC"},
            f"手性 HPLC 色谱图（{ee_val:.1f}% ee）",
        )

    def _act_import_spectrum_csv_dialog(self) -> None:
        fp, _ = QFileDialog.getOpenFileName(self, "导入 CSV / TXT 实验光谱数据", str(self.state.doc_path.parent), "数据文件 (*.csv *.txt *.dat);;所有文件 (*.*)")
        if not fp:
            return
        kind_s, ok = QInputDialog.getItem(self, "选择光谱类型", "横纵轴风格：", ["UV-Vis 紫外吸收 (uv_vis)", "IR 红外透射率倒序 (ir)", "荧光发射光谱 (fluorescence)", "HPLC 色谱曲线 (hplc)"], 0, False)
        if not ok:
            return
        if "hplc" in kind_s:
            payload = {"op": "chiral_hplc", "data_path": fp, "title": Path(fp).stem}
        else:
            kd = "ir" if "(ir)" in kind_s else ("fluorescence" if "fluorescence" in kind_s else "uv_vis")
            payload = {"op": "spectrum_plot", "kind": kd, "data_path": fp, "title": Path(fp).stem}
        self._act_insert_v088_diagram(payload, f"实测矢量谱图（{Path(fp).name}）")

    def _act_insert_ligplot_selected(self) -> None:
        mols = [x["name"] for x in (self.canvas_view.snap.get("items") or []) if x.get("type") == "mol"]
        sel = [n for n in self.canvas_view.selected_names if n in mols]
        tgt = sel[0] if sel else (mols[0] if mols else "aspirin")
        self._act_insert_v088_diagram(
            {
                "op": "ligand_interaction",
                "mol": tgt,
                "interactions": [
                    {"residue": "Asp189", "kind": "hbond", "dist": "2.8 Å"},
                    {"residue": "Trp215", "kind": "pi_pi"},
                    {"residue": "Lys145", "kind": "salt_bridge", "dist": "3.1 Å"},
                    {"residue": "Val213", "kind": "hydrophobic"},
                ],
                "title": "2D Ligand–Pocket Interactions",
            },
            "2D 蛋白-配体作用图",
        )

    def _act_insert_cyclic_peptide_dialog(self) -> None:
        seq, ok = QInputDialog.getText(
            self,
            "环肽 / 二硫键 / HELM 多肽",
            "输入多肽序列（支持非天然单体 D-Ala/Aib/PEG4/MMAE 或标准 HELM 串）：",
            text="PEPTIDE1{A.G.C.F.W.C.K}$PEPTIDE1,PEPTIDE1,3:R3-6:R3$$$",
        )
        if not ok or not seq.strip():
            return
        self._act_insert_v088_diagram({"op": "cyclic_peptide", "sequence": seq.strip(), "cyclic": True}, "环肽 / HELM 结构图")

    def _act_show_ground_knowledge(self) -> None:
        res = self.state.core_gesture({"op": "ground_knowledge", "scale_mmol": 0.5})
        if not res.get("ok"):
            QMessageBox.information(self, "零幻觉化学事实卡", str(res.get("error") or "当前画布暂无分子可核验。"))
            return
        zh = str(res.get("ready_to_cite_zh") or "")
        en = str(res.get("ready_to_cite_en") or "")
        guards = res.get("hallucination_guards") or []
        g_txt = ("\n\n⚠ 重点核对提醒：\n" + "\n".join(f"• {g}" for g in guards)) if guards else ""
        full_txt = f"{zh}\n\n--- 英文 SI 可直接引用 ---\n{en}{g_txt}"
        dlg = QDialog(self)
        dlg.setWindowTitle("确定性化学真值事实卡（零幻觉核验）")
        dlg.resize(620, 440)
        lay = QVBoxLayout(dlg)
        ed = QTextEdit()
        ed.setReadOnly(True)
        ed.setPlainText(full_txt)
        lay.addWidget(ed, 1)
        row = QHBoxLayout()
        b_cp = QPushButton("一键复制到剪贴板")
        b_cp.setObjectName("primaryBtn")
        b_cp.clicked.connect(lambda: (QApplication.clipboard().setText(full_txt), self._on_status("✓ 已复制确定性化学事实卡")))
        b_cl = QPushButton("关闭")
        b_cl.clicked.connect(dlg.accept)
        row.addStretch()
        row.addWidget(b_cp)
        row.addWidget(b_cl)
        lay.addLayout(row)
        dlg.exec()

    def _act_verify_cdx_roundtrip(self) -> None:
        res = self.state.core_gesture({"op": "verify_cdx_roundtrip"})
        if not res.get("ok"):
            QMessageBox.warning(self, "CDX 保真体检", str(res.get("error") or "校验失败。"))
            return
        orig = res.get("original") or {}
        rt_cdx = res.get("cdx_roundtrip") or {}
        issues = res.get("issues") or []
        status = "✓ 完全无损通过（二进制 .cdx 与 .cdxml 分子/原子/键 100% 保留）" if res.get("lossless") else ("⚠ 检出差异：\n" + "\n".join(issues))
        QMessageBox.information(
            self,
            "ChemDraw (.cdx / .cdxml) 无损往返体检",
            f"{status}\n\n原始图纸：{orig.get('mols', 0)} 分子 / {orig.get('atoms', 0)} 原子 / {orig.get('bonds', 0)} 键\n"
            f"CDX 回读：{rt_cdx.get('mols', 0)} 分子 / {rt_cdx.get('atoms', 0)} 原子 / {rt_cdx.get('bonds', 0)} 键",
        )

    def _act_export_team_pack(self) -> None:
        fp, _ = QFileDialog.getSaveFileName(
            self, "导出课题组一键分享包", str(self.state.doc_path.parent / "课题组化学配置包.csmith-pack"),
            "ChemSmith 配置包 (*.csmith-pack)",
        )
        if not fp:
            return
        res = self.state.core_gesture({"op": "export_team_pack", "out_path": fp, "pack_name": Path(fp).stem})
        if res.get("ok"):
            cnt = res.get("counts") or {}
            QMessageBox.information(
                self,
                "导出成功",
                f"已打包生成：{Path(res['pack_path']).name}\n\n"
                f"包含：{cnt.get('nicknames', 0)} 条自定义缩写、{cnt.get('motifs', 0)} 个自定义矢量积木、"
                f"{cnt.get('vault_files', 0)} 个素材文件、{cnt.get('prefs', 0)} 条画风习惯。\n发给同门直接一键导入即可同步。",
            )

    def _act_import_team_pack(self) -> None:
        fp, _ = QFileDialog.getOpenFileName(
            self, "导入同门分享的课题组配置包", str(self.state.doc_path.parent),
            "ChemSmith 配置包 (*.csmith-pack *.zip)",
        )
        if not fp:
            return
        res = self.state.core_gesture({"op": "import_team_pack", "pack_path": fp})
        if res.get("ok"):
            m = res.get("merged") or {}
            self._refresh_ui_state()
            QMessageBox.information(
                self,
                "同步完成",
                f"已无损合并「{res.get('pack_name')}」：\n"
                f"新增 {m.get('nicknames_added', 0)} 条缩写、{m.get('motifs_added', 0)} 个积木、"
                f"{m.get('vault_files_copied', 0)} 个素材文件、{m.get('prefs_added', 0)} 条画风习惯。",
            )

    def _act_copy_smiles(self) -> None:
        mols = [x["name"] for x in (self.canvas_view.snap.get("items") or []) if x.get("type") == "mol"]
        sel = [n for n in self.canvas_view.selected_names if n in mols]
        tgt = sel[0] if sel else (mols[0] if mols else None)
        if not tgt:
            self._on_status("当前画布没有分子可复制 SMILES")
            return
        res = self.state.core_gesture({"op": "chem_properties", "mol": tgt})
        smi = str(res.get("canonical_smiles") or res.get("smiles") or "")
        if smi:
            QApplication.clipboard().setText(smi)
            self._on_status(f"✓ 已复制「{tgt}」的 SMILES：{smi[:48]}")
        else:
            self._on_status("无法解析该分子的 SMILES")

    def _act_copy_inchi(self) -> None:
        mols = [x["name"] for x in (self.canvas_view.snap.get("items") or []) if x.get("type") == "mol"]
        sel = [n for n in self.canvas_view.selected_names if n in mols]
        tgt = sel[0] if sel else (mols[0] if mols else None)
        if not tgt:
            self._on_status("当前画布没有分子可复制 InChIKey")
            return
        res = self.state.core_gesture({"op": "chem_properties", "mol": tgt})
        txt = str(res.get("inchikey") or res.get("inchi") or "")
        if txt:
            QApplication.clipboard().setText(txt)
            self._on_status(f"✓ 已复制「{tgt}」的 InChIKey：{txt}")

    def _act_open_pages_dialog(self) -> None:
        dlg = QDialog(self)
        dlg.setWindowTitle("多页文档管理（支持 SI 多页排版与多页 PDF 导出）")
        dlg.resize(460, 340)
        lay = QVBoxLayout(dlg)
        lw = QListWidget()
        lay.addWidget(lw, 1)

        def _refresh_list() -> None:
            lw.clear()
            r = self.state.core_gesture({"op": "pages", "action": "list"})
            for p in r.get("pages") or []:
                mark = "● 当前页  " if p.get("active") else "○        "
                it = QListWidgetItem(f"{mark}{p['title']}  （{p['item_count']} 个元素）")
                it.setData(Qt.ItemDataRole.UserRole, int(p["index"]))
                lw.addItem(it)

        def _do_add() -> None:
            t, ok = QInputDialog.getText(dlg, "新增页面", "页面标题：", text=f"Scheme {lw.count() + 1}")
            if not ok:
                return
            r = self.state.core_gesture({"op": "pages", "action": "add", "title": t.strip() or f"Page {lw.count() + 1}"})
            if r.get("ok"):
                self.canvas_view.reload_from_state(r.get("snapshot"), fit=True)
                self._refresh_ui_state()
                _refresh_list()

        def _do_switch() -> None:
            it = lw.currentItem()
            if not it:
                return
            r = self.state.core_gesture({"op": "pages", "action": "switch", "page_index": int(it.data(Qt.ItemDataRole.UserRole))})
            if r.get("ok"):
                self.canvas_view.reload_from_state(r.get("snapshot"), fit=True)
                self._refresh_ui_state()
                _refresh_list()

        def _do_pdf() -> None:
            fp, _ = QFileDialog.getSaveFileName(dlg, "导出多页出版级 PDF", str(self.state.doc_path.with_suffix(".pdf")), "PDF 文档 (*.pdf)")
            if not fp:
                return
            r = self.state.core_gesture({"op": "pages", "action": "export_pdf", "out_pdf_path": fp})
            if r.get("ok"):
                QMessageBox.information(dlg, "导出成功", f"已导出 {r.get('page_count', 1)} 页 PDF：{Path(r['pdf_path']).name}")

        lw.itemDoubleClicked.connect(lambda _it: _do_switch())
        row = QHBoxLayout()
        for lbl, fn in (("＋ 新增空白页", _do_add), ("切换到选中页", _do_switch), ("导出多页 PDF…", _do_pdf)):
            b = QPushButton(lbl)
            b.clicked.connect(fn)
            row.addWidget(b)
        b_cl = QPushButton("关闭")
        b_cl.clicked.connect(dlg.accept)
        row.addStretch()
        row.addWidget(b_cl)
        lay.addLayout(row)
        _refresh_list()
        dlg.exec()

    def _act_open_layers_dialog(self) -> None:
        dlg = QDialog(self)
        dlg.setWindowTitle("语义图层管理（隐藏后导出 PNG / SVG / PDF / CDX 同步生效）")
        dlg.resize(440, 280)
        lay = QVBoxLayout(dlg)
        res = self.state.core_gesture({"op": "layers", "action": "list"})
        for linfo in res.get("layers") or []:
            row = QHBoxLayout()
            lname = str(linfo["name"])
            lbl = QLabel(f"{linfo['label']}  （{linfo['item_count']} 项）")
            row.addWidget(lbl, 1)
            cb_vis = QCheckBox("显示")
            cb_vis.setChecked(bool(linfo.get("visible", True)))
            cb_vis.toggled.connect(lambda checked, ln=lname: self._toggle_layer_flag(ln, visible=checked))
            cb_lck = QCheckBox("锁定")
            cb_lck.setChecked(bool(linfo.get("locked", False)))
            cb_lck.toggled.connect(lambda checked, ln=lname: self._toggle_layer_flag(ln, locked=checked))
            row.addWidget(cb_vis)
            row.addWidget(cb_lck)
            lay.addLayout(row)
        lay.addStretch()
        b_cl = QPushButton("完成")
        b_cl.setObjectName("primaryBtn")
        b_cl.clicked.connect(dlg.accept)
        lay.addWidget(b_cl, 0, Qt.AlignmentFlag.AlignRight)
        dlg.exec()

    def _toggle_layer_flag(self, layer_name: str, *, visible: Optional[bool] = None, locked: Optional[bool] = None) -> None:
        if visible is not None:
            r = self.state.core_gesture({"op": "layers", "action": "set_visible", "layer": layer_name, "visible": visible})
        else:
            r = self.state.core_gesture({"op": "layers", "action": "set_locked", "layer": layer_name, "locked": locked})
        if r.get("ok"):
            self.canvas_view.reload_from_state(r.get("snapshot"))
            self._refresh_ui_state()

    def _act_remove_bg_and_add_vault(self) -> None:
        fp, _ = QFileDialog.getOpenFileName(
            self, "选择需要一键去白底的图片（药丸 / 烧瓶 / 文献截图）", str(self.state.doc_path.parent),
            "图片 (*.png *.jpg *.jpeg *.webp *.bmp)",
        )
        if not fp:
            return
        alias_s, ok = QInputDialog.getText(self, "素材别名", "去白底后自动收录进个人素材库，起个好记的名字：", text=f"{Path(fp).stem}_透明")
        if not ok:
            return
        res = self.state.core_gesture({"op": "remove_bg", "image_path": fp, "vault_alias": alias_s.strip() or Path(fp).stem})
        if res.get("ok"):
            self._on_status(f"✓ 已去白底并生成透明 PNG（{Path(res['out_path']).name}），且已收录个人素材库")
        else:
            QMessageBox.warning(self, "去底失败", str(res.get("error") or "无法处理该图片。"))

    def _on_frame_preview_changed(self, val: int) -> None:
        self.canvas_view._preview_frame_step = int(val)
        max_s = max(1, int(getattr(self, "_demo_max_step", 4) or 4))
        self.lbl_frame_preview.setText("预演：全部显示" if val == 0 else f"第 {val}/{max_s} 步")
        self._update_demo_caption(int(val))
        self.canvas_view._rebuild_overlays()

    def _act_export_frame_sequence(self) -> None:
        from .book import export_frame_sequence

        out_dir = QFileDialog.getExistingDirectory(self, "选择对齐递进帧导出文件夹", str(self.state.doc_path.parent))
        if not out_dir:
            return
        cv = self.state._load()
        stem = self.state.doc_path.name.replace(".csmith.json", "")
        res = export_frame_sequence(cv._wb, out_dir, stem=stem, emit_png=True, emit_pptx=True)
        if res.get("ok"):
            self._on_status(f"✓ 已导出 {res.get('frame_count')} 帧零抖动递进图（PNG + 可编辑 PPT）：{out_dir}")

    def _act_sample_book_style(self) -> None:
        from .book import bind_book_style_from_file

        fp, _ = QFileDialog.getOpenFileName(
            self,
            "选择一张最满意的基准图或旧组会 PPT 吸取画风",
            str(self.state.doc_path.parent),
            "化学或 PPT 文件 (*.cdx *.cdxml *.csmith.json *.pptx *.docx);;所有文件 (*.*)",
        )
        if not fp:
            return
        try:
            bk = bind_book_style_from_file(self.state.doc_path.parent, fp)
            sl = bk.get("style_lock") or {}
            self._refresh_ui_state()
            QMessageBox.information(
                self,
                "已锁定本画册画风基准",
                f"来源：{sl.get('source_sample')}\n"
                f"键长：{sl.get('bond_length')} pt ｜ 线宽：{sl.get('line_width')} pt\n"
                f"标签字号：{sl.get('label_size')} pt ｜ 限位框宽：{sl.get('frame_width_pt')} pt\n"
                f"已提取克制色板 {len(sl.get('allowed_palette') or [])} 色，全册新图自动继承。",
            )
        except Exception as exc:
            QMessageBox.warning(self, "吸取画风失败", str(exc))

    def _act_mark_doc_override(self) -> None:
        from .book import mark_doc_style_override

        mark_doc_style_override(self.state.doc_path, ["palette", "scale"], note="手动标记为本图特例")
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()
        self._on_status("已将当前图标记为「本图特例」（体检墙将放行本图特殊配色与尺码）")

    def _act_reset_doc_to_book_style(self) -> None:
        from .book import apply_book_style_to_doc

        res = apply_book_style_to_doc(self.state.doc_path, reset_overrides=True)
        if res.get("ok"):
            self.canvas_view.reload_from_state(fit=True)
            self._refresh_ui_state()
            self._on_status("✓ 已将当前图一键恢复为本画册统一画风规范")
        else:
            QMessageBox.information(self, "提示", str(res.get("error") or "尚未设置画册基准"))

    def _act_open_book_term_sync(self) -> None:
        from .book import replace_book_term, scan_book_terms

        dlg = QDialog(self)
        dlg.setWindowTitle("全册口径与实验数据联动替换")
        dlg.resize(480, 340)
        lay = QVBoxLayout(dlg)
        row1 = QHBoxLayout()
        ed_old = QLineEdit()
        ed_old.setPlaceholderText("查找旧词或旧数据（如：0.2 M、THF 或 3a）")
        b_scan = QPushButton("扫描全册")
        row1.addWidget(ed_old, 1)
        row1.addWidget(b_scan)
        lay.addLayout(row1)
        ed_new = QLineEdit()
        ed_new.setPlaceholderText("统一替换为（如：0.1 M、toluene 或 4a）")
        lay.addWidget(ed_new)
        lw = QListWidget()
        lay.addWidget(lw, 1)

        def _scan() -> None:
            lw.clear()
            for m in scan_book_terms(self.state.doc_path.parent, ed_old.text()):
                lw.addItem(f"{m['name']}  （命中 {m['hits']} 处）")

        def _apply() -> None:
            r = replace_book_term(self.state.doc_path.parent, ed_old.text(), ed_new.text())
            if r.get("ok"):
                self.canvas_view.reload_from_state()
                self._refresh_ui_state()
                QMessageBox.information(dlg, "全册同步完成", f"已同步更新 {r['updated_file_count']} 张图纸，共替换 {r['total_replacements']} 处（均已留存撤回检查点）。")
                dlg.accept()

        b_scan.clicked.connect(_scan)
        bot = QHBoxLayout()
        b_go = QPushButton("全册同步替换")
        b_go.setObjectName("primaryBtn")
        b_go.clicked.connect(_apply)
        b_cl = QPushButton("关闭")
        b_cl.clicked.connect(dlg.reject)
        bot.addStretch()
        bot.addWidget(b_go)
        bot.addWidget(b_cl)
        lay.addLayout(bot)
        dlg.exec()

    def _act_open_book_audit_wall(self) -> None:
        from .book import audit_book_consistency

        rep = audit_book_consistency(self.state.doc_path.parent)
        dlg = QDialog(self)
        dlg.setWindowTitle(f"全册多图一致性体检墙 — {rep.get('book_name')}")
        dlg.resize(620, 420)
        lay = QVBoxLayout(dlg)
        hdr = QLabel(
            f"共检查 {rep.get('figure_count', 0)} 张图纸，其中 {rep.get('flagged_figure_count', 0)} 张存在提醒（双击任意一项立即跳转打开精修）"
        )
        hdr.setStyleSheet("font-size:12px; font-weight:600; color:#1e293b;")
        lay.addWidget(hdr)
        lw = QListWidget()
        for f in rep.get("figures") or []:
            sc = f.get("scale_ratio_vs_book")
            sc_s = f"尺码 {sc:.2f}×" if isinstance(sc, (int, float)) else "无基准"
            pt_s = f"最小字 {f.get('min_print_font_pt', '?')}pt"
            ov_s = " [本图特例]" if f.get("style_override_fields") else ""
            st_s = f"⚠ {f.get('issue_count', 0)} 项提醒" if f.get("issue_count", 0) else "✓ 正常"
            it = QListWidgetItem(f"{st_s} ｜ {f.get('name')} ｜ {sc_s} ｜ {pt_s}{ov_s}")
            it.setData(Qt.ItemDataRole.UserRole, f.get("doc"))
            lw.addItem(it)
        lay.addWidget(lw, 1)

        def _jump(item: QListWidgetItem) -> None:
            dp = item.data(Qt.ItemDataRole.UserRole)
            if dp and Path(str(dp)).is_file():
                self._switch_to_session_doc(str(dp))
                dlg.accept()

        lw.itemDoubleClicked.connect(_jump)
        b_cl = QPushButton("关闭")
        b_cl.clicked.connect(dlg.reject)
        lay.addWidget(b_cl, 0, Qt.AlignmentFlag.AlignRight)
        dlg.exec()

    def _act_delete_selected(self) -> None:
        if not self.canvas_view.selected_names:
            return
        names = list(self.canvas_view.selected_names)
        had_ref = "__reference_image__" in names
        real_names = [n for n in names if n != "__reference_image__"]
        for n in real_names:
            self.state.edit(n, remove=True)
        self.canvas_view.selected_names.clear()
        if had_ref:
            self._act_clear_reference_image()
            return
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()
        self._on_status("已删除所选内容")

    def _nudge_selected(self, dx_bl: float, dy_bl: float) -> None:
        if not self.canvas_view.selected_names:
            return
        self.state.move(self.canvas_view.selected_names[0], dx_bl, dy_bl)
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _act_toggle_conflict_boxes(self, checked: bool) -> None:
        self.canvas_view.show_conflict_boxes = bool(checked)
        self.canvas_view._rebuild_overlays()
        self._on_status("已显示重叠区域定位框（悬停黄框可看详情）" if checked else "已隐藏重叠定位框")

    def _dismiss_teach_bar(self) -> None:
        edits = (self.canvas_view.snap or {}).get("live_edits") or []
        self._teach_dismissed_sig = tuple(str(e.get("summary") or "") for e in edits)
        self.teach_bar.setVisible(False)

    def _open_teach_dialog(self) -> None:
        edits = (self.canvas_view.snap or {}).get("live_edits") or []
        dlg = TeachAIDialog(edits, self)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self.state.record_feedback(note=dlg.ed_note.toPlainText().strip(), scope="local_lab_preference", promote=True, pin=True)
            self.teach_bar.setVisible(False)
            self.canvas_view.reload_from_state()
            self._refresh_ui_state()
            self._on_status("AI 已记住你的画风习惯，新会话也会自动遵守")

    def _resolve_selected_note(self) -> None:
        it = self.list_notes.currentItem()
        if not it:
            return
        self.state.resolve_note(str(it.data(Qt.ItemDataRole.UserRole)))
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _delete_selected_note(self) -> None:
        it = self.list_notes.currentItem()
        if not it:
            return
        self.state.delete_note(str(it.data(Qt.ItemDataRole.UserRole)))
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _add_manual_habit(self) -> None:
        txt = self.ed_new_habit.text().strip()
        if not txt:
            return
        from .workbench.journal import record_coaching_note

        record_coaching_note(txt, scope="local_lab_preference", home=self.state.home, auto_promote=True, pin=True)
        self.ed_new_habit.clear()
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()
        self._on_status("已记住该画风习惯")

    def _toggle_selected_pref(self) -> None:
        it = self.list_prefs.currentItem()
        if not it:
            return
        self.state.toggle_pref(str(it.data(Qt.ItemDataRole.UserRole)))
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _delete_selected_pref(self) -> None:
        it = self.list_prefs.currentItem()
        if not it:
            return
        self.state.delete_pref(str(it.data(Qt.ItemDataRole.UserRole)))
        self.canvas_view.reload_from_state()
        self._refresh_ui_state()

    def _on_skip_ai(self) -> None:
        self.canvas_view.skip_ai_playback()
        self.ai_bar.setVisible(False)

    # ---- IPC & Disk Auto-Sync ----

    def _on_ipc_message(self, msg: Dict[str, Any]) -> Dict[str, Any]:
        cmd = str(msg.get("cmd") or "")
        if cmd == "ping":
            return {"ok": True, "doc": str(self.state.doc_path)}
        if cmd == "show_window":
            self.ipcShowWindowReceived.emit()
            return {"ok": True}
        if cmd == "switch_doc":
            dp = str(msg.get("doc_path") or "")
            preset = str(msg.get("preset") or "slide")
            if dp:
                self.ipcSwitchDocReceived.emit(dp, preset)
                return {"ok": True}
            return {"ok": False, "error": "Missing doc_path"}
        if cmd == "doc_saved":
            dp = str(msg.get("doc_path") or "")
            if dp:
                self.ipcDocSavedReceived.emit(dp)
                return {"ok": True}
            return {"ok": False, "error": "Missing doc_path"}
        if cmd == "ai_step":
            doc = msg.get("doc")
            if isinstance(doc, dict):
                # Serialize IPC SVG rendering to prevent concurrent RDKit/SVG thread storms on large schemes
                with self._ipc_render_lock:
                    frame = StudioState.render_doc_to_svg_frame(
                        doc,
                        label=str(msg.get("label") or "AI 正在绘制…"),
                        target_bbox_bl=msg.get("target_bbox_bl"),
                    )
                frame["doc_path"] = msg.get("doc_path")
                self.ipcStepReceived.emit(frame)
                return {"ok": True}
            return {"ok": False, "error": "Missing doc"}
        if cmd == "shutdown":
            self.ipcShutdownReceived.emit()
            return {"ok": True}
        return {"ok": False, "error": f"Unknown IPC cmd: {cmd}"}

    def _handle_ipc_switch_doc(self, dp: str, preset: str) -> None:
        if self._demo_active:
            self._cleanup_demo_state(restore_orig=False)
        self._other_session_notice = ""
        self.state.switch_doc(dp, preset=preset)
        self._ipc.update_doc(self.state.doc_path)
        self._last_sync_ts = int(time.time())
        self.canvas_view.selected_names.clear()
        self.canvas_view.reload_from_state(fit=True)
        self._refresh_ui_state()
        if not self.isVisible() or self.isMinimized():
            self._bring_to_front()

    def _handle_ipc_doc_saved(self, dp: str) -> None:
        try:
            saved_p = Path(dp).expanduser().resolve()
        except Exception:
            return
        if saved_p == self.state.doc_path:
            if not self.canvas_view._ai_playing and self.canvas_view._drag_state is None:
                self.state.sync_external_baseline()
                self._teach_dismissed_sig = ()
                self._last_sync_ts = int(time.time())
                self.canvas_view.reload_from_state()
                self._refresh_ui_state()
                self._on_status("图已自动同步更新")
        else:
            # If user is currently looking at the onboarding demo or an empty canvas, follow the AI's new figure immediately!
            cur_items = (self.canvas_view.snap or {}).get("items") or []
            if (self._demo_active or not cur_items) and saved_p.is_file() and saved_p.name != "_onboarding_demo.csmith.json":
                if self._demo_active:
                    self._cleanup_demo_state(restore_orig=False)
                self._other_session_notice = ""
                self.state.switch_doc(saved_p)
                self._ipc.update_doc(self.state.doc_path)
                self._last_sync_ts = int(time.time())
                self.canvas_view.selected_names.clear()
                self.canvas_view.reload_from_state(fit=True)
                self._refresh_ui_state()
                self._on_status(f"已自动切换到 AI 刚绘制的新图纸：{saved_p.name}")
                if not self.isVisible() or self.isMinimized():
                    self._bring_to_front()
                else:
                    self.raise_()
                return
            ws_lbl, title = _derive_session_label(saved_p)
            self._other_session_notice = f"另有会话更新：{title}"
            self._last_pill_sig = None
            self._update_session_pill()
            self._on_status(f"其他会话（{ws_lbl}）刚更新了「{title}」，点顶部绿色连接栏可随时切换查看")

    def _handle_ipc_step(self, frame: Dict[str, Any]) -> None:
        if self._demo_active:
            self._cleanup_demo_state(restore_orig=False)
        dp = frame.get("doc_path")
        switched = False
        if dp and Path(dp).resolve() != self.state.doc_path:
            self._other_session_notice = ""
            self.state.switch_doc(dp)
            self._ipc.update_doc(self.state.doc_path)
            switched = True
        else:
            self.state.sync_external_baseline()
        self._teach_dismissed_sig = ()
        self._last_sync_ts = int(time.time())
        self._update_session_pill()
        self.ai_bar.setVisible(True)
        self.lbl_ai_status.setText(f"AI 实时执笔：{frame.get('label', '')}")
        self.canvas_view.enqueue_ai_step(frame)
        # Never steal keyboard focus repeatedly on every drawing step; only wake if hidden/minimized or first step of a new doc
        if not self.isVisible() or self.isMinimized():
            self._bring_to_front()
        elif switched:
            self.raise_()

    def _poll_file_change(self) -> None:
        self._refresh_shell_status()
        self._check_layout_hot_reload()
        if self.canvas_view._ai_playing or self.canvas_view._drag_state is not None:
            return
        ver = self.state.version_info()
        mt = int(ver.get("mtime_ns", 0))
        pill_sig = (str(self.state.doc_path), mt, self._other_session_notice)
        if pill_sig != self._last_pill_sig:
            self._last_pill_sig = pill_sig
            self._update_session_pill()
        if mt != self._last_mtime_ns and mt > 0:
            if self.state.is_external_change():
                self.state.sync_external_baseline()
                self._teach_dismissed_sig = ()
            self._last_sync_ts = int(time.time())
            self.canvas_view.reload_from_state()
            self._refresh_ui_state()
            self._on_status("图已自动同步更新")

    # ---- Detachable Floating Docks (Analysis / Shared Custom Tools / Alignment Micro-Edit) & Drag-Drop ----

    def _build_floating_docks(self) -> None:
        from .ui_workbench import get_workspace_layout_path, load_workspace_layout

        self._layout_mtime_ns: int = 0
        self._syncing_docks: bool = False
        self._dock_map: Dict[str, QDockWidget] = {}
        self._dock_menu_actions: Dict[str, QAction] = {
            "analysis_dock": self.act_dock_analysis,
            "custom_tools_dock": self.act_dock_custom,
            "layout_micro_dock": self.act_dock_layout,
            "element_props_dock": self.act_dock_props,
        }
        feats = (
            QDockWidget.DockWidgetFeature.DockWidgetMovable
            | QDockWidget.DockWidgetFeature.DockWidgetFloatable
            | QDockWidget.DockWidgetFeature.DockWidgetClosable
        )
        dock_qss = (
            "QDockWidget { font-size:12px; font-weight:700; color:#0f172a; }"
            "QDockWidget::title { background:#f1f5f9; padding:6px 10px; border-bottom:1px solid #cbd5e1; }"
        )

        # 1. 分子信息浮窗 (Live ChemDraw-style Analysis Window)
        self.analysis_dock = QDockWidget("分子信息", self)
        self.analysis_dock.setObjectName("analysis_dock")
        self.analysis_dock.setFeatures(feats)
        self.analysis_dock.setStyleSheet(dock_qss)
        aw = QWidget()
        aw.setMinimumWidth(255)
        al = QVBoxLayout(aw)
        al.setContentsMargins(10, 8, 10, 8)
        al.setSpacing(6)
        self.lbl_dock_mol_title = QLabel("点击画布上任意分子即可实时查看")
        self.lbl_dock_mol_title.setStyleSheet("color:#475569; font-size:11.5px; font-weight:600;")
        self.lbl_dock_mol_title.setWordWrap(True)
        al.addWidget(self.lbl_dock_mol_title)

        self._analysis_fields: Dict[str, QLabel] = {}
        grid_a = QGridLayout()
        grid_a.setHorizontalSpacing(8)
        grid_a.setVerticalSpacing(4)
        for ri, (fk, flbl) in enumerate((
            ("formula", "分子式"),
            ("exact_mass", "精确质量"),
            ("mw", "分子量"),
            ("m_h", "[M+H]+"),
            ("m_na", "[M+Na]+"),
            ("ea", "元素分析"),
            ("stereo", "手性中心"),
        )):
            k_w = QLabel(flbl)
            k_w.setStyleSheet("color:#64748b; font-size:11.5px;")
            v_w = QLabel("—")
            v_w.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            v_w.setWordWrap(True)
            v_w.setStyleSheet("color:#0f172a; font-size:12px; font-weight:600;")
            grid_a.addWidget(k_w, ri, 0, Qt.AlignmentFlag.AlignTop)
            grid_a.addWidget(v_w, ri, 1)
            self._analysis_fields[fk] = v_w
        al.addLayout(grid_a)

        a_btns = QGridLayout()
        a_btns.setSpacing(5)
        self._last_dock_ea_text = ""
        btn_cp_h = QPushButton("复制 HRMS")
        btn_cp_h.setObjectName("topOutline")
        btn_cp_h.clicked.connect(self._act_copy_hrms_from_dock)
        btn_cp_ea = QPushButton("复制元素分析")
        btn_cp_ea.setObjectName("topOutline")
        btn_cp_ea.clicked.connect(self._act_copy_ea_from_dock)
        btn_flt_a = QPushButton("拖出成独立浮窗 / 停靠回主窗")
        btn_flt_a.setObjectName("topGhost")
        btn_flt_a.clicked.connect(lambda: self.analysis_dock.setFloating(not self.analysis_dock.isFloating()))
        a_btns.addWidget(btn_cp_h, 0, 0)
        a_btns.addWidget(btn_cp_ea, 0, 1)
        a_btns.addWidget(btn_flt_a, 1, 0, 1, 2)
        al.addLayout(a_btns)
        al.addStretch(1)
        self.analysis_dock.setWidget(aw)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, self.analysis_dock)
        self._dock_map["analysis_dock"] = self.analysis_dock

        # 2. 常用工具浮窗 (Human x Agent Shared Custom Toolbar)
        self.custom_tools_dock = QDockWidget("常用工具", self)
        self.custom_tools_dock.setObjectName("custom_tools_dock")
        self.custom_tools_dock.setFeatures(feats)
        self.custom_tools_dock.setStyleSheet(dock_qss)
        cw = QWidget()
        cw.setMinimumWidth(220)
        cl = QVBoxLayout(cw)
        cl.setContentsMargins(8, 8, 8, 8)
        cl.setSpacing(6)
        hint_c = QLabel("你和 AI 都可以把常用功能放到这里，拖动标题栏可浮在任意位置")
        hint_c.setWordWrap(True)
        hint_c.setStyleSheet("color:#64748b; font-size:11px;")
        cl.addWidget(hint_c)
        self._custom_tools_container = QWidget()
        self._custom_tools_grid = QGridLayout(self._custom_tools_container)
        self._custom_tools_grid.setContentsMargins(0, 0, 0, 0)
        self._custom_tools_grid.setSpacing(5)
        cl.addWidget(self._custom_tools_container)
        c_foot = QHBoxLayout()
        btn_cfg = QPushButton("+ 添加 / 删减工具…")
        btn_cfg.setObjectName("topOutline")
        btn_cfg.clicked.connect(self._act_customize_toolbar_dialog)
        btn_flt_c = QPushButton("浮出 / 停靠")
        btn_flt_c.setObjectName("topGhost")
        btn_flt_c.clicked.connect(lambda: self.custom_tools_dock.setFloating(not self.custom_tools_dock.isFloating()))
        c_foot.addWidget(btn_cfg)
        c_foot.addWidget(btn_flt_c)
        cl.addLayout(c_foot)
        cl.addStretch(1)
        self.custom_tools_dock.setWidget(cw)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, self.custom_tools_dock)
        self._dock_map["custom_tools_dock"] = self.custom_tools_dock

        # 3. 对齐与微调浮窗 (Dedicated Human Polish Floating Palette)
        self.layout_micro_dock = QDockWidget("对齐与微调", self)
        self.layout_micro_dock.setObjectName("layout_micro_dock")
        self.layout_micro_dock.setFeatures(feats)
        self.layout_micro_dock.setStyleSheet(dock_qss)
        lw = QWidget()
        lw.setMinimumWidth(210)
        ll = QVBoxLayout(lw)
        ll.setContentsMargins(8, 8, 8, 8)
        ll.setSpacing(6)
        g_l = QGridLayout()
        g_l.setSpacing(5)
        micro_actions = (
            ("水平居中", lambda: self._act_align("cy")),
            ("垂直居中", lambda: self._act_align("cx")),
            ("顶对齐", lambda: self._act_align("top")),
            ("底对齐", lambda: self._act_align("bottom")),
            ("对齐主环", lambda: self._act_align_pro("ring_center_y", "按主环对齐")),
            ("水平均分", lambda: self._act_pack("x")),
            ("对齐母核", self._act_align_scaffold),
            ("整行反应式", self._act_cleanup_reaction),
            ("规整结构", lambda: self._act_clean_selected(enforce_chair=False)),
            ("推开重叠", self._act_auto_reflow),
            ("左转 15°", lambda: self._act_rotate_selected(-15.0)),
            ("右转 15°", lambda: self._act_rotate_selected(15.0)),
            ("水平翻转", self._act_flip_h_selected),
            ("垂直翻转", self._act_flip_v_selected),
        )
        for idx_m, (m_lbl, m_fn) in enumerate(micro_actions):
            bm = QPushButton(m_lbl)
            bm.setObjectName("topOutline")
            bm.clicked.connect(m_fn)
            g_l.addWidget(bm, idx_m // 2, idx_m % 2)
        ll.addLayout(g_l)
        btn_flt_l = QPushButton("浮出 / 停靠")
        btn_flt_l.setObjectName("topGhost")
        btn_flt_l.clicked.connect(lambda: self.layout_micro_dock.setFloating(not self.layout_micro_dock.isFloating()))
        ll.addWidget(btn_flt_l)
        ll.addStretch(1)
        self.layout_micro_dock.setWidget(lw)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, self.layout_micro_dock)
        self._dock_map["layout_micro_dock"] = self.layout_micro_dock

        # 4. 元素属性浮窗 (Full Freedom Inspector: size/rotate/skew/stroke/color/arrow/explode)
        self.element_props_dock = QDockWidget("元素属性", self)
        self.element_props_dock.setObjectName("element_props_dock")
        self.element_props_dock.setFeatures(feats)
        self.element_props_dock.setStyleSheet(dock_qss)
        self.element_props_dock.setMinimumWidth(286)
        self._eyedropper_src_name: Optional[str] = None

        p_scroll = QScrollArea()
        p_scroll.setWidgetResizable(True)
        p_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        p_scroll.setFrameShape(QFrame.Shape.NoFrame)
        pw = QWidget()
        pw.setMinimumWidth(262)
        pl = QVBoxLayout(pw)
        pl.setContentsMargins(10, 8, 10, 8)
        pl.setSpacing(8)

        self.lbl_props_target = QLabel("在画布上点选任意元素，即可自由调尺寸、线条、颜色与箭头")
        self.lbl_props_target.setWordWrap(True)
        self.lbl_props_target.setStyleSheet("color:#334155; font-size:11.5px; font-weight:600;")
        pl.addWidget(self.lbl_props_target)

        def _sec_hdr(txt_h: str) -> QLabel:
            h_l = QLabel(txt_h)
            h_l.setStyleSheet("color:#1e3a8a; font-size:11.5px; font-weight:700; margin-top:2px;")
            return h_l

        # Section A: Size, rotation, skew, flip
        pl.addWidget(_sec_hdr("尺寸与角度"))
        g_sz = QGridLayout()
        g_sz.setSpacing(5)
        self.sp_prop_sx = QSpinBox()
        self.sp_prop_sx.setRange(15, 600)
        self.sp_prop_sx.setValue(100)
        self.sp_prop_sx.setSuffix(" %")
        self.sp_prop_sy = QSpinBox()
        self.sp_prop_sy.setRange(15, 600)
        self.sp_prop_sy.setValue(100)
        self.sp_prop_sy.setSuffix(" %")
        btn_apply_sz = QPushButton("应用尺寸")
        btn_apply_sz.setObjectName("topOutline")
        btn_apply_sz.clicked.connect(self._act_props_apply_size)
        g_sz.addWidget(QLabel("宽"), 0, 0)
        g_sz.addWidget(self.sp_prop_sx, 0, 1)
        g_sz.addWidget(QLabel("高"), 0, 2)
        g_sz.addWidget(self.sp_prop_sy, 0, 3)
        g_sz.addWidget(btn_apply_sz, 1, 0, 1, 4)

        self.sp_prop_rot = QDoubleSpinBox()
        self.sp_prop_rot.setRange(-360.0, 360.0)
        self.sp_prop_rot.setSingleStep(15.0)
        self.sp_prop_rot.setDecimals(1)
        self.sp_prop_rot.setSuffix("°")
        self.sp_prop_skew = QDoubleSpinBox()
        self.sp_prop_skew.setRange(-45.0, 45.0)
        self.sp_prop_skew.setSingleStep(5.0)
        self.sp_prop_skew.setDecimals(1)
        self.sp_prop_skew.setSuffix("°")
        btn_apply_ang = QPushButton("旋转 / 错切")
        btn_apply_ang.setObjectName("topOutline")
        btn_apply_ang.clicked.connect(self._act_props_apply_angle)
        g_sz.addWidget(QLabel("旋转"), 2, 0)
        g_sz.addWidget(self.sp_prop_rot, 2, 1)
        g_sz.addWidget(QLabel("错切"), 2, 2)
        g_sz.addWidget(self.sp_prop_skew, 2, 3)
        g_sz.addWidget(btn_apply_ang, 3, 0, 1, 4)

        btn_fh = QPushButton("水平翻转")
        btn_fh.setObjectName("topOutline")
        btn_fh.clicked.connect(self._act_flip_h_selected)
        btn_fv = QPushButton("垂直翻转")
        btn_fv.setObjectName("topOutline")
        btn_fv.clicked.connect(self._act_flip_v_selected)
        g_sz.addWidget(btn_fh, 4, 0, 1, 2)
        g_sz.addWidget(btn_fv, 4, 2, 1, 2)
        pl.addLayout(g_sz)

        # Section B: Stroke, dash, opacity, journal colors & B/W
        pl.addWidget(_sec_hdr("线条与颜色"))
        g_st = QGridLayout()
        g_st.setSpacing(5)
        self.sp_prop_lw = QDoubleSpinBox()
        self.sp_prop_lw.setRange(0.2, 10.0)
        self.sp_prop_lw.setSingleStep(0.2)
        self.sp_prop_lw.setDecimals(2)
        self.sp_prop_lw.setValue(1.20)
        self.sp_prop_lw.setSuffix(" pt")
        self.cb_prop_dash = QComboBox()
        self.cb_prop_dash.addItem("保持线型", None)
        self.cb_prop_dash.addItem("实线", "solid")
        self.cb_prop_dash.addItem("虚线", "dashed")
        self.cb_prop_dash.addItem("点划线", "dashdot")
        self.sp_prop_op = QSpinBox()
        self.sp_prop_op.setRange(10, 100)
        self.sp_prop_op.setSingleStep(10)
        self.sp_prop_op.setValue(100)
        self.sp_prop_op.setSuffix(" %")
        btn_apply_st = QPushButton("应用线条与透明度")
        btn_apply_st.setObjectName("topOutline")
        btn_apply_st.clicked.connect(self._act_props_apply_style)
        g_st.addWidget(QLabel("线宽"), 0, 0)
        g_st.addWidget(self.sp_prop_lw, 0, 1)
        g_st.addWidget(QLabel("线型"), 0, 2)
        g_st.addWidget(self.cb_prop_dash, 0, 3)
        g_st.addWidget(QLabel("不透明"), 1, 0)
        g_st.addWidget(self.sp_prop_op, 1, 1)
        g_st.addWidget(btn_apply_st, 1, 2, 1, 2)
        pl.addLayout(g_st)

        sw_row = QHBoxLayout()
        sw_row.setSpacing(5)
        for sw_hex, sw_tip in (
            ("#000000", "纯黑"),
            ("#1D4ED8", "期刊蓝"),
            ("#DC2626", "期刊红"),
            ("#15803D", "翡翠绿"),
            ("#D97706", "琥珀橙"),
            ("#7C3AED", "靛青紫"),
            ("#64748B", "置灰"),
        ):
            bsw = QPushButton()
            bsw.setFixedSize(24, 24)
            bsw.setToolTip(f"改色为{sw_tip}")
            bsw.setCursor(Qt.CursorShape.PointingHandCursor)
            bsw.setStyleSheet(
                f"QPushButton {{ background:{sw_hex}; border:1px solid #94a3b8; border-radius:5px; padding:0; }}"
                f"QPushButton:hover {{ border:2px solid #0f172a; }}"
            )
            bsw.clicked.connect(lambda _=False, hx=sw_hex, nm=sw_tip: self._act_props_pick_color(hx, nm))
            sw_row.addWidget(bsw)
        sw_row.addStretch(1)
        pl.addLayout(sw_row)

        bw_row = QHBoxLayout()
        bw_row.setSpacing(5)
        btn_bw = QPushButton("黑白印刷")
        btn_bw.setObjectName("topOutline")
        btn_bw.setToolTip("把选中元素（或整图）转为高对比度黑白印刷风格")
        btn_bw.clicked.connect(self._act_props_monochrome)
        btn_cb = QPushButton("色盲友好配色")
        btn_cb.setObjectName("topOutline")
        btn_cb.setToolTip("把选中元素映射为 Nature 推荐的 Okabe-Ito 色盲友好色板")
        btn_cb.clicked.connect(self._act_props_palette)
        bw_row.addWidget(btn_bw)
        bw_row.addWidget(btn_cb)
        pl.addLayout(bw_row)

        # Section C: Arrowhead & curved arrow arc tuning
        self._props_arrow_box = QWidget()
        al_ar = QVBoxLayout(self._props_arrow_box)
        al_ar.setContentsMargins(0, 2, 0, 0)
        al_ar.setSpacing(5)
        al_ar.addWidget(_sec_hdr("箭头形状与弧度"))
        g_ar = QGridLayout()
        g_ar.setSpacing(5)
        self.sp_prop_hs = QSpinBox()
        self.sp_prop_hs.setRange(200, 3000)
        self.sp_prop_hs.setSingleStep(100)
        self.sp_prop_hs.setValue(850)
        self.sp_prop_hw = QSpinBox()
        self.sp_prop_hw.setRange(100, 1500)
        self.sp_prop_hw.setSingleStep(50)
        self.sp_prop_hw.setValue(300)
        self.sp_prop_hc = QSpinBox()
        self.sp_prop_hc.setRange(100, 2500)
        self.sp_prop_hc.setSingleStep(50)
        self.sp_prop_hc.setValue(750)
        self.sp_prop_bend = QDoubleSpinBox()
        self.sp_prop_bend.setRange(-4.0, 4.0)
        self.sp_prop_bend.setSingleStep(0.15)
        self.sp_prop_bend.setDecimals(2)
        self.sp_prop_bend.setValue(0.60)
        self.sp_prop_bend.setSuffix(" 键")
        g_ar.addWidget(QLabel("头长"), 0, 0)
        g_ar.addWidget(self.sp_prop_hs, 0, 1)
        g_ar.addWidget(QLabel("头宽"), 0, 2)
        g_ar.addWidget(self.sp_prop_hw, 0, 3)
        g_ar.addWidget(QLabel("燕尾"), 1, 0)
        g_ar.addWidget(self.sp_prop_hc, 1, 1)
        g_ar.addWidget(QLabel("弧度"), 1, 2)
        g_ar.addWidget(self.sp_prop_bend, 1, 3)
        btn_ar_ok = QPushButton("应用箭头")
        btn_ar_ok.setObjectName("topOutline")
        btn_ar_ok.clicked.connect(self._act_props_apply_arrow)
        self.btn_prop_flip_bend = QPushButton("翻转弯向")
        self.btn_prop_flip_bend.setObjectName("topOutline")
        self.btn_prop_flip_bend.clicked.connect(self._act_props_flip_bend)
        g_ar.addWidget(btn_ar_ok, 2, 0, 1, 2)
        g_ar.addWidget(self.btn_prop_flip_bend, 2, 2, 1, 2)
        al_ar.addLayout(g_ar)
        pl.addWidget(self._props_arrow_box)

        # Section D: Eyedropper, Explode compound motif, & float toggle
        pl.addWidget(_sec_hdr("进阶操作"))
        g_ad = QGridLayout()
        g_ad.setSpacing(5)
        self.btn_prop_eye = QPushButton("吸取样式")
        self.btn_prop_eye.setObjectName("topOutline")
        self.btn_prop_eye.setToolTip("记住当前元素的颜色、线宽与字号，选好其他元素后再点一次即可套用")
        self.btn_prop_eye.clicked.connect(self._act_props_eyedropper)
        self.btn_prop_explode = QPushButton("拆散组合")
        self.btn_prop_explode.setObjectName("topOutline")
        self.btn_prop_explode.setToolTip("把组合图元（如小药丸、烧瓶、电池）拆成独立部件，逐个改色或移动")
        self.btn_prop_explode.clicked.connect(self._act_props_explode)
        btn_flt_p = QPushButton("浮出 / 停靠")
        btn_flt_p.setObjectName("topGhost")
        btn_flt_p.clicked.connect(lambda: self.element_props_dock.setFloating(not self.element_props_dock.isFloating()))
        g_ad.addWidget(self.btn_prop_eye, 0, 0)
        g_ad.addWidget(self.btn_prop_explode, 0, 1)
        g_ad.addWidget(btn_flt_p, 1, 0, 1, 2)
        pl.addLayout(g_ad)
        pl.addStretch(1)

        p_scroll.setWidget(pw)
        self.element_props_dock.setWidget(p_scroll)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, self.element_props_dock)
        self._dock_map["element_props_dock"] = self.element_props_dock

        # Wire visibility sync back to View menu & layout persistence
        for pid, dk in self._dock_map.items():
            dk.visibilityChanged.connect(lambda vis, p_id=pid: self._on_dock_visibility_changed(p_id, vis))
            dk.topLevelChanged.connect(lambda flt, p_id=pid: self._on_dock_floating_changed(p_id, flt))

        lay = load_workspace_layout(self.state.home)
        lp = get_workspace_layout_path(self.state.home)
        if lp.is_file():
            self._layout_mtime_ns = lp.stat().st_mtime_ns
        self._apply_workspace_layout(lay)

    def _apply_workspace_layout(self, lay: Dict[str, Any]) -> None:
        from .ui_workbench import WORKBENCH_TOOLS

        self._syncing_docks = True
        try:
            # Rebuild custom tools buttons
            while self._custom_tools_grid.count():
                item_w = self._custom_tools_grid.takeAt(0)
                if item_w.widget() is not None:
                    item_w.widget().deleteLater()
            tool_map = {t["id"]: t for t in WORKBENCH_TOOLS}
            pinned = [tid for tid in (lay.get("pinned_tools") or []) if tid in tool_map]
            if not pinned:
                empty_lbl = QLabel("还没放常用工具，点下方「添加 / 删减工具」或让 AI 帮你加上")
                empty_lbl.setWordWrap(True)
                empty_lbl.setStyleSheet("color:#94a3b8; font-size:11.5px; padding:6px 2px;")
                self._custom_tools_grid.addWidget(empty_lbl, 0, 0, 1, 2)
            else:
                for i, tid in enumerate(pinned):
                    t = tool_map[tid]
                    b = QPushButton(t["label"])
                    b.setObjectName("topOutline")
                    b.setToolTip(t["tip"])
                    b.clicked.connect(lambda _=False, t_id=tid, act_nm=t["action"]: self._run_custom_tool(t_id, act_nm))
                    self._custom_tools_grid.addWidget(b, i // 2, i % 2)

            panels = lay.get("panels") or {}
            for pid, dk in self._dock_map.items():
                ps = panels.get(pid) or {}
                vis = bool(ps.get("visible", False))
                flt = bool(ps.get("floating", False))
                dk.setFloating(flt)
                dk.setVisible(vis)
                act_m = self._dock_menu_actions.get(pid)
                if act_m is not None:
                    act_m.blockSignals(True)
                    act_m.setChecked(vis)
                    act_m.blockSignals(False)
        finally:
            self._syncing_docks = False

    def _check_layout_hot_reload(self) -> None:
        from .ui_workbench import get_workspace_layout_path, load_workspace_layout

        lp = get_workspace_layout_path(self.state.home)
        if not lp.is_file():
            return
        try:
            mt = lp.stat().st_mtime_ns
        except Exception:
            return
        if mt != getattr(self, "_layout_mtime_ns", 0):
            self._layout_mtime_ns = mt
            lay = load_workspace_layout(self.state.home)
            self._apply_workspace_layout(lay)
            if lay.get("last_modified_by") == "ai":
                self._on_status("AI 已为你更新「常用工具 / 浮窗」布局")

    def _toggle_floating_dock(self, panel_id: str, visible: bool) -> None:
        from .ui_workbench import get_workspace_layout_path, load_workspace_layout, save_workspace_layout

        dk = self._dock_map.get(panel_id)
        if dk is None:
            return
        self._syncing_docks = True
        try:
            dk.setVisible(bool(visible))
            if visible:
                dk.raise_()
            act_m = self._dock_menu_actions.get(panel_id)
            if act_m is not None:
                act_m.blockSignals(True)
                act_m.setChecked(bool(visible))
                act_m.blockSignals(False)
            lay = load_workspace_layout(self.state.home)
            lay["panels"].setdefault(panel_id, {})["visible"] = bool(visible)
            save_workspace_layout(lay, actor="user", home=self.state.home)
            lp = get_workspace_layout_path(self.state.home)
            if lp.is_file():
                self._layout_mtime_ns = lp.stat().st_mtime_ns
        finally:
            self._syncing_docks = False
        if visible and panel_id == "analysis_dock":
            items = self.canvas_view.snap.get("items") or []
            mols = [i for i in items if i["name"] in self.canvas_view.selected_names and i["type"] == "mol"]
            self._update_analysis_dock(mols)
        elif visible and panel_id == "element_props_dock":
            items = self.canvas_view.snap.get("items") or []
            sel_items = [i for i in items if i["name"] in self.canvas_view.selected_names]
            self._update_element_props_dock(sel_items)

    def _on_dock_visibility_changed(self, panel_id: str, visible: bool) -> None:
        if getattr(self, "_syncing_docks", False):
            return
        act_m = self._dock_menu_actions.get(panel_id)
        if act_m is not None:
            try:
                act_m.blockSignals(True)
                act_m.setChecked(bool(visible))
                act_m.blockSignals(False)
            except RuntimeError:
                pass

    def _on_dock_floating_changed(self, panel_id: str, floating: bool) -> None:
        if getattr(self, "_syncing_docks", False):
            return
        from .ui_workbench import get_workspace_layout_path, load_workspace_layout, save_workspace_layout

        try:
            lay = load_workspace_layout(self.state.home)
            lay["panels"].setdefault(panel_id, {})["floating"] = bool(floating)
            save_workspace_layout(lay, actor="user", home=self.state.home)
            lp = get_workspace_layout_path(self.state.home)
            if lp.is_file():
                self._layout_mtime_ns = lp.stat().st_mtime_ns
        except Exception:
            pass

    def _run_custom_tool(self, tool_id: str, action_name: str) -> None:
        from .ui_workbench import get_workspace_layout_path, manage_ui_layout

        try:
            manage_ui_layout("record_use", tool=tool_id, actor="user", home=self.state.home)
            lp = get_workspace_layout_path(self.state.home)
            if lp.is_file():
                self._layout_mtime_ns = lp.stat().st_mtime_ns
        except Exception:
            pass
        fn = getattr(self, action_name, None)
        if callable(fn):
            fn()

    def _act_customize_toolbar_dialog(self) -> None:
        from .ui_workbench import WORKBENCH_TOOLS, get_workspace_layout_path, load_workspace_layout, save_workspace_layout

        lay = load_workspace_layout(self.state.home)
        cur_pins = set(lay.get("pinned_tools") or [])

        dlg = QDialog(self)
        dlg.setWindowTitle("自定义常用工具")
        dlg.resize(520, 480)
        vl = QVBoxLayout(dlg)
        tip = QLabel("勾选你顺手想放在主界面的功能；AI 也可以随时按你的需求帮你增减这里的按钮。")
        tip.setWordWrap(True)
        tip.setStyleSheet("color:#475569; font-size:12px;")
        vl.addWidget(tip)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        inner = QWidget()
        il = QVBoxLayout(inner)
        il.setSpacing(8)
        checks: Dict[str, QCheckBox] = {}
        by_cat: Dict[str, List[Dict[str, str]]] = {}
        for t in WORKBENCH_TOOLS:
            by_cat.setdefault(t["category"], []).append(t)
        for cat, tlist in by_cat.items():
            hdr = QLabel(cat)
            hdr.setStyleSheet("font-weight:700; color:#1e3a8a; font-size:12.5px; margin-top:4px;")
            il.addWidget(hdr)
            g = QGridLayout()
            for idx_t, t in enumerate(tlist):
                cb = QCheckBox(t["label"])
                cb.setChecked(t["id"] in cur_pins)
                cb.setToolTip(t["tip"])
                g.addWidget(cb, idx_t // 2, idx_t % 2)
                checks[t["id"]] = cb
            il.addLayout(g)
        il.addStretch(1)
        scroll.setWidget(inner)
        vl.addWidget(scroll, 1)

        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.button(QDialogButtonBox.StandardButton.Ok).setText("保存并应用")
        btns.button(QDialogButtonBox.StandardButton.Cancel).setText("取消")
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        vl.addWidget(btns)

        if dlg.exec() == QDialog.DialogCode.Accepted:
            lay["pinned_tools"] = [tid for tid, cb in checks.items() if cb.isChecked()]
            lay["panels"]["custom_tools_dock"]["visible"] = True
            saved = save_workspace_layout(lay, actor="user", home=self.state.home)
            lp = get_workspace_layout_path(self.state.home)
            if lp.is_file():
                self._layout_mtime_ns = lp.stat().st_mtime_ns
            self._apply_workspace_layout(saved)
            self._on_status(f"已更新「常用工具」浮窗（共 {len(saved['pinned_tools'])} 项）")

    def _update_analysis_dock(self, mols: List[Dict[str, Any]]) -> None:
        if not hasattr(self, "_analysis_fields"):
            return
        if len(mols) != 1:
            self.lbl_dock_mol_title.setText(
                f"当前选中 {len(mols)} 个分子（单选 1 个可查看详情）" if len(mols) > 1 else "点击画布上任意分子即可实时查看"
            )
            for lbl in self._analysis_fields.values():
                lbl.setText("—")
            self._last_dock_ea_text = ""
            return
        mname = mols[0]["name"]
        try:
            from .chem_grounding import ground_molecule_facts
            from .workbench.canvas import Canvas as _WbCanvas

            wb = _WbCanvas.load_doc(self.state.doc_path, use_local_prefs=False)
            facts = ground_molecule_facts(wb, mname)
            if facts.get("ok"):
                title_nm = facts.get("iupac_or_common_name") or mname
                self.lbl_dock_mol_title.setText(f"{title_nm}")
                hr = facts.get("hrms") or {}
                self._analysis_fields["formula"].setText(str(facts.get("formula") or "—"))
                self._analysis_fields["exact_mass"].setText(f"{float(facts.get('exact_mass', 0.0)):.4f}")
                self._analysis_fields["mw"].setText(f"{float(facts.get('molecular_weight', 0.0)):.2f}")
                mh_val = hr.get("m_plus_h_mz")
                if mh_val is None:
                    mh_val = hr.get("primary_calcd_mz", 0.0)
                self._analysis_fields["m_h"].setText(f"{float(mh_val):.4f}")
                self._analysis_fields["m_na"].setText(f"{float(hr.get('m_plus_na_mz', 0.0)):.4f}")
                ea_txt = str(facts.get("elemental_analysis_si") or "—")
                self._analysis_fields["ea"].setText(ea_txt)
                self._last_dock_ea_text = ea_txt
                st_list = facts.get("stereocenters") or []
                self._analysis_fields["stereo"].setText(", ".join(st_list) if st_list else "无手性中心")
                return
        except Exception:
            pass
        info = self.state.analyze_molecule(mname)
        if info.get("ok"):
            self.lbl_dock_mol_title.setText(mname)
            self._analysis_fields["formula"].setText(str(info.get("formula") or "—"))
            self._analysis_fields["exact_mass"].setText(f"{float(info.get('exact_mass', 0.0)):.4f}")
            self._analysis_fields["mw"].setText(f"{float(info.get('mw', 0.0)):.2f}")
            self._analysis_fields["m_h"].setText(f"{float(info.get('m_plus_h', 0.0)):.4f}")
            self._analysis_fields["m_na"].setText(f"{float(info.get('m_plus_na', 0.0)):.4f}")
            self._analysis_fields["ea"].setText("—")
            self._analysis_fields["stereo"].setText("—")

    def _act_copy_hrms_from_dock(self) -> None:
        if getattr(self, "_last_analysis_text", ""):
            QApplication.clipboard().setText(self._last_analysis_text)
            self._on_status("已复制分子式与高分辨质谱理论值")

    def _act_copy_ea_from_dock(self) -> None:
        if getattr(self, "_last_dock_ea_text", ""):
            QApplication.clipboard().setText(self._last_dock_ea_text)
            self._on_status("已复制元素分析语句 (Anal. Calcd)")

    def _update_element_props_dock(self, sel_items: List[Dict[str, Any]]) -> None:
        if not hasattr(self, "lbl_props_target"):
            return
        cnt = len(sel_items)
        if cnt == 0:
            self.lbl_props_target.setText("在画布上点选任意元素，即可自由调尺寸、线条、颜色与箭头")
            self._props_arrow_box.setEnabled(False)
            self.btn_prop_explode.setEnabled(False)
            return
        if cnt == 1:
            it0 = sel_items[0]
            self.lbl_props_target.setText(f"已选：{it0['name']}（{it0.get('label', '图形元素')}）")
            pr = it0.get("props") or {}
            if pr.get("line_width") is not None:
                self.sp_prop_lw.setValue(max(0.2, min(10.0, float(pr["line_width"]))))
            is_arrow = it0.get("type") in ("arrow", "curved_arrow")
            self._props_arrow_box.setEnabled(is_arrow)
            if is_arrow:
                if pr.get("head_size") is not None:
                    self.sp_prop_hs.setValue(int(pr["head_size"]))
                if pr.get("head_width") is not None:
                    self.sp_prop_hw.setValue(int(pr["head_width"]))
                if pr.get("head_center_size") is not None:
                    self.sp_prop_hc.setValue(int(pr["head_center_size"]))
                is_curved = it0.get("type") == "curved_arrow"
                self.sp_prop_bend.setEnabled(is_curved)
                self.btn_prop_flip_bend.setEnabled(is_curved)
                if is_curved and pr.get("bend_pt") is not None:
                    bl_cur = max(1.0, float((self.canvas_view.snap or {}).get("bond_length_pt", 25.2)))
                    self.sp_prop_bend.setValue(round(float(pr["bend_pt"]) / bl_cur, 2))
            can_explode = it0.get("type") == "vector_drawing" and int(pr.get("part_count", 0)) >= 2
            self.btn_prop_explode.setEnabled(can_explode)
        else:
            self.lbl_props_target.setText(f"已选：{cnt} 个元素（支持统一缩放、旋转、改色与线宽）")
            has_arrow = any(x.get("type") in ("arrow", "curved_arrow") for x in sel_items)
            self._props_arrow_box.setEnabled(has_arrow)
            self.sp_prop_bend.setEnabled(any(x.get("type") == "curved_arrow" for x in sel_items))
            self.btn_prop_flip_bend.setEnabled(any(x.get("type") == "curved_arrow" for x in sel_items))
            self.btn_prop_explode.setEnabled(False)

    def _run_props_gesture(self, payload: Dict[str, Any], ok_msg: str) -> None:
        try:
            res = self.state.core_gesture(payload)
            if res.get("ok"):
                self.canvas_view.reload_from_state(res.get("snapshot"))
                self._refresh_ui_state()
                self._on_status(ok_msg)
            else:
                QMessageBox.warning(self, "操作提示", str(res.get("error") or "无法执行"))
        except Exception as exc:
            QMessageBox.warning(self, "操作提示", str(exc))

    def _act_props_apply_size(self) -> None:
        names = list(self.canvas_view.selected_names)
        if not names:
            self._on_status("请先在画布上选中至少一个元素")
            return
        sx = self.sp_prop_sx.value() / 100.0
        sy = self.sp_prop_sy.value() / 100.0
        self._run_props_gesture(
            {"op": "transform_item", "targets": names, "scale_x": sx, "scale_y": sy, "anchor": "center"},
            f"已调整尺寸为 宽 {self.sp_prop_sx.value()}% × 高 {self.sp_prop_sy.value()}%",
        )
        self.sp_prop_sx.setValue(100)
        self.sp_prop_sy.setValue(100)

    def _act_props_apply_angle(self) -> None:
        names = list(self.canvas_view.selected_names)
        if not names:
            self._on_status("请先在画布上选中至少一个元素")
            return
        rot = float(self.sp_prop_rot.value())
        skx = float(self.sp_prop_skew.value())
        if abs(rot) < 0.05 and abs(skx) < 0.05:
            return
        self._run_props_gesture(
            {"op": "transform_item", "targets": names, "rotate_deg": rot, "skew_x_deg": skx, "anchor": "center"},
            f"已应用旋转 {rot:+.1f}° / 错切 {skx:+.1f}°",
        )
        self.sp_prop_rot.setValue(0.0)
        self.sp_prop_skew.setValue(0.0)

    def _act_props_apply_style(self) -> None:
        names = list(self.canvas_view.selected_names)
        if not names:
            self._on_status("请先在画布上选中至少一个元素")
            return
        payload: Dict[str, Any] = {
            "op": "style_item",
            "targets": names,
            "line_width": float(self.sp_prop_lw.value()),
            "opacity": round(self.sp_prop_op.value() / 100.0, 2),
        }
        dash_mode = self.cb_prop_dash.currentData()
        if dash_mode == "solid":
            payload["dashed"] = False
            payload["dash_pattern"] = ""
        elif dash_mode == "dashed":
            payload["dashed"] = True
            payload["dash_pattern"] = "4,3"
        elif dash_mode == "dashdot":
            payload["dashed"] = True
            payload["dash_pattern"] = "6,2.5,1.5,2.5"
        self._run_props_gesture(payload, "已更新线宽、线型与透明度")

    def _act_props_pick_color(self, hex_col: str, col_name: str) -> None:
        names = list(self.canvas_view.selected_names)
        if not names:
            self._on_status("请先在画布上选中至少一个元素")
            return
        self._run_props_gesture(
            {"op": "style_item", "targets": names, "color": hex_col},
            f"已将所选元素改色为{col_name}",
        )

    def _act_props_monochrome(self) -> None:
        names = list(self.canvas_view.selected_names) or ["all"]
        self._run_props_gesture(
            {"op": "style_item", "targets": names, "monochrome": True},
            "已切换为高对比度黑白印刷风格",
        )

    def _act_props_palette(self) -> None:
        names = list(self.canvas_view.selected_names) or ["all"]
        self._run_props_gesture(
            {"op": "style_item", "targets": names, "palette": "okabe_ito"},
            "已应用色盲友好配色 (Okabe-Ito)",
        )

    def _act_props_apply_arrow(self) -> None:
        names = list(self.canvas_view.selected_names)
        if not names:
            return
        payload: Dict[str, Any] = {
            "op": "style_item",
            "targets": names,
            "head_size": int(self.sp_prop_hs.value()),
            "head_width": int(self.sp_prop_hw.value()),
            "head_center_size": int(self.sp_prop_hc.value()),
        }
        if self.sp_prop_bend.isEnabled():
            payload["bend_bl"] = float(self.sp_prop_bend.value())
        self._run_props_gesture(payload, "已更新箭头形状与弧度")

    def _act_props_flip_bend(self) -> None:
        names = list(self.canvas_view.selected_names)
        if not names:
            return
        self._run_props_gesture(
            {"op": "style_item", "targets": names, "flip_bend": True},
            "已翻转弯箭头弧线方向",
        )

    def _act_props_eyedropper(self) -> None:
        names = list(self.canvas_view.selected_names)
        if not names:
            self._on_status("请先选中一个元素来吸取或套用样式")
            return
        if not self._eyedropper_src_name or self._eyedropper_src_name == names[0]:
            self._eyedropper_src_name = names[0]
            self.btn_prop_eye.setText(f"套用自 {names[0][:6]}")
            self._on_status(f"已吸取「{names[0]}」的样式，点选其他元素后再按此按钮即可套用")
        else:
            src = self._eyedropper_src_name
            self._eyedropper_src_name = None
            self.btn_prop_eye.setText("吸取样式")
            self._run_props_gesture(
                {"op": "copy_style", "source": src, "targets": names},
                f"已把「{src}」的样式套用到所选元素",
            )

    def _act_props_explode(self) -> None:
        names = list(self.canvas_view.selected_names)
        if len(names) != 1:
            return
        items = self.canvas_view.snap.get("items") or []
        it0 = next((i for i in items if i["name"] == names[0]), None)
        if not it0 or it0.get("type") != "vector_drawing":
            self._on_status("仅支持拆散组合示意图元（如小药丸、烧瓶、电池、膜等）")
            return
        try:
            res = self.state.core_gesture({"op": "explode_item", "target": names[0]})
        except Exception as exc:
            QMessageBox.warning(self, "拆散失败", str(exc))
            return
        if res.get("ok"):
            inner = res.get("result") if isinstance(res.get("result"), dict) else {}
            parts = res.get("created_items") or inner.get("created_items") or res.get("parts") or []
            self.canvas_view.selected_names = [parts[0]] if parts else []
            self.canvas_view.reload_from_state(res.get("snapshot"))
            self._refresh_ui_state()
            self._on_status(f"已拆散为 {len(parts)} 个可独立编辑的矢量部件")
        else:
            QMessageBox.warning(self, "拆散失败", str(res.get("error") or "当前元素不支持拆散"))

    def _handle_dropped_file(self, fp: str) -> None:
        """Auto-recognize dropped .cif/.pdb/.csv/.csmith-pack files right onto the live canvas."""
        p = Path(fp)
        suf = p.suffix.lower()
        try:
            from .core_dispatch import dispatch_core_gesture

            if suf == ".csmith-pack":
                res = dispatch_core_gesture(
                    {"op": "import_team_pack", "pack_path": str(p)},
                    doc_path=self.state.doc_path,
                    home=self.state.home,
                )
                self._check_layout_hot_reload()
                m = res.get("merged") or {}
                self._on_status(
                    f"已导入课题组配置包「{res.get('pack_name', p.stem)}」："
                    f"缩写 +{m.get('nicknames_added', 0)}、素材 +{m.get('vault_files_copied', 0)}、工具 +{m.get('tools_pinned', 0)}"
                )
                return
            if suf == ".cif":
                dispatch_core_gesture(
                    {"op": "import_cif", "path": str(p), "style": "ortep"},
                    doc_path=self.state.doc_path,
                    home=self.state.home,
                )
                self.canvas_view.reload_from_state(fit=True)
                self._refresh_ui_state()
                self._on_status(f"已自动识别并导入单晶结构：{p.name}")
                return
            if suf in (".pdb", ".ent"):
                dispatch_core_gesture(
                    {"op": "import_pdb", "path": str(p), "style": "ball_stick"},
                    doc_path=self.state.doc_path,
                    home=self.state.home,
                )
                self.canvas_view.reload_from_state(fit=True)
                self._refresh_ui_state()
                self._on_status(f"已自动识别并导入配体结构：{p.name}")
                return
            if suf in (".csv", ".tsv"):
                kind, ok = QInputDialog.getItem(
                    self,
                    "导入数据文件",
                    f"检测到数据文件「{p.name}」，要画成哪种图？",
                    ["紫外 / 红外 / 荧光光谱 (UV-Vis / IR / FL)", "手性液相色谱 (HPLC)"],
                    0,
                    False,
                )
                if not ok:
                    return
                if "HPLC" in kind:
                    dispatch_core_gesture(
                        {"op": "chiral_hplc", "csv_path": str(p), "title": p.stem},
                        doc_path=self.state.doc_path,
                        home=self.state.home,
                    )
                else:
                    dispatch_core_gesture(
                        {"op": "spectrum_plot", "csv_path": str(p), "kind": "uv_vis", "title": p.stem},
                        doc_path=self.state.doc_path,
                        home=self.state.home,
                    )
                self.canvas_view.reload_from_state(fit=True)
                self._refresh_ui_state()
                self._on_status(f"已根据 {p.name} 自动生成谱图")
                return
        except Exception as exc:
            QMessageBox.warning(self, "导入失败", str(exc))

    def closeEvent(self, ev: QtGui.QCloseEvent) -> None:
        if not self._really_quit and self._tray is not None and self._tray.isVisible():
            ev.ignore()
            self.hide()
            if not self._tray_hint_shown:
                self._tray_hint_shown = True
                self._tray.showMessage(
                    "ChemSmith 已驻留托盘",
                    "双击右下角托盘图标或桌面 ChemSmith 图标随时再打开；右键图标可彻底退出。",
                    self._app_icon,
                    3500,
                )
            return
        self._watch_timer.stop()
        self._ipc.stop()
        super().closeEvent(ev)


def _resolve_initial_doc(doc_path: Optional[Union[str, Path]], home: Optional[Union[str, Path]]) -> Path:
    if doc_path:
        return Path(doc_path).expanduser().resolve()
    recent = list_live_docs(home=home, limit=1)
    if recent:
        return Path(recent[0]["doc"]).resolve()
    default_dir = Path.home() / "Documents" / "ChemSmith"
    default_dir.mkdir(parents=True, exist_ok=True)
    return (default_dir / "canvas.csmith.json").resolve()


def run_desktop_app(
    doc_path: Optional[Union[str, Path]] = None,
    *,
    preset: str = "slide",
    home: Optional[Union[str, Path]] = None,
    start_minimized: bool = False,
    force_demo: bool = False,
) -> int:
    """Launch (or wake up existing single-instance) ChemSmith native Qt6 desktop app."""
    if not force_demo:
        if doc_path:
            res = send_ipc_command("switch_doc", {"doc_path": str(Path(doc_path).expanduser().resolve()), "preset": preset}, home=home, timeout=0.35)
            if res and res.get("ok"):
                return 0
        elif not start_minimized:
            res = send_ipc_command("show_window", {}, home=home, timeout=0.35)
            if res and res.get("ok"):
                return 0
        else:
            res = send_ipc_command("ping", {}, home=home, timeout=0.35)
            if res and res.get("ok"):
                return 0

    eff_doc = _resolve_initial_doc(doc_path, home)
    app = QApplication.instance() or QApplication(sys.argv)
    app.setApplicationName("ChemSmith")
    app.setQuitOnLastWindowClosed(False)
    app.setWindowIcon(make_app_icon())
    win = ChemSmithMainWindow(eff_doc, preset=preset, home=home, force_demo=force_demo)
    if start_minimized and win._tray is not None:
        win.hide()
    else:
        win.show()
        win._bring_to_front()
    return int(app.exec())


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="ChemSmith — ChemDraw for AI Agents")
    parser.add_argument("doc_path", nargs="?", default=None)
    parser.add_argument("--preset", default="slide")
    parser.add_argument("--home", default=None)
    parser.add_argument("--minimized", action="store_true", help="Start quietly in system tray")
    parser.add_argument("--demo", action="store_true", help="Launch directly into the 10-second 3-step interactive onboarding tour")
    parser.add_argument("--post-install", action="store_true", help="Launched immediately after Windows setup finish to show the 3-step welcome tour")
    args = parser.parse_args(argv)
    return run_desktop_app(
        args.doc_path,
        preset=args.preset,
        home=args.home,
        start_minimized=bool(args.minimized),
        force_demo=bool(args.demo or args.post_install),
    )


if __name__ == "__main__":
    raise SystemExit(main())
