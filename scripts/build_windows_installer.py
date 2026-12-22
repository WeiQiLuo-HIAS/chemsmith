"""ChemSmith Windows Standalone Installer Pipeline (`ChemSmith.exe` + `cs.exe` + Setup Wizard).

Produces a zero-Python-required Windows distribution (MIT open-source):
1. Generates crisp multi-size `chemsmith.ico`.
2. Packages `ChemSmith.exe` (windowed pure Qt6 native desktop studio) AND `cs.exe` (agent CLI)
   into a shared onedir bundle via PyInstaller (`dist_pro/installer_stage/ChemSmith/`), bundling
   Python, RDKit, PySide6_Essentials (zero browser engine), Pillow, and all built-in assets.
3. Generates a ready-to-compile Inno Setup script (`dist_pro/ChemSmith_Setup.iss`) that
   builds `ChemSmith_Setup_v0.9.2_win64.exe` with:
   - One-click Chinese/English Windows setup wizard (no admin rights required, per-user install);
   - Desktop icon + Start Menu shortcut;
   - `.csmith.json` double-click file association;
   - Automatic user `PATH` registration so any local AI agent immediately finds `cs.exe`;
   - Clean uninstaller.
4. Also emits a portable self-contained zip (`ChemSmith_v0.9.2_win64_portable.zip`) with an
   included `一键安装桌面图标与AI通道.bat` fallback whenever Inno Setup (`ISCC.exe`) is absent.

Usage:
    python scripts/build_windows_installer.py --dry-run [--json]
    python scripts/build_windows_installer.py --build [--out-dir dist_pro]
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional

REPO_ROOT = Path(__file__).resolve().parent.parent
APP_VERSION = "0.9.2"


def _find_iscc() -> Optional[str]:
    found = shutil.which("ISCC") or shutil.which("iscc")
    if found:
        return found
    for cand in (
        r"C:\Program Files (x86)\Inno Setup 6\ISCC.exe",
        r"C:\Program Files\Inno Setup 6\ISCC.exe",
        str(Path.home() / r"AppData\Local\Programs\Inno Setup 6\ISCC.exe"),
    ):
        if Path(cand).is_file():
            return cand
    return None


def audit_installer_env() -> Dict[str, Any]:
    tools: Dict[str, Any] = {}
    for mod in ("PyInstaller", "PySide6", "rdkit", "PIL"):
        try:
            m = __import__(mod)
            tools[mod.lower()] = {"available": True, "version": getattr(m, "__version__", "ok")}
        except Exception as exc:
            tools[mod.lower()] = {"available": False, "error": str(exc)}
    iscc = _find_iscc()
    tools["inno_setup"] = {
        "available": bool(iscc),
        "path": iscc or "Optional: install Inno Setup 6 to compile Setup.exe (portable zip + one-click installer still built automatically)",
    }
    can_build_exe = all(tools[k]["available"] for k in ("pyinstaller", "pyside6", "rdkit", "pil"))
    return {
        "ok": True,
        "app_version": APP_VERSION,
        "can_build_standalone_exe": can_build_exe,
        "can_build_setup_wizard_exe": can_build_exe and bool(iscc),
        "repo_root": str(REPO_ROOT),
        "toolchain": tools,
    }


_CHINESE_SIMPLIFIED_ISL = r"""; ChemSmith Simplified Chinese Installer Language Pack (UTF-8)
[LangOptions]
LanguageName=简体中文
LanguageID=$0804
LanguageCodePage=936
DialogFontName=Microsoft YaHei UI
DialogFontSize=9
WelcomeFontName=Microsoft YaHei UI
WelcomeFontSize=13

[Messages]
SetupAppTitle=安装向导
SetupWindowTitle=安装 - %1
UninstallAppTitle=卸载
UninstallAppFullTitle=卸载 %1

InformationTitle=提示
ConfirmTitle=确认
ErrorTitle=错误

SetupLdrStartupMessage=即将安装 %1，是否继续？
SetupAlreadyRunning=安装程序已在运行中。
SetupAppRunningError=检测到 %1 正在运行，请先关闭它，然后点击“确定”继续，或点击“取消”退出。
UninstallAppRunningError=检测到 %1 正在运行，请先关闭它，然后点击“确定”继续，或点击“取消”退出。

PrivilegesRequiredOverrideTitle=选择安装模式
PrivilegesRequiredOverrideInstruction=请选择安装方式
PrivilegesRequiredOverrideText1=%1 可以为本机所有用户安装（需要管理员权限），或仅为你当前账号安装（无需管理员权限）。
PrivilegesRequiredOverrideText2=%1 可以仅为你当前账号安装（无需管理员权限），或为本机所有用户安装（需要管理员权限）。
PrivilegesRequiredOverrideAllUsers=为所有用户安装(&A)
PrivilegesRequiredOverrideAllUsersRecommended=为所有用户安装(&A)（推荐）
PrivilegesRequiredOverrideCurrentUser=仅为我安装(&M)
PrivilegesRequiredOverrideCurrentUserRecommended=仅为我安装(&M)（推荐，免管理员弹窗）

ExitSetupTitle=退出安装
ExitSetupMessage=安装尚未完成。如果现在退出，软件将不会被安装。%n%n你随时可以重新运行安装程序。确定要退出吗？

ButtonBack=< 上一步(&B)
ButtonNext=下一步(&N) >
ButtonInstall=立即安装(&I)
ButtonOK=确定
ButtonCancel=取消
ButtonYes=是(&Y)
ButtonYesToAll=全部为是(&A)
ButtonNo=否(&N)
ButtonNoToAll=全部为否(&O)
ButtonFinish=完成(&F)
ButtonBrowse=浏览(&B)...
ButtonWizardBrowse=浏览(&R)...
ButtonNewFolder=新建文件夹(&M)

SelectLanguageTitle=选择安装语言
SelectLanguageLabel=请选择安装过程中使用的语言：

ClickNext=点击“下一步”继续，或点击“取消”退出安装。
BrowseDialogTitle=选择文件夹
BrowseDialogLabel=请在下方选择一个文件夹，然后点击“确定”。
NewFolderName=新建文件夹

WelcomeLabel1=欢迎安装 [name]
WelcomeLabel2=本向导将在你的电脑上安装 [name/ver]。%n%n这是一个原生化学矢量绘图与 AI 协同工作站，无需配置 Python 环境，安装完成即可使用。

WizardLicense=软件许可与使用协议
LicenseLabel=在继续安装前，请先阅读以下重要条款。
LicenseLabel3=请仔细阅读以下软件许可协议，勾选接受后即可继续安装：
LicenseAccepted=我已阅读并同意此协议(&A)
LicenseNotAccepted=我不同意此协议(&D)

WizardSelectDir=选择安装位置
SelectDirDesc=希望将 [name] 安装到哪个文件夹？
SelectDirLabel3=安装程序将把 [name] 安装到以下文件夹：
SelectDirBrowseLabel=点击“下一步”继续；如需更换磁盘或位置，请点击“浏览”。
DiskSpaceGBLabel=至少需要 [gb] GB 可用磁盘空间。
DiskSpaceMBLabel=至少需要 [mb] MB 可用磁盘空间。
DirExistsTitle=目录已存在
DirExists=文件夹：%n%n%1%n%n已经存在，是否覆盖安装到该目录？（你的个人图纸与 AI 画风记忆会被完好保留）
DirDoesntExistTitle=目录不存在
DirDoesntExist=文件夹：%n%n%1%n%n尚未创建，是否自动新建该文件夹？

WizardSelectTasks=桌面快捷方式
SelectTasksDesc=只需确认是否创建桌面图标（其余 AI 通道与 ChemDraw 兼容均会自动配置）：
SelectTasksLabel2=默认会在桌面放置「ChemSmith」图标；若不需要可取消勾选，直接点击“下一步”即可：

WizardSelectProgramGroup=选择开始菜单文件夹
SelectStartMenuFolderDesc=快捷方式放在开始菜单的哪个位置？
SelectStartMenuFolderLabel3=安装程序将在以下开始菜单文件夹中创建快捷方式：
SelectStartMenuFolderBrowseLabel=点击“下一步”继续，或点击“浏览”选择其他文件夹。
NoProgramGroupCheck2=不创建开始菜单文件夹(&D)

WizardReady=准备就绪
ReadyLabel1=一切准备就绪，即将把 [name] 安装到你的电脑。
ReadyLabel2a=点击“立即安装”开始安装，或点击“上一步”修改选项。
ReadyLabel2b=点击“立即安装”开始安装。
ReadyMemoDir=安装位置：
ReadyMemoGroup=开始菜单文件夹：
ReadyMemoTasks=已选配置项：

WizardPreparing=正在准备安装
PreparingDesc=正在检查运行环境并准备文件...
ApplicationsFound=检测到以下程序正在使用需要更新的文件，建议允许安装程序自动平滑关闭它们：
ApplicationsFound2=检测到以下程序正在使用需要更新的文件，建议允许安装程序自动平滑关闭它们。
CloseApplications=自动关闭相关程序(&A)
DontCloseApplications=不关闭程序(&D)

WizardInstalling=正在安装
InstallingLabel=请稍候，正在将 [name] 安装到你的电脑...

FinishedHeadingLabel=[name] 安装完成
FinishedLabelNoIcons=ChemSmith 已安装完成，并已自动清理旧版残留、向你电脑上的 DSH（MCP 插件）、反重力等 AI 工具完成注册，绝不改变原有的 ChemDraw 打开方式。%n%n重要提示：如果安装时 DSH 正开着，请彻底重启一次 DSH 并新开一条对话，即可在插件列表里看到新版 ChemSmith 并实时联动画图。
FinishedLabel=ChemSmith 已安装完成，并已自动清理旧版残留、向你电脑上的 DSH（MCP 插件）、反重力等 AI 工具完成注册，绝不改变原有的 ChemDraw 打开方式。%n%n重要提示：如果安装时 DSH 正开着，请彻底重启一次 DSH 并新开一条对话，即可在插件列表里看到新版 ChemSmith 并实时联动画图。
ClickFinish=点击“完成”退出安装向导。
RunEntryExec=启动 %1

StatusClosingApplications=正在平滑关闭旧版程序...
StatusCreateDirs=正在创建目录...
StatusExtractFiles=正在释放程序文件...
StatusCreateIcons=正在创建快捷方式...
StatusCreateRegistryEntries=正在写入系统关联与右键菜单...
StatusSavingUninstall=正在写入卸载信息...
StatusRunProgram=正在完成最后配置...
StatusRollback=正在回滚更改...

ConfirmUninstall=确定要从电脑上彻底卸载 %1 吗？%n%n（不会删除你保存在电脑上的任何化学图纸文件）
UninstallStatusLabel=请稍候，正在卸载 %1...
UninstalledAll=%1 已成功从你的电脑卸载干净。
UninstalledMost=%1 卸载完成，少量残留文件可按需手动清理。
WizardUninstalling=卸载进度
StatusUninstalling=正在卸载 %1...

[CustomMessages]
NameAndVersion=%1 %2
"""


_LICENSE_PRO_ZH = """ChemSmith 免费开源许可与科研使用说明（MIT License）

请在使用前简要阅读以下条款，勾选“我已阅读并同意此协议”即可继续安装：

一、免费开源授权（MIT 协议）
1. ChemSmith 是完全免费开源的 AI 化学绘图工作站软件，源代码基于 MIT 协议公开发布，任何个人、高校师生及课题组均可免费下载、安装、使用、学习和自由分享。
2. 欢迎在论文致谢、组会分享或社区交流中注明项目出处，但不作强制要求。

二、科研数据自核与免责说明
1. 本软件内置的化学结构生成、模板规整、分子量与高分辨质谱（HRMS）理论值计算及与外部 AI 助手的协同绘图功能，均作为科研辅助工具提供。
2. 所有用于学术论文发表、专利申报、实验投料称量及生产决策的化学结构、立体构型与数值结果，最终必须由具备专业知识的科研人员自行复核确认；本软件按“现状（AS IS）”提供，不对未核验造成的论文勘误或实验误差承担连带责任。

三、数据隐私与本地离线运行
1. 本软件全部核心绘图、格式转换与计算均在你自己电脑本地离线完成，您的化学图纸、红笔圈改批注及个人画风记忆仅保存在本机目录，软件本身不会上传您的科研结构与未发表数据。
2. 当您连接本机或云端第三方 AI 助手（如 DSH、Cursor、Claude、Antigravity 等）时，聊天交互遵循您所选用 AI 服务自身的隐私政策。

四、格式兼容与不抢占默认设置
本软件独立实现 .cdx / .cdxml 文件读写与剪贴板互操作，不会抢占您电脑上原有的 ChemDraw 默认打开方式。卸载时会自动移除写入各 AI 助手的 ChemSmith 插件条目，绝不删除您保存在电脑上的任何化学图纸。
"""


def _generate_wizard_bitmaps(out_dir: Path, icon_path: Path) -> tuple[Path, Path]:
    """Generate crisp 24-bit RGB BMP brand artwork for Inno Setup modern wizard sidebar & corner."""
    import math
    from PIL import Image, ImageDraw, ImageFont

    # 1. Left welcome sidebar image: 164 x 314 (24-bit RGB BMP required by Inno Setup)
    sw, sh = 164, 314
    side = Image.new("RGB", (sw, sh), (18, 42, 92))
    dr = ImageDraw.Draw(side)
    for y in range(sh):
        t = y / float(max(1, sh - 1))
        r = int(round(15 + (30 - 15) * t))
        g = int(round(36 + (64 - 36) * t))
        b = int(round(88 + (150 - 88) * t))
        dr.line([(0, y), (sw - 1, y)], fill=(r, g, b))

    # Subtle decorative hexagon lattice in background
    for cx, cy, rad in ((135, 62, 42), (30, 178, 52), (128, 255, 48)):
        pts = [
            (cx + rad * math.cos(math.radians(60 * k - 30)), cy + rad * math.sin(math.radians(60 * k - 30)))
            for k in range(6)
        ]
        dr.polygon(pts, outline=(52, 94, 184))

    # Crisp centered benzene-ring emblem
    ecx, ecy, er = 82, 114, 34
    hex_pts = [
        (ecx + er * math.cos(math.radians(60 * k - 90)), ecy + er * math.sin(math.radians(60 * k - 90)))
        for k in range(6)
    ]
    dr.line(hex_pts + [hex_pts[0]], fill=(255, 255, 255), width=3)
    dr.ellipse([ecx - 15, ecy - 15, ecx + 15, ecy + 15], outline=(255, 255, 255), width=2)
    dr.ellipse([ecx + 18, ecy - 30, ecx + 30, ecy - 18], fill=(251, 191, 36))

    # Brand typography
    def _font(sz: int, bold: bool = False):
        cands = (
            ["msyhbd.ttc", "segoeuib.ttf", "arialbd.ttf"]
            if bold
            else ["msyh.ttc", "segoeui.ttf", "arial.ttf"]
        )
        win_fonts = Path(os.environ.get("WINDIR", r"C:\Windows")) / "Fonts"
        for fn in cands:
            fp = win_fonts / fn
            if fp.is_file():
                try:
                    return ImageFont.truetype(str(fp), sz)
                except Exception:
                    pass
        return ImageFont.load_default()

    f_title = _font(17, bold=True)
    f_sub = _font(11, bold=False)
    f_ver = _font(10, bold=False)
    dr.text((sw // 2, 174), "ChemSmith", fill=(255, 255, 255), font=f_title, anchor="mm")
    dr.text((sw // 2, 198), "给 AI 用的 ChemDraw", fill=(191, 219, 254), font=f_sub, anchor="mm")
    dr.line([(44, 220), (120, 220)], fill=(96, 165, 250), width=1)
    dr.text((sw // 2, 238), "免费开源 · 本地离线", fill=(219, 234, 254), font=f_ver, anchor="mm")
    dr.text((sw // 2, 256), "原生兼容 ChemDraw", fill=(219, 234, 254), font=f_ver, anchor="mm")
    dr.text((sw // 2, 294), f"v{APP_VERSION}", fill=(147, 197, 253), font=f_ver, anchor="mm")

    side_path = out_dir / "wizard_sidebar.bmp"
    side.save(str(side_path), format="BMP")

    # 2. Top-right small icon banner: 55 x 58 (24-bit RGB BMP)
    small = Image.new("RGB", (55, 58), (255, 255, 255))
    try:
        with Image.open(icon_path) as ico_im:
            ico_rgba = ico_im.convert("RGBA").resize((42, 42), Image.Resampling.LANCZOS)
            small.paste(ico_rgba, (6, 8), ico_rgba)
    except Exception:
        pass
    small_path = out_dir / "wizard_small.bmp"
    small.save(str(small_path), format="BMP")
    return side_path, small_path


def _render_inno_setup_iss(
    bundle_dir: Path,
    icon_path: Path,
    out_dir: Path,
    *,
    zh_isl_path: Path,
    license_path: Path,
    sidebar_bmp: Path,
    small_bmp: Path,
) -> str:
    return rf'''; ChemSmith Windows Open-Source Installer Script (Inno Setup 6)
#define MyAppName "ChemSmith"
#define MyAppVersion "{APP_VERSION}"
#define MyAppPublisher "ChemSmith"
#define MyAppExeName "ChemSmith.exe"

[Setup]
AppId={{{{7B4F2C81-9E12-4A31-8C44-CHEMSMITHPRO070}}}}
AppName={{#MyAppName}}
AppVersion={{#MyAppVersion}}
AppVerName={{#MyAppName}} v{{#MyAppVersion}}
AppPublisher={{#MyAppPublisher}}
VersionInfoVersion={APP_VERSION}.0
VersionInfoProductName={{#MyAppName}}
VersionInfoCompany={{#MyAppPublisher}}
VersionInfoDescription=ChemSmith 给 AI 用的 ChemDraw（免费开源化学矢量协同工作站）
VersionInfoCopyright=Copyright (C) 2026 ChemSmith (MIT License)
DefaultDirName={{autopf}}\ChemSmith
DefaultGroupName={{#MyAppName}}
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
OutputDir={out_dir}
OutputBaseFilename=ChemSmith_Setup_v{APP_VERSION}_win64
SetupIconFile={icon_path}
UninstallDisplayIcon={{app}}\{{#MyAppExeName}}
UninstallDisplayName={{#MyAppName}} v{{#MyAppVersion}}
LicenseFile={license_path}
WizardImageFile={sidebar_bmp}
WizardSmallImageFile={small_bmp}
WizardImageStretch=no
Compression=lzma2/ultra64
LZMAUseSeparateProcess=yes
SolidCompression=yes
WizardStyle=modern
ShowLanguageDialog=no
DisableDirPage=auto
DisableReadyPage=no
CloseApplications=yes
CloseApplicationsFilter=*.exe
RestartApplications=no
ChangesAssociations=yes
ChangesEnvironment=yes

[Languages]
Name: "chinesesimplified"; MessagesFile: "{zh_isl_path}"
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
Name: "desktopicon"; Description: "在桌面创建「ChemSmith」快捷方式（推荐，点一下即可打开）"; GroupDescription: "桌面图标（其余 AI 自动接通、不改动 ChemDraw 默认打开方式均已内置，无需手动勾选）："

[Files]
Source: "{bundle_dir}\*"; DestDir: "{{app}}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{{group}}\{{#MyAppName}}"; Filename: "{{app}}\{{#MyAppExeName}}"; IconFilename: "{{app}}\chemsmith.ico"
Name: "{{group}}\卸载 {{#MyAppName}}"; Filename: "{{uninstallexe}}"
Name: "{{autodesktop}}\ChemSmith"; Filename: "{{app}}\{{#MyAppExeName}}"; IconFilename: "{{app}}\chemsmith.ico"; Tasks: desktopicon

[Registry]
; Always register .csmith.json project files (never touches ChemDraw .cdx/.cdxml defaults!)
Root: HKCU; Subkey: "Software\Classes\.csmith.json"; ValueType: string; ValueName: ""; ValueData: "ChemSmith.Document"; Flags: uninsdeletevalue
Root: HKCU; Subkey: "Software\Classes\ChemSmith.Document"; ValueType: string; ValueName: ""; ValueData: "ChemSmith 化学工程图纸"; Flags: uninsdeletekey
Root: HKCU; Subkey: "Software\Classes\ChemSmith.Document\DefaultIcon"; ValueType: string; ValueName: ""; ValueData: "{{app}}\chemsmith.ico,0"
Root: HKCU; Subkey: "Software\Classes\ChemSmith.Document\shell\open\command"; ValueType: string; ValueName: ""; ValueData: """{{app}}\{{#MyAppExeName}}"" ""%1"""

; Always add polite right-click "用 ChemSmith 打开" for .cdx and .cdxml (never hijacks ChemDraw default double-click!)
Root: HKCU; Subkey: "Software\Classes\SystemFileAssociations\.cdx\shell\OpenWithChemSmith"; ValueType: string; ValueName: ""; ValueData: "用 ChemSmith 打开"; Flags: uninsdeletekey
Root: HKCU; Subkey: "Software\Classes\SystemFileAssociations\.cdx\shell\OpenWithChemSmith"; ValueType: string; ValueName: "Icon"; ValueData: "{{app}}\chemsmith.ico,0"
Root: HKCU; Subkey: "Software\Classes\SystemFileAssociations\.cdx\shell\OpenWithChemSmith\command"; ValueType: string; ValueName: ""; ValueData: """{{app}}\{{#MyAppExeName}}"" ""%1"""

Root: HKCU; Subkey: "Software\Classes\SystemFileAssociations\.cdxml\shell\OpenWithChemSmith"; ValueType: string; ValueName: ""; ValueData: "用 ChemSmith 打开"; Flags: uninsdeletekey
Root: HKCU; Subkey: "Software\Classes\SystemFileAssociations\.cdxml\shell\OpenWithChemSmith"; ValueType: string; ValueName: "Icon"; ValueData: "{{app}}\chemsmith.ico,0"
Root: HKCU; Subkey: "Software\Classes\SystemFileAssociations\.cdxml\shell\OpenWithChemSmith\command"; ValueType: string; ValueName: ""; ValueData: """{{app}}\{{#MyAppExeName}}"" ""%1"""

; (No Windows logon autostart entry added by default; user opens ChemSmith cleanly when needed)

[Code]
const
  EnvKey = 'Environment';

procedure CloseRunningChemSmith();
var
  ResultCode: Integer;
begin
  // Politely terminate any tray-resident ChemSmith.exe before overwrite upgrade or uninstall
  Exec(ExpandConstant('{{sys}}\taskkill.exe'), '/IM ChemSmith.exe /T', '', SW_HIDE, ewWaitUntilTerminated, ResultCode);
  Sleep(350);
  Exec(ExpandConstant('{{sys}}\taskkill.exe'), '/F /IM ChemSmith.exe /T', '', SW_HIDE, ewWaitUntilTerminated, ResultCode);
  Sleep(250);
end;

function PrepareToInstall(var NeedsRestart: Boolean): String;
begin
  CloseRunningChemSmith();
  Result := '';
end;

function InitializeUninstall(): Boolean;
var
  ResultCode: Integer;
  CsPath: string;
begin
  CloseRunningChemSmith();
  CsPath := ExpandConstant('{{app}}\cs.exe');
  if FileExists(CsPath) then
    Exec(CsPath, 'integrate --uninstall', ExpandConstant('{{app}}'), SW_HIDE, ewWaitUntilTerminated, ResultCode);
  Result := True;
end;

procedure AddToUserPath(Dir: string);
var
  OldPath: string;
begin
  if not RegQueryStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', OldPath) then
    OldPath := '';
  if Pos(';' + Uppercase(Dir) + ';', ';' + Uppercase(OldPath) + ';') = 0 then
  begin
    if (Length(OldPath) > 0) and (OldPath[Length(OldPath)] <> ';') then
      OldPath := OldPath + ';';
    RegWriteExpandStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', OldPath + Dir);
  end;
end;

procedure RemoveFromUserPath(Dir: string);
var
  OldPath, UpperOld, UpperDir, NewPath: string;
  P: Integer;
begin
  if not RegQueryStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', OldPath) then
    Exit;
  UpperOld := ';' + Uppercase(OldPath) + ';';
  UpperDir := ';' + Uppercase(Dir) + ';';
  P := Pos(UpperDir, UpperOld);
  if P > 0 then
  begin
    NewPath := Copy(OldPath, 1, P - 1) + Copy(OldPath, P + Length(Dir) + 1, Length(OldPath));
    while (Length(NewPath) > 0) and (NewPath[1] = ';') do
      Delete(NewPath, 1, 1);
    while (Length(NewPath) > 0) and (NewPath[Length(NewPath)] = ';') do
      Delete(NewPath, Length(NewPath), 1);
    StringChangeEx(NewPath, ';;', ';', True);
    RegWriteExpandStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', NewPath);
  end;
end;

procedure DeployAntigravityThinShell(AppDir: string);
var
  CfgDir, DstDir, SrcDir, CsExeEsc, McpJson: string;
begin
  CfgDir := ExpandConstant('{{%USERPROFILE}}\.gemini\config');
  SrcDir := AppDir + '\shells\antigravity';
  if (not DirExists(CfgDir)) or (not DirExists(SrcDir)) then
    Exit;
  DstDir := CfgDir + '\plugins\chemsmith';
  ForceDirectories(DstDir + '\assets');
  ForceDirectories(DstDir + '\skills\chemsmith');
  FileCopy(SrcDir + '\plugin.json', DstDir + '\plugin.json', False);
  FileCopy(SrcDir + '\README.md', DstDir + '\README.md', False);
  FileCopy(SrcDir + '\assets\logo.svg', DstDir + '\assets\logo.svg', False);
  FileCopy(SrcDir + '\skills\chemsmith\SKILL.md', DstDir + '\skills\chemsmith\SKILL.md', False);
  CsExeEsc := AppDir + '\cs.exe';
  StringChangeEx(CsExeEsc, '\', '\\', True);
  McpJson := '{{' + #13#10 +
             '  "mcpServers": {{' + #13#10 +
             '    "chemsmith": {{' + #13#10 +
             '      "command": "' + CsExeEsc + '",' + #13#10 +
             '      "args": ["mcp"]' + #13#10 +
             '    }}' + #13#10 +
             '  }}' + #13#10 +
             '}}' + #13#10;
  SaveStringToFile(DstDir + '\mcp_config.json', UTF8Encode(McpJson), False);
end;

procedure DeploySkillCardToDir(SkillParentDir, AppDir: string);
var
  DstDir, CsExe, GuiExe, SkillMd: string;
begin
  if not DirExists(SkillParentDir) then
    Exit;
  DstDir := SkillParentDir + '\skills\chemsmith';
  ForceDirectories(DstDir);
  CsExe := AppDir + '\cs.exe';
  GuiExe := AppDir + '\ChemSmith.exe';
  SkillMd := '---' + #13#10 +
             'name: chemsmith' + #13#10 +
             'description: 使用本机已安装的 ChemSmith（给 AI 用的 ChemDraw）绘制、核验、规整和导出可编辑 ChemDraw (.cdx/.cdxml)、高清图片、PPT/Word 图册，并在桌面实时画板中向用户展示与接收红笔圈改。' + #13#10 +
             'whenToUse: 当用户要求画化学分子、反应式、催化循环、机理图、底物表、条件筛选表、立体骨架、论文或PPT化学配图、把已有CDX或PPT里的化学图改成统一画风、或者查看画板红笔圈改意见时立即使用。' + #13#10 +
             '---' + #13#10 + #13#10 +
             '# ChemSmith 本地化学绘图工作站（已自动接通）' + #13#10 + #13#10 +
             '用户电脑已安装 ChemSmith，无需重启软件或配置环境变量，直接用下方绝对路径调用即可：' + #13#10 +
             '- 命令行引擎：`"' + CsExe + '"`' + #13#10 +
             '- 独立桌面画板：`"' + GuiExe + '"`' + #13#10 + #13#10 +
             '## 标准操作步骤（3 步直出）' + #13#10 +
             '1. **首次调用先读速查**：运行 `"' + CsExe + '" guide` 了解全部动作流命令与用户已沉淀的画风习惯。' + #13#10 +
             '2. **直接出图并启动实时画板给用户看**：先运行 `"' + CsExe + '" studio --bg` 打开本地画板，再用 `"' + CsExe + '" do` 绘制分子、反应式、催化循环、筛选表或微调已有 `.csmith.json`（禁止自己手写复杂 XML/坐标脚本绕开引擎）。' + #13#10 +
             '3. **体检与交付**：调用 `"' + CsExe + '" inspect` 检查物理硬伤、锁定区域和用户红笔批注；导出时支持 `.cdx`/`.cdxml`/`.png`/`.svg` 以及可双击进 ChemDraw 编辑的 `.pptx`/`.docx`。' + #13#10;
  SaveStringToFile(DstDir + '\SKILL.md', UTF8Encode(SkillMd), False);
end;

procedure DeployAllDetectedAiHosts(AppDir: string);
var
  ResultCode: Integer;
begin
  // Delegate authoritative MCP + Skill registration (DSH cordis.patch.yml, Antigravity, Claude, Codex)
  // to bundled cs.exe so YAML backups, targetProfile detection, and idempotent updates stay exact.
  if not Exec(AppDir + '\cs.exe', 'integrate --install --app-dir "' + AppDir + '"', AppDir, SW_HIDE, ewWaitUntilTerminated, ResultCode) then
  begin
    DeployAntigravityThinShell(AppDir);
    DeploySkillCardToDir(ExpandConstant('{{%USERPROFILE}}\.dsh'), AppDir);
    DeploySkillCardToDir(ExpandConstant('{{%USERPROFILE}}\.claude'), AppDir);
    DeploySkillCardToDir(ExpandConstant('{{%USERPROFILE}}\.codex'), AppDir);
  end;
end;

procedure CurStepChanged(CurStep: TSetupStep);
var
  AppDir: string;
begin
  if CurStep = ssPostInstall then
  begin
    AppDir := ExpandConstant('{{app}}');
    AddToUserPath(AppDir);
    DeployAllDetectedAiHosts(AppDir);
  end;
end;

procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
var
  UserCfgDir, AgyPluginDir, DshSkillDir, ClaudeSkillDir, CodexSkillDir, CsExePath: string;
  ResultCode: Integer;
begin
  if CurUninstallStep = usUninstall then
  begin
    CsExePath := ExpandConstant('{{app}}\cs.exe');
    if FileExists(CsExePath) then
      Exec(CsExePath, 'integrate --uninstall', ExpandConstant('{{app}}'), SW_HIDE, ewWaitUntilTerminated, ResultCode);
  end;
  if CurUninstallStep = usPostUninstall then
  begin
    RemoveFromUserPath(ExpandConstant('{{app}}'));
    AgyPluginDir := ExpandConstant('{{%USERPROFILE}}\.gemini\config\plugins\chemsmith');
    if DirExists(AgyPluginDir) then
      DelTree(AgyPluginDir, True, True, True);
    DshSkillDir := ExpandConstant('{{%USERPROFILE}}\.dsh\skills\chemsmith');
    if DirExists(DshSkillDir) then
      DelTree(DshSkillDir, True, True, True);
    ClaudeSkillDir := ExpandConstant('{{%USERPROFILE}}\.claude\skills\chemsmith');
    if DirExists(ClaudeSkillDir) then
      DelTree(ClaudeSkillDir, True, True, True);
    CodexSkillDir := ExpandConstant('{{%USERPROFILE}}\.codex\skills\chemsmith');
    if DirExists(CodexSkillDir) then
      DelTree(CodexSkillDir, True, True, True);
    UserCfgDir := ExpandConstant('{{%USERPROFILE}}\.chemsmith');
    if DirExists(UserCfgDir) then
    begin
      if MsgBox('是否同时清除本机保存的 AI 画风记忆与本地配置？' + #13#10#13#10 +
                '• 选“否”（推荐）：保留画风习惯，方便以后升级或重装。' + #13#10 +
                '• 选“是”：彻底清除配置目录（绝不删除你的化学图纸）。',
                mbConfirmation, MB_YESNO or MB_DEFBUTTON2) = IDYES then
      begin
        DelTree(UserCfgDir, True, True, True);
      end;
    end;
  end;
end;

[Run]
Filename: "{{app}}\{{#MyAppExeName}}"; Parameters: "--post-install"; Description: "立即打开 {{#MyAppName}}（进入 15 秒上手引导与 AI 连接检查）"; Flags: nowait postinstall skipifsilent
'''


_PORTABLE_SETUP_BAT = r"""@echo off
chcp 65001 >nul
setlocal
set "APPDIR=%~dp0"
if "%APPDIR:~-1%"=="\" set "APPDIR=%APPDIR:~0,-1%"
echo ================================================
echo   ChemSmith 一键配置（桌面图标 + 本机 AI 助手接通）
echo ================================================
powershell -NoProfile -ExecutionPolicy Bypass -Command ^
  "$ws = New-Object -ComObject WScript.Shell; " ^
  "$desk = [Environment]::GetFolderPath('Desktop'); " ^
  "$s = $ws.CreateShortcut((Join-Path $desk 'ChemSmith.lnk')); " ^
  "$s.TargetPath = '%APPDIR%\ChemSmith.exe'; " ^
  "$s.WorkingDirectory = '%APPDIR%'; " ^
  "$s.IconLocation = '%APPDIR%\chemsmith.ico,0'; " ^
  "$s.Description = 'ChemSmith — 给 AI 用的 ChemDraw'; " ^
  "$s.Save(); " ^
  "$p = [Environment]::GetEnvironmentVariable('Path', 'User'); " ^
  "if (-not $p) { $p = '' }; " ^
  "if (($p -split ';') -notcontains '%APPDIR%') { [Environment]::SetEnvironmentVariable('Path', ($p.TrimEnd(';') + ';%APPDIR%').TrimStart(';'), 'User') }; " ^
  "Write-Host '已完成：桌面已生成 ChemSmith 图标，并已将 cs.exe 加入用户 PATH。'"
if exist "%APPDIR%\cs.exe" (
  "%APPDIR%\cs.exe" integrate --install --app-dir "%APPDIR%"
)
echo.
echo 提示：如果电脑上正开着 DSH、Cursor 或 Claude，请重启一次并新开对话，即可看到 ChemSmith 插件并实时联动画图。
echo 按任意键立即打开 ChemSmith ...
pause >nul
start "" "%APPDIR%\ChemSmith.exe" --post-install
"""


_PORTABLE_UNINSTALL_BAT = r"""@echo off
chcp 65001 >nul
setlocal
set "APPDIR=%~dp0"
if "%APPDIR:~-1%"=="\" set "APPDIR=%APPDIR:~0,-1%"
echo ================================================
echo   ChemSmith 一键清理卸载（桌面图标 + AI 通道）
echo ================================================
taskkill /IM ChemSmith.exe /T >nul 2>&1
timeout /t 1 /nobreak >nul
if exist "%APPDIR%\cs.exe" (
  "%APPDIR%\cs.exe" integrate --uninstall
)
powershell -NoProfile -ExecutionPolicy Bypass -Command ^
  "$desk = [Environment]::GetFolderPath('Desktop'); " ^
  "$lnk = Join-Path $desk 'ChemSmith.lnk'; " ^
  "if (Test-Path $lnk) { Remove-Item $lnk -Force }; " ^
  "$p = [Environment]::GetEnvironmentVariable('Path', 'User'); " ^
  "if ($p) { $kept = ($p -split ';') | Where-Object { $_ -and ($_.TrimEnd('\') -ine '%APPDIR%') }; [Environment]::SetEnvironmentVariable('Path', ($kept -join ';'), 'User') }; " ^
  "Write-Host '已完成：已移除桌面快捷方式、用户 PATH 以及 DSH/反重力/Claude/Codex 中的 ChemSmith 插件注册（不会删除你的化学图纸）。'"
echo.
echo 如需彻底删除软件文件，关闭本窗口后直接删除当前文件夹即可。
pause >nul
"""


def _prune_unused_bundle_bloat(bundle_dir: Path) -> None:
    """Safely prune unused 3D software renderers, foreign translations, and test/codec bloat for light laptops."""
    internal = bundle_dir / "_internal"
    if not internal.is_dir():
        return

    # 1. Remove heavy unused files/dirs in PySide6 (2D vector QtWidgets never needs software OpenGL or 50+ locales)
    pyside = internal / "PySide6"
    if pyside.is_dir():
        for rel in (
            "opengl32sw.dll",
            "Qt6Network.dll",
            "QtNetwork.pyd",
            "Qt6OpenGL.dll",
            "QtOpenGL.pyd",
            "Qt6Pdf.dll",
            "plugins/platforms/qdirect2d.dll",
            "plugins/platforms/qoffscreen.dll",
            "plugins/platforms/qminimal.dll",
            "plugins/imageformats/qtiff.dll",
            "plugins/imageformats/qicns.dll",
            "plugins/imageformats/qtga.dll",
            "plugins/imageformats/qwbmp.dll",
            "plugins/tls",
            "plugins/networkinformation",
            "plugins/generic",
            "plugins/platforminputcontexts",
        ):
            target = pyside / rel
            if target.is_dir():
                shutil.rmtree(target, ignore_errors=True)
            elif target.is_file():
                target.unlink(missing_ok=True)
        trans_dir = pyside / "translations"
        if trans_dir.is_dir():
            for qm in trans_dir.iterdir():
                if qm.is_file() and "zh_CN" not in qm.name and "en" not in qm.name:
                    qm.unlink(missing_ok=True)

    # 2. Remove unused AVIF / CMS / Tk codecs in Pillow (PNG/JPG/BMP/WEBP remain 100% intact)
    pil_dir = internal / "PIL"
    if pil_dir.is_dir():
        for pat in ("_avif*", "_imagingcms*", "_imagingtk*"):
            for fp in pil_dir.glob(pat):
                fp.unlink(missing_ok=True)

    # 3. Remove unused third-party bloat (cryptography, rdkit Contrib/test data, zstandard, tzdata)
    for rel_dir in (
        "cryptography",
        "zstandard",
        "tzdata",
        "rdkit/Contrib",
        "rdkit/Data/Pains",
        "rdkit/Data/NCI",
    ):
        d = internal / rel_dir
        if d.is_dir():
            shutil.rmtree(d, ignore_errors=True)


def build_installer(out_dir: Path, *, build_zip: bool = True) -> Dict[str, Any]:
    env = audit_installer_env()
    if not env["can_build_standalone_exe"]:
        missing = [k for k in ("pyinstaller", "pyside6", "rdkit", "pil") if not env["toolchain"][k]["available"]]
        raise RuntimeError(
            f"Missing packaging dependencies ({', '.join(missing)}). Install with `pip install pyinstaller`."
        )

    sys.path.insert(0, str(REPO_ROOT / "scripts"))
    from install_desktop_shortcut import generate_chemsmith_ico

    out_dir = out_dir.expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    stage_dir = out_dir / "installer_stage"
    work_dir = out_dir / "pyinstaller_work"
    if stage_dir.exists():
        shutil.rmtree(stage_dir)
    if work_dir.exists():
        shutil.rmtree(work_dir)
    stage_dir.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)

    ico_path = generate_chemsmith_ico(out_dir / "chemsmith.ico")

    # Entry launcher scripts for PyInstaller
    gui_entry = work_dir / "entry_gui.py"
    gui_entry.write_text(
        "from chemsmith.desktop_app import main\nif __name__ == '__main__':\n    raise SystemExit(main())\n",
        encoding="utf-8",
    )
    cli_entry = work_dir / "entry_cli.py"
    cli_entry.write_text(
        "from chemsmith.cli import main\nif __name__ == '__main__':\n    raise SystemExit(main())\n",
        encoding="utf-8",
    )

    spec_path = work_dir / "ChemSmith.spec"
    src_assets = (REPO_ROOT / "src" / "chemsmith" / "assets").as_posix()
    spec_content = f'''# -*- mode: python ; coding: utf-8 -*-
from PyInstaller.utils.hooks import collect_dynamic_libs, collect_submodules

datas = [(r"{src_assets}", "chemsmith/assets")]
binaries = collect_dynamic_libs("rdkit")
chem_mods_all = collect_submodules("chemsmith")
chem_mods_cli = [m for m in chem_mods_all if m != "chemsmith.desktop_app"]
rdkit_hidden = [
    "rdkit.Chem.AllChem",
    "rdkit.Chem.Crippen",
    "rdkit.Chem.Descriptors",
    "rdkit.Chem.Lipinski",
    "rdkit.Chem.QED",
    "rdkit.Chem.inchi",
    "rdkit.Chem.rdCoordGen",
    "rdkit.Chem.rdDepictor",
    "rdkit.Chem.rdDistGeom",
    "rdkit.Chem.rdFMCS",
    "rdkit.Chem.rdForceFieldHelpers",
    "rdkit.Chem.rdMolDescriptors",
    "PIL.TiffImagePlugin",
    "PIL.TiffTags",
    "olefile",
]
base_excludes = [
    "PySide6.QtWebEngine", "PySide6.QtWebEngineCore", "PySide6.QtWebEngineWidgets",
    "PySide6.Qt3DCore", "PySide6.Qt3DRender", "PySide6.QtQuick", "PySide6.QtQml",
    "PySide6.QtNetwork", "PySide6.QtOpenGL", "PySide6.QtOpenGLWidgets",
    "PySide6.QtPdf", "PySide6.QtPdfWidgets", "PySide6.QtPrintSupport",
    "PySide6.QtMultimedia", "PySide6.QtSql", "PySide6.QtTest", "PySide6.QtBluetooth",
    "cryptography", "PIL.AvifImagePlugin", "PIL._avif", "PIL.ImageCms", "PIL._imagingcms",
    "PIL.ImageTk", "PIL._imagingtk", "rdkit.Contrib",
    "tkinter", "matplotlib", "scipy", "pandas", "pytest",
    "unittest", "pydoc", "doctest", "ensurepip", "pip", "setuptools", "wheel", "zstandard",
]

a_gui = Analysis(
    [r"{gui_entry.as_posix()}"],
    pathex=[r"{(REPO_ROOT / 'src').as_posix()}"],
    binaries=binaries,
    datas=datas,
    hiddenimports=chem_mods_all + rdkit_hidden + ["PySide6.QtSvg", "PySide6.QtSvgWidgets"],
    excludes=base_excludes,
    noarchive=False,
)
a_cli = Analysis(
    [r"{cli_entry.as_posix()}"],
    pathex=[r"{(REPO_ROOT / 'src').as_posix()}"],
    binaries=binaries,
    datas=datas,
    hiddenimports=chem_mods_cli + rdkit_hidden,
    excludes=base_excludes + ["PySide6", "shiboken6", "chemsmith.desktop_app"],
    noarchive=False,
)
MERGE((a_gui, "ChemSmith", "ChemSmith"), (a_cli, "cs", "cs"))

pyz_gui = PYZ(a_gui.pure)
exe_gui = EXE(
    pyz_gui, a_gui.scripts, [],
    exclude_binaries=True,
    name="ChemSmith",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,
    icon=r"{ico_path.as_posix()}",
)

pyz_cli = PYZ(a_cli.pure)
exe_cli = EXE(
    pyz_cli, a_cli.scripts, [],
    exclude_binaries=True,
    name="cs",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=True,
    icon=r"{ico_path.as_posix()}",
)

coll = COLLECT(
    exe_gui, a_gui.binaries, a_gui.datas,
    exe_cli, a_cli.binaries, a_cli.datas,
    strip=False,
    upx=False,
    name="ChemSmith",
)
'''
    spec_path.write_text(spec_content, encoding="utf-8")

    subprocess.run(
        [
            sys.executable,
            "-m",
            "PyInstaller",
            "--noconfirm",
            "--clean",
            "--distpath",
            str(stage_dir),
            "--workpath",
            str(work_dir / "build"),
            str(spec_path),
        ],
        cwd=str(REPO_ROOT),
        check=True,
    )

    bundle_dir = stage_dir / "ChemSmith"
    _prune_unused_bundle_bloat(bundle_dir)
    shutil.copy2(ico_path, bundle_dir / "chemsmith.ico")
    (bundle_dir / "一键安装桌面图标与AI通道.bat").write_text(_PORTABLE_SETUP_BAT, encoding="utf-8-sig")
    (bundle_dir / "一键卸载桌面图标与AI通道.bat").write_text(_PORTABLE_UNINSTALL_BAT, encoding="utf-8-sig")

    # Bundle thin host shells (Antigravity + DSH + Adapter Kit) without build-only ui-src
    shells_src = REPO_ROOT / "shells"
    if shells_src.is_dir():
        shells_dst = bundle_dir / "shells"
        shutil.copytree(
            shells_src,
            shells_dst,
            ignore=shutil.ignore_patterns("ui-src", "node_modules", "__pycache__"),
            dirs_exist_ok=True,
        )

    zh_isl_path = out_dir / "ChineseSimplified.isl"
    zh_isl_path.write_text(_CHINESE_SIMPLIFIED_ISL, encoding="utf-8-sig")
    license_path = out_dir / "LICENSE_MIT_ZH.txt"
    license_path.write_text(_LICENSE_PRO_ZH, encoding="utf-8-sig")
    sidebar_bmp, small_bmp = _generate_wizard_bitmaps(out_dir, ico_path)

    iss_path = out_dir / "ChemSmith_Setup.iss"
    iss_path.write_text(
        _render_inno_setup_iss(
            bundle_dir,
            ico_path,
            out_dir,
            zh_isl_path=zh_isl_path,
            license_path=license_path,
            sidebar_bmp=sidebar_bmp,
            small_bmp=small_bmp,
        ),
        encoding="utf-8-sig",
    )

    setup_exe: Optional[str] = None
    iscc = _find_iscc()
    if iscc:
        subprocess.run([iscc, str(iss_path)], check=True)
        cand = out_dir / f"ChemSmith_Setup_v{APP_VERSION}_win64.exe"
        if cand.is_file():
            setup_exe = str(cand)

    portable_zip: Optional[str] = None
    if build_zip:
        zpath = out_dir / f"ChemSmith_v{APP_VERSION}_win64_portable.zip"
        with zipfile.ZipFile(zpath, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
            for fp in sorted(bundle_dir.rglob("*")):
                if fp.is_file():
                    zf.write(fp, arcname=f"ChemSmith/{fp.relative_to(bundle_dir).as_posix()}")
        portable_zip = str(zpath)

    return {
        "ok": True,
        "bundle_dir": str(bundle_dir),
        "gui_exe": str(bundle_dir / "ChemSmith.exe"),
        "cli_exe": str(bundle_dir / "cs.exe"),
        "inno_script": str(iss_path),
        "setup_wizard_exe": setup_exe,
        "portable_zip": portable_zip,
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Build ChemSmith Windows standalone executable & installer")
    grp = parser.add_mutually_exclusive_group(required=True)
    grp.add_argument("--dry-run", action="store_true", help="Audit Windows installer build toolchain")
    grp.add_argument("--build", action="store_true", help="Build standalone ChemSmith.exe, cs.exe, portable zip, and Inno Setup wizard")
    parser.add_argument("--out-dir", default=str(REPO_ROOT / "dist_pro"))
    parser.add_argument("--no-zip", action="store_true", help="Skip portable zip archive")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)

    if args.dry_run:
        res = audit_installer_env()
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res["ok"] else 1

    try:
        res = build_installer(Path(args.out_dir), build_zip=not args.no_zip)
    except Exception as exc:
        print(json.dumps({"ok": False, "error": f"{type(exc).__name__}: {exc}"}, ensure_ascii=False, indent=2))
        return 1
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0 if res["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
