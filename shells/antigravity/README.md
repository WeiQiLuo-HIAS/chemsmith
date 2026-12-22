# ChemSmith — Antigravity 薄壳插件

本目录是 ChemSmith 面向 Antigravity 的官方薄壳插件包。核心绘图内核、ChemDraw 格式编解码、保真规整与桌面精修引擎全部保留在独立安装的 ChemSmith 本地程序中；本插件只负责把本地引擎的 `cs mcp` 能力挂载到 Antigravity 右侧边栏，实现免切换直连当前对话。

## 主要能力

- 在 Antigravity 右侧边栏原生展示实时无损化学矢量画板（`ChemSmith 画板`）。
- 支持直接在侧栏画板上缩放、拖拽红笔框批注，并一键直接发给当前会话，无需切换窗口或复制粘贴。
- 支持一键点「大窗精修」唤起独立原生桌面大窗，且大窗中点击「直接发给 Antigravity」同样通过本外壳免切换送达当前对话。

## 安装方式

- 方式一：运行 ChemSmith Windows 安装包，安装程序会自动为本机检测到的 Antigravity 部署侧栏画板插件。
- 方式二：手动将本目录（不含 `ui-src/`）复制到 `~/.gemini/config/plugins/chemsmith/`，确认本机已安装 ChemSmith 且 `cs` 命令在系统 PATH 中。
