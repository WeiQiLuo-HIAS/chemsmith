# ChemSmith 通用 Harness 薄壳接入指南（Adapter Kit）

ChemSmith 采用 **「独立本地核心 + 极简宿主插件薄壳」** 架构：

- **独立引擎（单真值核心）**：包含化学内核、ChemDraw（`.cdx`/`.cdxml`）读写、无损矢量渲染、保真结构规整、独立桌面大窗精修与本地发件箱总线（`shell_hub`），完全独立安装和运行。
- **宿主插件薄壳（Thin Shell）**：只做 3 件事——在宿主里展示实时 SVG 画板、把用户的修改意见用宿主原生 API 直接发进当前会话、中继独立桌面大窗发出的直发消息。
- **获取本机实时接入契约**：在命令行运行 `cs adapter-kit`（或 `cs adapter-kit --json`），或在桌面端「AI 连接」弹窗中点击「复制接入协议」，即可生成包含本机真实可执行路径、MCP 配置与 `app-rpc` 协议的自包含文档，直接交给你的 Agent 即可自动编写适配壳。

## 两个活体参考外壳

本仓库自带两套不同技术路线的完整参考外壳，任意第三方 AI 客户端（Cursor、Claude Code、Zed、Windsurf 或自研 Harness）的 Agent 都可以直接对照它们在几分钟内生成适配外壳：

1. **MCP App 路线（零 Node 依赖）**：见 `shells/antigravity/`
   - 直接复用 ChemSmith 内置的 `cs mcp` 标准 stdio MCP 服务。
   - 通过 `chem_canvas`（UI 资源 `ui://chemsmith/canvas.html`，MIME `text/html;profile=mcp-app`）把画板嵌入宿主侧栏，通过 `app.sendMessage` 免切换直发当前会话。
2. **原生插件 / 命令行桥接路线**：见 `shells/dsh/`
   - 宿主侧栏直接调用本地 `cs app-rpc --json '<payload>'` 获取无损 SVG 快照与操作状态，并用宿主原生发消息接口（如 DSH `sessions.prompt`）将反馈送入当前对话。

## 任意薄壳只需遵守的 4 条极简契约

所有 `app-rpc` 请求都接受统一 JSON：`{"action": "<动作名>", ...}`，返回统一 JSON：`{"ok": true, ...}`。

1. **取图与操作画板**：
   - `snapshot`：返回当前或指定 `.csmith.json` 的无损 `svg_text`、`content_bbox_pt`、`review_notes`、`recent_docs` 和 `mtime_ns`。
   - `add_note` / `resolve_note` / `delete_note`：落盘红笔批注。
   - `clean` / `export` / `open_desktop` / `open_chemdraw`：一键保真规整、导出全套文件、唤起原生大窗或 ChemDraw。
2. **周期心跳（让大窗自动感应你在线）**：
   - 每 1~2 秒调用一次 `poll`，传入：
     ```json
     {
       "action": "poll",
       "shell_id": "myhost_abc123",
       "host_name": "你的客户端显示名",
       "host_id": "myhost",
       "session_label": "当前会话",
       "capabilities": ["ui.sidePane", "chat.sendMessage"],
       "doc": "<当前查看的图纸路径>",
       "last_mtime_ns": 0
     }
     ```
   - 仅当当前视图确实能把消息直接发进当前对话时，才在 `capabilities` 中声明 `"chat.sendMessage"`。
3. **中继桌面大窗发件箱并真实回执**：
   - `poll` 返回的 `outbox` 列表包含用户在独立桌面大窗中点击「直接发给 <客户端>」的消息。
   - 外壳用宿主原生接口把 `msg.text` 送入当前活跃会话后，立即调用 `ack_outbox`（`status: "delivered"` 或 `"failed"`），桌面大窗会在收到真实回执后再显示成功提示。
4. **关闭时立即注销**：
   - 侧栏卸载或宿主退出时调用 `{"action": "unregister_shell", "shell_id": "..."}`，桌面大窗即刻切换回单机模式。
