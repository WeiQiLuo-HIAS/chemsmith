/**
 * ChemSmith — DeepSeek Harness Right-Sidebar Thin Client Shell
 *
 * Uses verified DSH Cordis sidebar & session prompt primitives:
 *   - scoped.sidebarRightTabs.register(...)
 *   - slots.register({ name: "sidebar.right.pane.tab", key }, Component)
 *   - sessions.prompt({ requestId, sessionId, mode, content, clientTimeZone })
 */

const TAB_ID = "chemsmith.canvas";
const SHELL_ID = `dsh_${Math.random().toString(36).slice(2, 10)}`;

function makeRequestId() {
  return `cs_${Date.now()}_${Math.random().toString(36).slice(2, 8)}`;
}

async function deliverToActiveDshSession(hostApi, text) {
  const msg = String(text || "").trim();
  if (!msg) return { ok: false, error: "empty message" };
  const sessions = hostApi?.sessions;
  const activeId =
    (typeof hostApi?.getActiveSessionId === "function" && hostApi.getActiveSessionId()) ||
    sessions?.activeSessionId ||
    sessions?.currentId ||
    "";
  if (!sessions || typeof sessions.prompt !== "function" || !activeId) {
    return { ok: false, error: "当前没有活跃的 DSH 对话会话" };
  }
  const tz = Intl.DateTimeFormat().resolvedOptions().timeZone || "Asia/Shanghai";
  await sessions.prompt({
    requestId: makeRequestId(),
    sessionId: activeId,
    mode: "default",
    content: [{ type: "text", text: msg }],
    clientTimeZone: tz,
  });
  return { ok: true, sessionId: activeId };
}

function createChemSmithPaneElement(hostApi) {
  const root = document.createElement("div");
  root.className = "chemsmith-dsh-shell";
  root.style.cssText =
    "display:flex;flex-direction:column;height:100%;width:100%;font-family:system-ui,sans-serif;font-size:12px;";

  root.innerHTML = `
    <div style="display:flex;align-items:center;gap:6px;padding:7px 10px;border-bottom:1px solid rgba(148,163,184,0.28);">
      <select data-cs="docs" style="flex:1;min-width:0;height:28px;border-radius:6px;padding:0 6px;"></select>
      <button data-cs="revert" style="height:28px;padding:0 9px;border-radius:6px;cursor:pointer;display:none;color:#b91c1c;">撤回本轮</button>
      <button data-cs="reflow" style="height:28px;padding:0 9px;border-radius:6px;cursor:pointer;">一键避障</button>
      <button data-cs="desktop" style="height:28px;padding:0 10px;border-radius:6px;cursor:pointer;">大窗精修</button>
      <button data-cs="export" style="height:28px;padding:0 10px;border-radius:6px;cursor:pointer;">导出</button>
    </div>
    <div data-cs="proposals" style="display:none;flex-wrap:wrap;gap:6px;padding:6px 10px;background:#f0fdf4;border-bottom:1px solid #bbf7d0;font-size:11px;color:#166534;align-items:center;"></div>
    <div data-cs="stage" style="flex:1;background:#ffffff;overflow:auto;display:flex;align-items:center;justify-content:center;padding:8px;"></div>
    <div data-cs="notes" style="padding:4px 10px;font-size:11px;color:#b91c1c;display:none;"></div>
    <div data-cs="badges" style="display:none;flex-wrap:wrap;gap:5px;padding:4px 10px;font-size:11px;border-top:1px solid rgba(148,163,184,0.2);"></div>
    <div style="display:flex;gap:6px;padding:8px 10px;border-top:1px solid rgba(148,163,184,0.28);">
      <input data-cs="input" type="text" placeholder="交代修改意见，回车直接发给当前 DSH 会话…" style="flex:1;height:30px;padding:0 8px;border-radius:6px;" />
      <button data-cs="send" style="height:30px;padding:0 12px;border-radius:6px;background:#2563eb;color:#fff;border:none;font-weight:600;cursor:pointer;">发给当前 AI</button>
    </div>
    <div data-cs="status" style="padding:3px 10px 6px;font-size:11px;opacity:0.75;">已接通 ChemSmith</div>
  `;

  const sel = root.querySelector('[data-cs="docs"]');
  const stage = root.querySelector('[data-cs="stage"]');
  const notesEl = root.querySelector('[data-cs="notes"]');
  const badgesEl = root.querySelector('[data-cs="badges"]');
  const input = root.querySelector('[data-cs="input"]');
  const btnSend = root.querySelector('[data-cs="send"]');
  const btnRevert = root.querySelector('[data-cs="revert"]');
  const btnReflow = root.querySelector('[data-cs="reflow"]');
  const proposalsEl = root.querySelector('[data-cs="proposals"]');
  const btnDesktop = root.querySelector('[data-cs="desktop"]');
  const btnExport = root.querySelector('[data-cs="export"]');
  const statusEl = root.querySelector('[data-cs="status"]');

  const state = { doc: "", mtimeNs: 0, reviewNotes: [] };
  const rpc = (action, params = {}) =>
    hostApi.invoke("chemsmith.rpc", { action, params });

  function renderSnapshot(snap) {
    if (!snap || !snap.ok) return;
    state.doc = snap.doc || state.doc;
    state.mtimeNs = Number(snap.mtime_ns || 0);
    state.reviewNotes = Array.isArray(snap.review_notes) ? snap.review_notes : [];

    const docs = snap.recent_docs || [];
    sel.innerHTML = "";
    for (const d of docs) {
      const opt = document.createElement("option");
      opt.value = d.doc;
      opt.textContent = d.display_name || d.doc;
      if (d.doc === state.doc) opt.selected = true;
      sel.appendChild(opt);
    }

    stage.innerHTML =
      snap.svg_text && snap.item_count > 0
        ? snap.svg_text
        : '<div style="color:#64748b;text-align:center;">让当前 DSH 会话画一张化学图，画完会自动展示在这里。</div>';

    const openNotes = state.reviewNotes.filter((n) => n.status === "open");
    if (openNotes.length) {
      notesEl.style.display = "block";
      notesEl.textContent = `待处理红笔 (${openNotes.length})：${openNotes.map((n) => n.instruction).join("；")}`;
    } else {
      notesEl.style.display = "none";
    }

    const badges = Array.isArray(snap.context_badges) ? snap.context_badges : [];
    if (badges.length) {
      badgesEl.style.display = "flex";
      badgesEl.innerHTML = badges
        .map((b) => `<span style="padding:1px 7px;border-radius:999px;border:1px solid rgba(148,163,184,0.45);">${String(b.label || "")}</span>`)
        .join("");
    } else {
      badgesEl.style.display = "none";
    }
    btnRevert.style.display = snap.has_ai_checkpoint ? "" : "none";
    const pendingProps = Array.isArray(snap.pending_proposals)
      ? snap.pending_proposals.filter((p) => (p.status || "pending") === "pending")
      : [];
    if (pendingProps.length) {
      proposalsEl.style.display = "flex";
      proposalsEl.innerHTML =
        `<span style="font-weight:600;">候选预演：</span>` +
        pendingProps
          .map(
            (p) =>
              `<button data-acc="${String(p.id || "")}" style="padding:2px 8px;border-radius:999px;background:#15803d;color:#fff;border:none;cursor:pointer;font-weight:600;">✓ 确认 ${String(p.badge || "A")}: ${String(p.title || "")}</button>` +
              `<button data-rej="${String(p.id || "")}" style="padding:2px 6px;border-radius:999px;background:transparent;color:#166534;border:1px solid #86efac;cursor:pointer;">×</button>`
          )
          .join("");
    } else {
      proposalsEl.style.display = "none";
      proposalsEl.innerHTML = "";
    }
  }

  async function sendFeedback() {
    const text = input.value.trim();
    const openNotes = state.reviewNotes.filter((n) => n.status === "open");
    if (!text && !openNotes.length) return;
    const parts = [];
    if (text) parts.push(text);
    if (openNotes.length) {
      parts.push(`画板有 ${openNotes.length} 处红笔意见：${openNotes.map((n) => n.instruction).join("；")}`);
    }
    if (state.doc) {
      parts.push(`请对图纸 "${state.doc}" 运行 cs inspect --doc "${state.doc}" 查看并原地更新。`);
    }
    const r = await deliverToActiveDshSession(hostApi, parts.join("\n"));
    if (r.ok) {
      input.value = "";
      statusEl.textContent = "✓ 已直接发给当前 DSH 会话";
    } else {
      statusEl.textContent = r.error || "发送失败";
    }
  }

  sel.addEventListener("change", async () => {
    const snap = await rpc("snapshot", { doc: sel.value });
    renderSnapshot(snap);
  });
  btnDesktop.addEventListener("click", async () => {
    await rpc("open_desktop", { doc: state.doc || undefined });
    statusEl.textContent = "正在唤起 ChemSmith 独立桌面大窗…";
  });
  btnRevert.addEventListener("click", async () => {
    const r = await rpc("revert_ai", { doc: state.doc });
    if (r?.ok) {
      renderSnapshot(r);
      statusEl.textContent = "✓ 已撤回本轮 AI 改动";
    }
  });
  btnReflow.addEventListener("click", async () => {
    const r = await rpc("reflow", { doc: state.doc, respect_locked: true });
    if (r?.ok) {
      const snap = await rpc("snapshot", { doc: state.doc });
      renderSnapshot(snap);
      statusEl.textContent = `✓ 已自动避障（调整 ${r.moved_count || 0} 处）`;
    }
  });
  proposalsEl.addEventListener("click", async (ev) => {
    const accBtn = ev.target.closest("button[data-acc]");
    const rejBtn = ev.target.closest("button[data-rej]");
    if (accBtn) {
      const r = await rpc("accept_proposal", { doc: state.doc, proposal_id: accBtn.dataset.acc });
      if (r?.ok) {
        const snap = await rpc("snapshot", { doc: state.doc });
        renderSnapshot(snap);
        statusEl.textContent = "✓ 已确认预演方案并落墨";
      }
    } else if (rejBtn) {
      const r = await rpc("reject_proposal", { doc: state.doc, proposal_id: rejBtn.dataset.rej });
      if (r?.ok) {
        const snap = await rpc("snapshot", { doc: state.doc });
        renderSnapshot(snap);
        statusEl.textContent = "已忽略该候选预演";
      }
    }
  });
  btnExport.addEventListener("click", async () => {
    const r = await rpc("export", { doc: state.doc });
    statusEl.textContent = r?.ok ? `已导出 ${r.exported_summary}` : r?.error || "导出失败";
  });
  btnSend.addEventListener("click", sendFeedback);
  input.addEventListener("keydown", (ev) => {
    if (ev.key === "Enter") {
      ev.preventDefault();
      sendFeedback();
    }
  });

  // Live heartbeat + zero-switch outbox relay from standalone Qt6 desktop canvas
  let disposed = false;
  const poll = async () => {
    if (disposed) return;
    try {
      const res = await rpc("poll", {
        shell_id: SHELL_ID,
        host_name: "DeepSeek Harness",
        host_id: "dsh",
        session_label: "当前会话",
        capabilities: ["ui.sidePane", "chat.sendMessage"],
        doc: state.doc || undefined,
        last_mtime_ns: state.mtimeNs,
      });
      if (res?.ok && res.changed && res.snapshot) {
        renderSnapshot(res.snapshot);
      }
      if (res?.ok && Array.isArray(res.outbox)) {
        for (const msg of res.outbox) {
          const r = await deliverToActiveDshSession(hostApi, msg.text);
          await rpc("ack_outbox", {
            shell_id: SHELL_ID,
            msg_id: msg.id,
            status: r.ok ? "delivered" : "failed",
            error: r.error || "",
          });
          if (r.ok) statusEl.textContent = "✓ 已将大窗指令直接送进当前 DSH 会话";
        }
      }
    } catch {
      // keep polling quietly
    }
  };

  rpc("snapshot", {}).then(renderSnapshot).catch(() => {});
  const timer = setInterval(poll, 1200);
  poll();

  root.__chemsmithCleanup = () => {
    disposed = true;
    clearInterval(timer);
    rpc("unregister_shell", { shell_id: SHELL_ID }).catch(() => {});
  };
  return root;
}

function registerChemSmithDshShell({ scoped, slots, hostApi }) {
  if (scoped?.sidebarRightTabs?.register) {
    scoped.sidebarRightTabs.register({
      id: TAB_ID,
      kind: "chemsmith",
      keepMounted: true,
      multiple: false,
      title: "ChemSmith 画板",
      guide: "实时查看与红笔圈改 ChemSmith 化学矢量图，免切换直发当前 DSH 会话。",
    });
  }
  if (slots?.register) {
    slots.register(
      { name: "sidebar.right.pane.tab", key: TAB_ID },
      () => createChemSmithPaneElement(hostApi)
    );
  }
}

module.exports = {
  TAB_ID,
  SHELL_ID,
  registerChemSmithDshShell,
  createChemSmithPaneElement,
  deliverToActiveDshSession,
};
