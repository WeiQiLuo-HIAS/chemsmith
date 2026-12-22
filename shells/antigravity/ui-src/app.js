import {
  App,
  applyDocumentTheme,
  applyHostFonts,
  applyHostStyleVariables,
} from "@modelcontextprotocol/ext-apps";

const app = new App({ name: "ChemSmith Canvas", version: "0.7.0" });

const shellId = `agy_${Math.random().toString(36).slice(2, 10)}`;

const state = {
  doc: "",
  docName: "",
  displayName: "画布加载中",
  preset: "paper",
  mtimeNs: 0,
  svgText: "",
  svgW: 400,
  svgH: 300,
  contentBboxPt: [40, 40, 360, 260],
  offsetXPt: 0,
  offsetYPt: 0,
  bondLengthPt: 14.4,
  reviewNotes: [],
  recentDocs: [],
  valenceErrors: [],
  physicalFacts: {},
  contextBadges: [],
  hasAiCheckpoint: false,
  aiDiff: null,
  showGhostDiff: false,
  itemCount: 0,
  inboxOpenCount: 0,
  itemsBrief: [],
  demoStory: { steps: [], active_step: 0 },
  demoStep: 0,
  demoMaxStep: 0,
  demoPlayTimer: null,
  lastDemoSig: "",
  // interaction
  mode: "pan", // 'pan' | 'redpen'
  redpenKind: "box", // 'box' | 'freehand' | 'arrow'
  view: { x: 0, y: 0, w: 400, h: 300 },
  drag: null,
  pendingBoxPt: null,
  pendingStrokesPt: null,
  pendingArrowPt: null,
  canSend: false,
  canAttachCtx: false,
  polling: false,
  pollTimer: null,
  toastTimer: null,
};

const el = {};

function $(id) {
  return document.getElementById(id);
}

function showToast(msg, tone = "info", durationMs = 2600) {
  if (!el.toast) return;
  el.toast.textContent = msg;
  el.toast.dataset.tone = tone;
  el.toast.classList.add("show");
  clearTimeout(state.toastTimer);
  state.toastTimer = setTimeout(() => {
    el.toast.classList.remove("show");
  }, durationMs);
}

function escapeHtml(s) {
  return String(s ?? "")
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;");
}

function applyHostStyling(ctx) {
  if (!ctx) return;
  if (ctx.theme) applyDocumentTheme(ctx.theme);
  if (ctx.styles?.variables) applyHostStyleVariables(ctx.styles.variables);
  if (ctx.styles?.css?.fonts) applyHostFonts(ctx.styles.css.fonts);
  if (ctx.safeAreaInsets) {
    const ins = ctx.safeAreaInsets;
    document.body.style.padding = `${ins.top || 0}px ${ins.right || 0}px ${ins.bottom || 0}px ${ins.left || 0}px`;
  }
}

function refreshCapabilities() {
  const caps = app.getHostCapabilities?.() || {};
  state.canSend = Boolean(caps?.message?.text);
  state.canAttachCtx = Boolean(caps?.updateModelContext?.text);
  if (el.btnSend) {
    el.btnSend.textContent = state.canSend ? "发给当前 AI" : "复制修改指令";
    el.btnSend.title = state.canSend
      ? "直接送进当前对话，无需切换窗口"
      : "当前视图无绑定对话，点击复制指令去任意聊天窗 Ctrl+V";
  }
  if (el.btnAttach) {
    el.btnAttach.style.display = state.canAttachCtx ? "" : "none";
  }
  if (el.connBadge) {
    if (state.canSend) {
      el.connBadge.textContent = "已直连当前会话";
      el.connBadge.dataset.live = "1";
    } else {
      el.connBadge.textContent = "画板预览模式";
      el.connBadge.dataset.live = "0";
    }
  }
}

function parseRpcPayload(res) {
  if (!res) return null;
  if (res.structuredContent && typeof res.structuredContent === "object") {
    return res.structuredContent;
  }
  const txt = (res.content || []).find((c) => c?.type === "text")?.text;
  if (!txt) return null;
  try {
    return JSON.parse(txt);
  } catch {
    return null;
  }
}

async function rpc(action, extra = {}) {
  const res = await app.callServerTool({
    name: "chem_app_rpc",
    arguments: { action, ...extra },
  });
  return parseRpcPayload(res);
}

function computeFitViewBox() {
  const [x0, y0, x1, y1] = state.contentBboxPt || [0, 0, state.svgW, state.svgH];
  const cw = Math.max(40, x1 - x0);
  const ch = Math.max(30, y1 - y0);
  const padX = Math.max(22, cw * 0.12);
  const padY = Math.max(22, ch * 0.14);
  return {
    x: x0 - padX,
    y: y0 - padY,
    w: cw + padX * 2,
    h: ch + padY * 2,
  };
}

function applyPayload(data, { fit = false } = {}) {
  if (!data || !data.ok) return;
  const docChanged = data.doc && data.doc !== state.doc;
  state.doc = data.doc || state.doc;
  state.docName = data.doc_name || "";
  state.displayName = data.display_name || data.doc_name || "未命名图纸";
  state.preset = data.preset || "paper";
  state.mtimeNs = Number(data.mtime_ns || 0);
  if (typeof data.svg_text === "string") state.svgText = data.svg_text;
  if (data.svg_w) state.svgW = Number(data.svg_w);
  if (data.svg_h) state.svgH = Number(data.svg_h);
  if (Array.isArray(data.content_bbox_pt) && data.content_bbox_pt.length === 4) {
    state.contentBboxPt = data.content_bbox_pt.map(Number);
  }
  if (data.offset_x_pt !== undefined) state.offsetXPt = Number(data.offset_x_pt);
  if (data.offset_y_pt !== undefined) state.offsetYPt = Number(data.offset_y_pt);
  if (data.bond_length_pt) state.bondLengthPt = Number(data.bond_length_pt);
  if (Array.isArray(data.review_notes)) state.reviewNotes = data.review_notes;
  if (Array.isArray(data.recent_docs)) state.recentDocs = data.recent_docs;
  if (Array.isArray(data.valence_errors)) state.valenceErrors = data.valence_errors;
  if (data.physical_facts && typeof data.physical_facts === "object") state.physicalFacts = data.physical_facts;
  if (Array.isArray(data.context_badges)) state.contextBadges = data.context_badges;
  state.hasAiCheckpoint = Boolean(data.has_ai_checkpoint);
  state.aiDiff = data.ai_diff || null;
  if (!state.hasAiCheckpoint) state.showGhostDiff = false;
  if (data.item_count !== undefined) state.itemCount = Number(data.item_count);
  if (data.inbox_open_count !== undefined) state.inboxOpenCount = Number(data.inbox_open_count);
  if (Array.isArray(data.pending_proposals)) state.pendingProposals = data.pending_proposals;
  if (Array.isArray(data.items_brief)) state.itemsBrief = data.items_brief;
  if (data.demo_story && typeof data.demo_story === "object") {
    state.demoStory = data.demo_story;
  }
  const stepsArr = Array.isArray(state.demoStory?.steps) ? state.demoStory.steps : [];
  const itemMax = (state.itemsBrief || []).reduce((mx, i) => Math.max(mx, Number(i?.frame_step || 0)), 0);
  const storyMax = stepsArr.reduce((mx, s) => Math.max(mx, Number(s?.step || 0)), 0);
  state.demoMaxStep = Math.max(itemMax, storyMax);
  const activeStep = Number(state.demoStory?.active_step || 0);
  const demoSig = `${stepsArr.length}|${state.demoMaxStep}|${activeStep}|${stepsArr.map((s) => `${s.step}:${s.title}:${s.explanation}`).join(";")}`;
  if (state.demoMaxStep > 0 && demoSig !== state.lastDemoSig) {
    state.lastDemoSig = demoSig;
    if (activeStep > 0) state.demoStep = Math.min(state.demoMaxStep, activeStep);
    else if (state.demoStep > state.demoMaxStep) state.demoStep = 0;
  } else if (state.demoMaxStep === 0) {
    stopDemoPlay();
    state.demoStep = 0;
    state.lastDemoSig = "";
  }

  if (fit || docChanged || !state.view.w) {
    state.view = computeFitViewBox();
  }
  renderAll();
}

function renderDocSelect() {
  const sel = el.docSelect;
  if (!sel) return;
  const docs = [...(state.recentDocs || [])];
  if (state.doc && !docs.some((d) => d.doc === state.doc)) {
    docs.unshift({ doc: state.doc, display_name: state.displayName });
  }
  sel.innerHTML = "";
  if (!docs.length) {
    const opt = document.createElement("option");
    opt.value = "";
    opt.textContent = "暂无图纸（让 AI 画一张即出现）";
    sel.appendChild(opt);
    return;
  }
  for (const d of docs) {
    const opt = document.createElement("option");
    opt.value = d.doc;
    opt.textContent = d.display_name || d.doc_name || d.doc;
    if (d.doc === state.doc) opt.selected = true;
    sel.appendChild(opt);
  }
}

function renderSvgStage() {
  const stage = el.stage;
  if (!stage) return;

  if (!state.svgText || state.itemCount === 0) {
    el.emptyHint.style.display = "flex";
    stage.innerHTML = "";
    return;
  }
  el.emptyHint.style.display = "none";

  // Extract inner content from server-rendered SVG so we control the exact viewBox and overlays cleanly
  const parser = new DOMParser();
  const parsed = parser.parseFromString(state.svgText, "image/svg+xml");
  const srcSvg = parsed.querySelector("svg");
  const svgNs = "http://www.w3.org/2000/svg";

  const rootSvg = document.createElementNS(svgNs, "svg");
  rootSvg.setAttribute("id", "liveSvg");
  rootSvg.setAttribute("width", "100%");
  rootSvg.setAttribute("height", "100%");
  rootSvg.setAttribute("preserveAspectRatio", "xMidYMid meet");
  rootSvg.setAttribute("viewBox", `${state.view.x} ${state.view.y} ${state.view.w} ${state.view.h}`);

  // Clean paper background behind structures
  const bg = document.createElementNS(svgNs, "rect");
  bg.setAttribute("x", String(state.view.x - 4000));
  bg.setAttribute("y", String(state.view.y - 4000));
  bg.setAttribute("width", String(state.view.w + 8000));
  bg.setAttribute("height", String(state.view.h + 8000));
  bg.setAttribute("fill", "#ffffff");
  rootSvg.appendChild(bg);

  if (srcSvg) {
    const contentG = document.createElementNS(svgNs, "g");
    for (const child of Array.from(srcSvg.childNodes)) {
      contentG.appendChild(document.importNode(child, true));
    }
    rootSvg.appendChild(contentG);
  }

  // Optional Ghost Visual Diff overlay (when holding "按住对比改前")
  if (state.showGhostDiff && state.aiDiff?.ghost_svg_text) {
    const ghostParsed = parser.parseFromString(state.aiDiff.ghost_svg_text, "image/svg+xml");
    const ghostSrc = ghostParsed.querySelector("svg");
    if (ghostSrc) {
      const ghostG = document.createElementNS(svgNs, "g");
      ghostG.setAttribute("opacity", "0.34");
      ghostG.setAttribute("style", "filter: grayscale(100%) contrast(0.9);");
      for (const ch of Array.from(ghostSrc.childNodes)) {
        ghostG.appendChild(document.importNode(ch, true));
      }
      rootSvg.appendChild(ghostG);
    }
  }

  // Step-by-step mechanism playback overlays (mask future steps, softly highlight current active step)
  if (state.demoStep > 0 && Array.isArray(state.itemsBrief)) {
    const demoG = document.createElementNS(svgNs, "g");
    demoG.setAttribute("id", "demoStepLayer");
    for (const it of state.itemsBrief) {
      const fstep = Number(it?.frame_step || 0);
      const bb = it?.bbox_pt;
      if (!fstep || !Array.isArray(bb) || bb.length !== 4) continue;
      const [x0, y0, x1, y1] = bb.map(Number);
      if (fstep > state.demoStep) {
        const mask = document.createElementNS(svgNs, "rect");
        mask.setAttribute("x", String(x0 - 8));
        mask.setAttribute("y", String(y0 - 6));
        mask.setAttribute("width", String(Math.max(16, x1 - x0 + 16)));
        mask.setAttribute("height", String(Math.max(14, y1 - y0 + 12)));
        mask.setAttribute("fill", "rgba(255, 255, 255, 0.98)");
        mask.setAttribute("rx", "3");
        demoG.appendChild(mask);
      } else if (fstep === state.demoStep) {
        const hl = document.createElementNS(svgNs, "rect");
        hl.setAttribute("x", String(x0 - 4));
        hl.setAttribute("y", String(y0 - 4));
        hl.setAttribute("width", String(Math.max(12, x1 - x0 + 8)));
        hl.setAttribute("height", String(Math.max(12, y1 - y0 + 8)));
        hl.setAttribute("fill", "rgba(14, 165, 233, 0.09)");
        hl.setAttribute("stroke", "#0284c7");
        hl.setAttribute("stroke-width", "1.6");
        hl.setAttribute("rx", "4");
        demoG.appendChild(hl);
      }
    }
    rootSvg.appendChild(demoG);
  }

  // Tracing-paper red-pen review overlays (box + freehand strokes + sketch arrows)
  const overlayG = document.createElementNS(svgNs, "g");
  overlayG.setAttribute("id", "redpenLayer");
  const swBase = Math.max(1.2, state.view.w / 320);
  const openNotes = (state.reviewNotes || []).filter((n) => n.status === "open");
  openNotes.forEach((n, idx) => {
    const bb = n.bbox_pt;
    if (Array.isArray(n.strokes_pt) && n.strokes_pt.length) {
      for (const st of n.strokes_pt) {
        if (!Array.isArray(st) || st.length < 2) continue;
        const pl = document.createElementNS(svgNs, "polyline");
        pl.setAttribute("points", st.map((p) => `${p[0]},${p[1]}`).join(" "));
        pl.setAttribute("fill", "none");
        pl.setAttribute("stroke", "#dc2626");
        pl.setAttribute("stroke-width", String(swBase * 1.45));
        pl.setAttribute("stroke-linecap", "round");
        pl.setAttribute("stroke-linejoin", "round");
        overlayG.appendChild(pl);
      }
    } else if (n.arrow_pt?.from && n.arrow_pt?.to) {
      const [x1, y1] = n.arrow_pt.from;
      const [x2, y2] = n.arrow_pt.to;
      const ln = document.createElementNS(svgNs, "line");
      ln.setAttribute("x1", String(x1));
      ln.setAttribute("y1", String(y1));
      ln.setAttribute("x2", String(x2));
      ln.setAttribute("y2", String(y2));
      ln.setAttribute("stroke", "#dc2626");
      ln.setAttribute("stroke-width", String(swBase * 1.55));
      ln.setAttribute("stroke-linecap", "round");
      overlayG.appendChild(ln);
      const ang = Math.atan2(y2 - y1, x2 - x1);
      const hl = Math.max(6, state.view.w / 45);
      const ah = document.createElementNS(svgNs, "polygon");
      const p1 = `${x2},${y2}`;
      const p2 = `${x2 - hl * Math.cos(ang - 0.42)},${y2 - hl * Math.sin(ang - 0.42)}`;
      const p3 = `${x2 - hl * Math.cos(ang + 0.42)},${y2 - hl * Math.sin(ang + 0.42)}`;
      ah.setAttribute("points", `${p1} ${p2} ${p3}`);
      ah.setAttribute("fill", "#dc2626");
      overlayG.appendChild(ah);
    } else if (Array.isArray(bb) && bb.length === 4) {
      const rx = Math.min(bb[0], bb[2]);
      const ry = Math.min(bb[1], bb[3]);
      const rw = Math.max(8, Math.abs(bb[2] - bb[0]));
      const rh = Math.max(8, Math.abs(bb[3] - bb[1]));
      const rect = document.createElementNS(svgNs, "rect");
      rect.setAttribute("x", String(rx));
      rect.setAttribute("y", String(ry));
      rect.setAttribute("width", String(rw));
      rect.setAttribute("height", String(rh));
      rect.setAttribute("fill", "rgba(239, 68, 68, 0.08)");
      rect.setAttribute("stroke", "#ef4444");
      rect.setAttribute("stroke-width", String(swBase));
      rect.setAttribute("stroke-dasharray", `${Math.max(3, state.view.w / 90)} ${Math.max(2, state.view.w / 140)}`);
      rect.setAttribute("rx", "3");
      overlayG.appendChild(rect);
    }

    if (Array.isArray(bb) && bb.length === 4) {
      const bx = Math.min(bb[0], bb[2]);
      const by = Math.min(bb[1], bb[3]);
      const rBadge = Math.max(6.5, state.view.w / 52);
      const badge = document.createElementNS(svgNs, "circle");
      badge.setAttribute("cx", String(bx));
      badge.setAttribute("cy", String(by));
      badge.setAttribute("r", String(rBadge));
      badge.setAttribute("fill", "#dc2626");
      overlayG.appendChild(badge);
      const txt = document.createElementNS(svgNs, "text");
      txt.setAttribute("x", String(bx));
      txt.setAttribute("y", String(by + rBadge * 0.36));
      txt.setAttribute("text-anchor", "middle");
      txt.setAttribute("fill", "#ffffff");
      txt.setAttribute("font-size", String(rBadge * 1.15));
      txt.setAttribute("font-weight", "700");
      txt.setAttribute("font-family", "sans-serif");
      txt.textContent = String(idx + 1);
      overlayG.appendChild(txt);
    }
  });

  // Live rubber-band preview while drawing in red-pen mode
  if (state.pendingBoxPt) {
    const [x0, y0, x1, y1] = state.pendingBoxPt;
    const dr = document.createElementNS(svgNs, "rect");
    dr.setAttribute("x", String(Math.min(x0, x1)));
    dr.setAttribute("y", String(Math.min(y0, y1)));
    dr.setAttribute("width", String(Math.max(2, Math.abs(x1 - x0))));
    dr.setAttribute("height", String(Math.max(2, Math.abs(y1 - y0))));
    dr.setAttribute("fill", "rgba(220, 38, 38, 0.14)");
    dr.setAttribute("stroke", "#dc2626");
    dr.setAttribute("stroke-width", String(swBase * 1.2));
    dr.setAttribute("rx", "3");
    overlayG.appendChild(dr);
  }
  if (state.pendingStrokesPt?.length) {
    for (const st of state.pendingStrokesPt) {
      if (st.length < 2) continue;
      const pl = document.createElementNS(svgNs, "polyline");
      pl.setAttribute("points", st.map((p) => `${p[0]},${p[1]}`).join(" "));
      pl.setAttribute("fill", "none");
      pl.setAttribute("stroke", "#dc2626");
      pl.setAttribute("stroke-width", String(swBase * 1.5));
      pl.setAttribute("stroke-linecap", "round");
      pl.setAttribute("stroke-linejoin", "round");
      overlayG.appendChild(pl);
    }
  }
  if (state.pendingArrowPt?.from && state.pendingArrowPt?.to) {
    const [x1, y1] = state.pendingArrowPt.from;
    const [x2, y2] = state.pendingArrowPt.to;
    const ln = document.createElementNS(svgNs, "line");
    ln.setAttribute("x1", String(x1));
    ln.setAttribute("y1", String(y1));
    ln.setAttribute("x2", String(x2));
    ln.setAttribute("y2", String(y2));
    ln.setAttribute("stroke", "#dc2626");
    ln.setAttribute("stroke-width", String(swBase * 1.6));
    ln.setAttribute("stroke-linecap", "round");
    overlayG.appendChild(ln);
    const ang = Math.atan2(y2 - y1, x2 - x1);
    const hl = Math.max(6, state.view.w / 45);
    const ah = document.createElementNS(svgNs, "polygon");
    ah.setAttribute(
      "points",
      `${x2},${y2} ${x2 - hl * Math.cos(ang - 0.42)},${y2 - hl * Math.sin(ang - 0.42)} ${x2 - hl * Math.cos(ang + 0.42)},${y2 - hl * Math.sin(ang + 0.42)}`
    );
    ah.setAttribute("fill", "#dc2626");
    overlayG.appendChild(ah);
  }

  rootSvg.appendChild(overlayG);
  stage.innerHTML = "";
  stage.appendChild(rootSvg);
}

function updateViewBoxOnly() {
  const svg = $("liveSvg");
  if (!svg) return;
  svg.setAttribute("viewBox", `${state.view.x} ${state.view.y} ${state.view.w} ${state.view.h}`);
}

function renderNotesBar() {
  const openNotes = (state.reviewNotes || []).filter((n) => n.status === "open");
  if (!openNotes.length) {
    el.notesWrap.style.display = "none";
    el.notesList.innerHTML = "";
    return;
  }
  el.notesWrap.style.display = "block";
  el.notesCount.textContent = `待处理红笔 (${openNotes.length})`;
  el.notesList.innerHTML = openNotes
    .map(
      (n, idx) => `
      <div class="note-item">
        <span class="note-idx">${idx + 1}</span>
        <span class="note-text" title="${escapeHtml(n.instruction)}">${escapeHtml(n.instruction)}</span>
        <button class="icon-mini" data-action="resolve" data-id="${escapeHtml(n.id)}" title="标为已处理">✓</button>
        <button class="icon-mini" data-action="delete" data-id="${escapeHtml(n.id)}" title="删除">×</button>
      </div>`
    )
    .join("");
}

function renderValenceAlert() {
  if (!state.valenceErrors?.length) {
    el.valenceBar.style.display = "none";
    return;
  }
  el.valenceBar.style.display = "flex";
  el.valenceBar.textContent = `化合价提醒：${state.valenceErrors[0].message || "请检查原子价态"}（共 ${state.valenceErrors.length} 处）`;
}

function renderContextBadges() {
  if (!el.ctxBadges) return;
  const list = state.contextBadges || [];
  if (!list.length) {
    el.ctxBadges.classList.remove("show");
    el.ctxBadges.innerHTML = "";
    return;
  }
  el.ctxBadges.classList.add("show");
  el.ctxBadges.innerHTML = list
    .map(
      (b) =>
        `<span class="ctx-chip" data-kind="${escapeHtml(b.kind)}" data-tone="${escapeHtml(b.tone)}">${escapeHtml(b.label)}</span>`
    )
    .join("");
}

function renderProposalsBar() {
  const bar = $("proposalBar");
  if (!bar) return;
  const list = (state.pendingProposals || []).filter((p) => (p.status || "pending") === "pending");
  if (!list.length) {
    bar.style.display = "none";
    bar.innerHTML = "";
    return;
  }
  bar.style.display = "flex";
  bar.innerHTML =
    `<span style="font-weight:600;">画布预演待确认：</span>` +
    list
      .map(
        (p) =>
          `<button class="btn primary" style="height:22px;padding:0 8px;font-size:11px;background:#15803d;border-color:#15803d;" data-acc-prop="${escapeHtml(p.id)}">✓ 确认 ${escapeHtml(p.badge || "A")}: ${escapeHtml(p.title || "")}</button>` +
          `<button class="btn" style="height:22px;padding:0 6px;font-size:11px;" data-rej-prop="${escapeHtml(p.id)}">×</button>`
      )
      .join("");
}

function stopDemoPlay() {
  if (state.demoPlayTimer) {
    clearInterval(state.demoPlayTimer);
    state.demoPlayTimer = null;
  }
  if (el.btnDemoPlay) el.btnDemoPlay.textContent = "▶ 播放";
}

function setDemoStep(stepVal) {
  const maxS = Math.max(0, Number(state.demoMaxStep || 0));
  state.demoStep = Math.max(0, Math.min(maxS, Number(stepVal || 0)));
  renderSvgStage();
  renderDemoBar();
}

function renderDemoBar() {
  if (!el.demoBar) return;
  const maxS = Number(state.demoMaxStep || 0);
  if (maxS <= 0) {
    el.demoBar.classList.remove("show");
    return;
  }
  el.demoBar.classList.add("show");
  const steps = Array.isArray(state.demoStory?.steps) ? state.demoStory.steps : [];
  const cur = Number(state.demoStep || 0);
  if (cur <= 0) {
    const titles = steps.map((s) => s.title || `第${s.step}步`).join(" → ");
    el.demoCaption.textContent = titles
      ? `全览模式（共 ${maxS} 步）：${titles}`
      : `当前图纸含 ${maxS} 步机理演示，点击「下一步 ▶」或「▶ 播放」逐步观看`;
    el.demoStepPill.textContent = `全部 (${maxS} 步)`;
  } else {
    const hit = steps.find((s) => Number(s.step) === cur);
    const ttl = hit?.title || `第 ${cur} 步`;
    const exp = (hit?.explanation || "").trim();
    el.demoCaption.textContent = exp ? `【第 ${cur}/${maxS} 步 · ${ttl}】 ${exp}` : `【第 ${cur}/${maxS} 步 · ${ttl}】`;
    el.demoStepPill.textContent = `第 ${cur} / ${maxS} 步`;
  }
}

function renderAll() {
  renderDocSelect();
  renderSvgStage();
  renderDemoBar();
  renderNotesBar();
  renderValenceAlert();
  renderContextBadges();
  renderProposalsBar();
  el.btnRedpen.dataset.active = state.mode === "redpen" ? "1" : "0";
  el.stageWrap.dataset.mode = state.mode;
  if (el.rpModeBar) el.rpModeBar.classList.toggle("show", state.mode === "redpen");
  if (el.diffBar) el.diffBar.classList.toggle("show", Boolean(state.hasAiCheckpoint && state.aiDiff?.changed_count > 0));
  if (el.btnDiffHold) el.btnDiffHold.dataset.on = state.showGhostDiff ? "1" : "0";
}

function clientToSvgPt(clientX, clientY) {
  const svg = $("liveSvg");
  if (!svg) return null;
  const pt = svg.createSVGPoint();
  pt.x = clientX;
  pt.y = clientY;
  const ctm = svg.getScreenCTM();
  if (!ctm) return null;
  const p = pt.matrixTransform(ctm.inverse());
  return { x: p.x, y: p.y };
}

function ptToBboxBl(boxPt) {
  const [x0, y0, x1, y1] = boxPt;
  const bl = state.bondLengthPt || 14.4;
  return [
    Number(((Math.min(x0, x1) - state.offsetXPt) / bl).toFixed(3)),
    Number(((Math.min(y0, y1) - state.offsetYPt) / bl).toFixed(3)),
    Number(((Math.max(x0, x1) - state.offsetXPt) / bl).toFixed(3)),
    Number(((Math.max(y0, y1) - state.offsetYPt) / bl).toFixed(3)),
  ];
}

function buildFeedbackMessage(userText) {
  const openNotes = (state.reviewNotes || []).filter((n) => n.status === "open");
  const lines = [];
  if (userText) {
    lines.push(userText);
  }
  if (openNotes.length > 0) {
    const summary = openNotes.map((n, i) => `${i + 1}. ${n.instruction}`).join("；");
    lines.push(`当前 ChemSmith 画板上有 ${openNotes.length} 处红笔批注：${summary}。`);
  }
  if (state.doc) {
    lines.push(`请针对当前图纸（${state.doc}）运行 cs inspect --doc "${state.doc}" 查看坐标与红笔框并直接修改更新。`);
  }
  return lines.join("\n");
}

async function sendToCurrentAi(text) {
  const msg = String(text || "").trim();
  if (!msg) return false;
  if (state.canSend) {
    try {
      const r = await app.sendMessage({
        role: "user",
        content: [{ type: "text", text: msg }],
      });
      if (r?.isError) {
        showToast("当前对话暂时无法接收消息，已尝试复制指令", "warn");
        await copyFallback(msg);
        return false;
      }
      showToast("已直接发给当前 AI", "ok");
      return true;
    } catch {
      await copyFallback(msg);
      showToast("未能直发，已复制到剪贴板，去聊天窗 Ctrl+V 即可", "warn");
      return false;
    }
  }
  await copyFallback(msg);
  showToast("已复制指令，切到聊天窗 Ctrl+V 回车即可", "ok");
  return false;
}

async function copyFallback(text) {
  try {
    await navigator.clipboard.writeText(text);
  } catch {
    const ta = document.createElement("textarea");
    ta.value = text;
    document.body.appendChild(ta);
    ta.select();
    document.execCommand("copy");
    ta.remove();
  }
}

async function attachModelContext() {
  if (!state.canAttachCtx || !state.doc) return;
  const openNotes = (state.reviewNotes || []).filter((n) => n.status === "open");
  const noteText = openNotes.length
    ? `；包含 ${openNotes.length} 处未处理红笔：${openNotes.map((n) => n.instruction).join(" / ")}`
    : "";
  const ctxText = `当前正在查看 ChemSmith 图纸：${state.displayName}（路径：${state.doc}，共 ${state.itemCount} 个对象${noteText}）。`;
  try {
    await app.updateModelContext({
      content: [{ type: "text", text: ctxText }],
    });
    showToast("已附为下句对话的上下文", "ok");
  } catch {
    showToast("附着上下文失败", "warn");
  }
}

async function submitPendingRedpen({ alsoSend = false } = {}) {
  const text = (el.redpenInput.value || "").trim();
  const hasGeom = Boolean(state.pendingBoxPt || state.pendingStrokesPt?.length || state.pendingArrowPt);
  if (!text || !hasGeom || !state.doc) {
    el.redpenPopover.style.display = "none";
    state.pendingBoxPt = null;
    state.pendingStrokesPt = null;
    state.pendingArrowPt = null;
    renderSvgStage();
    return;
  }
  const bl = state.bondLengthPt || 14.4;
  const args = {
    doc: state.doc,
    instruction: text,
    kind: state.redpenKind,
  };
  if (state.redpenKind === "freehand" && state.pendingStrokesPt?.length) {
    args.strokes_bl = state.pendingStrokesPt.map((st) =>
      st.map((p) => [
        Number(((p[0] - state.offsetXPt) / bl).toFixed(3)),
        Number(((p[1] - state.offsetYPt) / bl).toFixed(3)),
      ])
    );
  } else if (state.redpenKind === "arrow" && state.pendingArrowPt) {
    args.arrow_bl = {
      from: [
        Number(((state.pendingArrowPt.from[0] - state.offsetXPt) / bl).toFixed(3)),
        Number(((state.pendingArrowPt.from[1] - state.offsetYPt) / bl).toFixed(3)),
      ],
      to: [
        Number(((state.pendingArrowPt.to[0] - state.offsetXPt) / bl).toFixed(3)),
        Number(((state.pendingArrowPt.to[1] - state.offsetYPt) / bl).toFixed(3)),
      ],
    };
  } else if (state.pendingBoxPt) {
    args.bbox_bl = ptToBboxBl(state.pendingBoxPt);
  }
  el.redpenPopover.style.display = "none";
  state.pendingBoxPt = null;
  state.pendingStrokesPt = null;
  state.pendingArrowPt = null;
  el.redpenInput.value = "";

  const res = await rpc("add_note", args);
  if (res?.ok) {
    applyPayload(res);
    showToast("已记下硫酸纸批注（不会影响正式配色）", "ok");
    if (alsoSend) {
      await sendToCurrentAi(buildFeedbackMessage(""));
    }
  } else {
    showToast(res?.error || "记录红笔失败", "warn");
  }
}

async function pollLoopOnce() {
  if (state.polling) return;
  state.polling = true;
  try {
    const caps = ["ui.sidePane"];
    if (state.canSend) caps.push("chat.sendMessage");
    if (state.canAttachCtx) caps.push("chat.attachContext");

    const res = await rpc("poll", {
      shell_id: shellId,
      host_name: "Antigravity",
      host_id: "antigravity",
      session_label: state.canSend ? "当前会话" : "画板视图",
      capabilities: caps,
      doc: state.doc || undefined,
      last_mtime_ns: state.mtimeNs,
    });
    if (!res?.ok) return;

    if (res.changed && res.snapshot) {
      applyPayload(res.snapshot, { fit: !state.svgText });
    } else if (Array.isArray(res.recent_docs)) {
      state.recentDocs = res.recent_docs;
      renderDocSelect();
    }

    // Relay zero-switch outbox messages sent from the standalone Qt6 big window
    if (state.canSend && Array.isArray(res.outbox) && res.outbox.length > 0) {
      for (const msg of res.outbox) {
        if (!msg?.id || !msg?.text) continue;
        try {
          const r = await app.sendMessage({
            role: "user",
            content: [{ type: "text", text: msg.text }],
          });
          const status = r?.isError ? "failed" : "delivered";
          await rpc("ack_outbox", {
            shell_id: shellId,
            msg_id: msg.id,
            status,
            error: r?.isError ? "host rejected message" : "",
          });
          if (status === "delivered") {
            showToast("已将大窗指令直接送进当前对话", "ok");
          }
        } catch (err) {
          await rpc("ack_outbox", {
            shell_id: shellId,
            msg_id: msg.id,
            status: "failed",
            error: String(err?.message || err || "sendMessage failed"),
          });
        }
      }
    }
  } catch {
    // Keep polling resilient across transient host pauses
  } finally {
    state.polling = false;
  }
}

function startPolling() {
  if (state.pollTimer) clearInterval(state.pollTimer);
  pollLoopOnce();
  state.pollTimer = setInterval(pollLoopOnce, 1200);
}

function wireEvents() {
  el.docSelect.addEventListener("change", async () => {
    const target = el.docSelect.value;
    if (!target) return;
    const res = await rpc("snapshot", { doc: target });
    if (res?.ok) applyPayload(res, { fit: true });
  });

  el.btnRedpen.addEventListener("click", () => {
    state.mode = state.mode === "redpen" ? "pan" : "redpen";
    state.pendingBoxPt = null;
    state.pendingStrokesPt = null;
    state.pendingArrowPt = null;
    el.redpenPopover.style.display = "none";
    renderAll();
    if (state.mode === "redpen") {
      showToast("红笔硫酸纸已开启：支持框选、自由画笔和草图箭头");
    }
  });

  el.rpModeBar.addEventListener("click", (ev) => {
    const b = ev.target.closest("button[data-rp]");
    if (!b) return;
    state.redpenKind = b.dataset.rp;
    for (const btn of el.rpModeBar.querySelectorAll("button[data-rp]")) {
      btn.dataset.on = btn.dataset.rp === state.redpenKind ? "1" : "0";
    }
  });

  el.btnDiffHold.addEventListener("pointerdown", () => {
    state.showGhostDiff = true;
    renderAll();
  });
  const endGhostHold = () => {
    if (!state.showGhostDiff) return;
    state.showGhostDiff = false;
    renderAll();
  };
  el.btnDiffHold.addEventListener("pointerup", endGhostHold);
  el.btnDiffHold.addEventListener("pointerleave", endGhostHold);

  el.btnRevertAi.addEventListener("click", async () => {
    const res = await rpc("revert_ai", { doc: state.doc });
    if (res?.ok) {
      state.showGhostDiff = false;
      applyPayload(res);
      showToast("已一键撤回本轮 AI 改动", "ok");
    } else {
      showToast(res?.error || "暂无可撤回记录", "warn");
    }
  });

  const propBar = $("proposalBar");
  if (propBar) {
    propBar.addEventListener("click", async (ev) => {
      const accBtn = ev.target.closest("button[data-acc-prop]");
      const rejBtn = ev.target.closest("button[data-rej-prop]");
      if (accBtn) {
        const r = await rpc("accept_proposal", { doc: state.doc, proposal_id: accBtn.dataset.accProp });
        if (r?.ok) {
          const snap = await rpc("snapshot", { doc: state.doc });
          if (snap?.ok) applyPayload(snap, { fit: false });
          showToast("✓ 已确认画布预演并落墨", "ok");
        }
      } else if (rejBtn) {
        const r = await rpc("reject_proposal", { doc: state.doc, proposal_id: rejBtn.dataset.rejProp });
        if (r?.ok) {
          const snap = await rpc("snapshot", { doc: state.doc });
          if (snap?.ok) applyPayload(snap, { fit: false });
          showToast("已忽略该候选预演");
        }
      }
    });
  }

  el.ctxBadges.addEventListener("click", (ev) => {
    const chip = ev.target.closest('[data-kind="audit"]');
    if (!chip) return;
    const issues = state.physicalFacts?.issues || [];
    if (issues.length) {
      showToast(issues.slice(0, 2).map((i) => i.message).join("；"), "warn", 4500);
    }
  });

  el.btnDesktop.addEventListener("click", async () => {
    const res = await rpc("open_desktop", { doc: state.doc || undefined });
    if (res?.ok) {
      showToast("正在打开桌面大窗精修，大窗点「直接发给 Antigravity」可免切换直达", "ok", 3400);
    } else {
      showToast(res?.error || "打开桌面大窗失败", "warn");
    }
  });

  el.btnMore.addEventListener("click", (ev) => {
    ev.stopPropagation();
    el.moreMenu.classList.toggle("open");
  });
  document.addEventListener("click", () => el.moreMenu.classList.remove("open"));

  el.moreMenu.addEventListener("click", async (ev) => {
    const btn = ev.target.closest("button[data-cmd]");
    if (!btn) return;
    el.moreMenu.classList.remove("open");
    const cmd = btn.dataset.cmd;
    if (cmd === "fit") {
      state.view = computeFitViewBox();
      updateViewBoxOnly();
    } else if (cmd === "refresh") {
      const res = await rpc("snapshot", { doc: state.doc || undefined });
      if (res?.ok) {
        applyPayload(res, { fit: false });
        showToast("已刷新当前图纸");
      }
    } else if (cmd === "clean") {
      const res = await rpc("clean", { doc: state.doc });
      if (res?.ok) {
        applyPayload(res);
        showToast(res.summary || "已完成保真结构规整", "ok");
      } else {
        showToast(res?.error || "规整失败", "warn");
      }
    } else if (cmd === "reflow") {
      const res = await rpc("reflow", { doc: state.doc, respect_locked: true });
      if (res?.ok) {
        const snap = await rpc("snapshot", { doc: state.doc });
        if (snap?.ok) applyPayload(snap, { fit: false });
        showToast(`已完成自动避障（调整 ${res.moved_count || 0} 个元素）`, "ok");
      } else {
        showToast(res?.error || "自动避障失败", "warn");
      }
    } else if (cmd === "export") {
      const res = await rpc("export", { doc: state.doc });
      if (res?.ok) {
        showToast(`已导出到图纸同目录：${res.exported_summary || "CDX / PNG / SVG"}`, "ok", 3500);
      } else {
        showToast(res?.error || "导出失败", "warn");
      }
    } else if (cmd === "chemdraw") {
      const res = await rpc("open_chemdraw", { doc: state.doc });
      if (res?.ok) {
        showToast("已调用本地 ChemDraw 打开当前图纸", "ok");
      } else {
        showToast(res?.error || "未检测到本机 ChemDraw", "warn");
      }
    }
  });

  // Canvas zoom / pan / redpen draw
  el.stageWrap.addEventListener(
    "wheel",
    (ev) => {
      if (!$("liveSvg")) return;
      ev.preventDefault();
      const pt = clientToSvgPt(ev.clientX, ev.clientY);
      if (!pt) return;
      const factor = ev.deltaY > 0 ? 1.14 : 1 / 1.14;
      const nw = Math.max(40, Math.min(8000, state.view.w * factor));
      const nh = Math.max(30, Math.min(8000, state.view.h * factor));
      const ratioX = (pt.x - state.view.x) / state.view.w;
      const ratioY = (pt.y - state.view.y) / state.view.h;
      state.view = {
        x: pt.x - ratioX * nw,
        y: pt.y - ratioY * nh,
        w: nw,
        h: nh,
      };
      updateViewBoxOnly();
    },
    { passive: false }
  );

  el.stageWrap.addEventListener("dblclick", () => {
    if (state.mode === "pan") {
      state.view = computeFitViewBox();
      updateViewBoxOnly();
    }
  });

  el.stageWrap.addEventListener("pointerdown", (ev) => {
    if (ev.button !== 0 || !$("liveSvg")) return;
    if (ev.target.closest("#redpenPopover") || ev.target.closest(".float-pill")) return;
    const pt = clientToSvgPt(ev.clientX, ev.clientY);
    if (!pt) return;
    el.stageWrap.setPointerCapture(ev.pointerId);
    if (state.mode === "redpen") {
      el.redpenPopover.style.display = "none";
      state.pendingBoxPt = null;
      state.pendingStrokesPt = null;
      state.pendingArrowPt = null;
      if (state.redpenKind === "freehand") {
        state.drag = { kind: "freehand" };
        state.pendingStrokesPt = [[[pt.x, pt.y]]];
      } else if (state.redpenKind === "arrow") {
        state.drag = { kind: "arrow", startPt: pt };
        state.pendingArrowPt = { from: [pt.x, pt.y], to: [pt.x, pt.y] };
      } else {
        state.drag = { kind: "redpen", startPt: pt };
        state.pendingBoxPt = [pt.x, pt.y, pt.x, pt.y];
      }
    } else {
      state.drag = {
        kind: "pan",
        startClientX: ev.clientX,
        startClientY: ev.clientY,
        startView: { ...state.view },
      };
    }
  });

  el.stageWrap.addEventListener("pointermove", (ev) => {
    if (!state.drag) return;
    if (state.drag.kind === "pan") {
      const rect = el.stageWrap.getBoundingClientRect();
      if (!rect.width || !rect.height) return;
      const scale = Math.max(state.drag.startView.w / rect.width, state.drag.startView.h / rect.height);
      const dx = (ev.clientX - state.drag.startClientX) * scale;
      const dy = (ev.clientY - state.drag.startClientY) * scale;
      state.view.x = state.drag.startView.x - dx;
      state.view.y = state.drag.startView.y - dy;
      updateViewBoxOnly();
    } else if (state.drag.kind === "redpen") {
      const pt = clientToSvgPt(ev.clientX, ev.clientY);
      if (!pt) return;
      state.pendingBoxPt = [state.drag.startPt.x, state.drag.startPt.y, pt.x, pt.y];
      renderSvgStage();
    } else if (state.drag.kind === "freehand" && state.pendingStrokesPt?.length) {
      const pt = clientToSvgPt(ev.clientX, ev.clientY);
      if (!pt) return;
      const cur = state.pendingStrokesPt[0];
      const last = cur[cur.length - 1];
      if (!last || Math.hypot(pt.x - last[0], pt.y - last[1]) >= 2.2) {
        cur.push([pt.x, pt.y]);
        renderSvgStage();
      }
    } else if (state.drag.kind === "arrow") {
      const pt = clientToSvgPt(ev.clientX, ev.clientY);
      if (!pt) return;
      state.pendingArrowPt = { from: [state.drag.startPt.x, state.drag.startPt.y], to: [pt.x, pt.y] };
      renderSvgStage();
    }
  });

  el.stageWrap.addEventListener("pointerup", () => {
    if (!state.drag) return;
    const kind = state.drag.kind;
    state.drag = null;
    if (kind === "redpen" && state.pendingBoxPt) {
      const [x0, y0, x1, y1] = state.pendingBoxPt;
      if (Math.hypot(x1 - x0, y1 - y0) < 4) {
        const pad = (state.bondLengthPt || 14.4) * 0.9;
        state.pendingBoxPt = [x0 - pad, y0 - pad, x0 + pad, y0 + pad];
      }
      renderSvgStage();
      el.redpenPopover.style.display = "flex";
      el.redpenInput.value = "";
      el.redpenInput.focus();
    } else if ((kind === "freehand" && state.pendingStrokesPt?.[0]?.length >= 2) || (kind === "arrow" && state.pendingArrowPt)) {
      renderSvgStage();
      el.redpenPopover.style.display = "flex";
      el.redpenInput.value = "";
      el.redpenInput.focus();
    }
  });

  el.btnRpSave.addEventListener("click", () => submitPendingRedpen({ alsoSend: false }));
  el.btnRpSend.addEventListener("click", () => submitPendingRedpen({ alsoSend: true }));
  el.btnRpCancel.addEventListener("click", () => {
    el.redpenPopover.style.display = "none";
    state.pendingBoxPt = null;
    state.pendingStrokesPt = null;
    state.pendingArrowPt = null;
    renderSvgStage();
  });
  el.redpenInput.addEventListener("keydown", (ev) => {
    if (ev.key === "Enter") {
      ev.preventDefault();
      submitPendingRedpen({ alsoSend: state.canSend });
    } else if (ev.key === "Escape") {
      el.redpenPopover.style.display = "none";
      state.pendingBoxPt = null;
      renderSvgStage();
    }
  });

  // Notes actions
  el.notesList.addEventListener("click", async (ev) => {
    const btn = ev.target.closest("button[data-action]");
    if (!btn) return;
    const act = btn.dataset.action;
    const nid = btn.dataset.id;
    const res = await rpc(act === "resolve" ? "resolve_note" : "delete_note", {
      doc: state.doc,
      note_id: nid,
    });
    if (res?.ok) applyPayload(res);
  });

  // Composer send / attach
  el.btnSend.addEventListener("click", async () => {
    const text = (el.msgInput.value || "").trim();
    const openCount = (state.reviewNotes || []).filter((n) => n.status === "open").length;
    if (!text && openCount === 0) {
      showToast("请先输入修改意见，或在图上用红笔圈出位置");
      el.msgInput.focus();
      return;
    }
    const payload = buildFeedbackMessage(text);
    const ok = await sendToCurrentAi(payload);
    if (ok || !state.canSend) {
      el.msgInput.value = "";
    }
  });

  el.msgInput.addEventListener("keydown", (ev) => {
    if (ev.key === "Enter" && !ev.shiftKey) {
      ev.preventDefault();
      el.btnSend.click();
    }
  });

  el.btnAttach.addEventListener("click", attachModelContext);

  // Mechanism step-by-step playback controls
  if (el.btnDemoPrev) {
    el.btnDemoPrev.addEventListener("click", () => {
      stopDemoPlay();
      const maxS = Math.max(1, Number(state.demoMaxStep || 1));
      const nxt = state.demoStep <= 1 ? maxS : state.demoStep - 1;
      setDemoStep(nxt);
    });
  }
  if (el.btnDemoNext) {
    el.btnDemoNext.addEventListener("click", () => {
      stopDemoPlay();
      const maxS = Math.max(1, Number(state.demoMaxStep || 1));
      const nxt = state.demoStep <= 0 || state.demoStep >= maxS ? 1 : state.demoStep + 1;
      setDemoStep(nxt);
    });
  }
  if (el.btnDemoAll) {
    el.btnDemoAll.addEventListener("click", () => {
      stopDemoPlay();
      setDemoStep(0);
    });
  }
  if (el.btnDemoPlay) {
    el.btnDemoPlay.addEventListener("click", () => {
      if (state.demoPlayTimer) {
        stopDemoPlay();
        return;
      }
      const maxS = Math.max(1, Number(state.demoMaxStep || 1));
      if (state.demoStep <= 0 || state.demoStep >= maxS) setDemoStep(1);
      el.btnDemoPlay.textContent = "⏸ 暂停";
      state.demoPlayTimer = setInterval(() => {
        if (state.demoStep >= maxS) {
          stopDemoPlay();
          return;
        }
        setDemoStep(state.demoStep + 1);
      }, 2400);
    });
  }
}

// Register all lifecycle handlers BEFORE app.connect()
app.onhostcontextchanged = (ctx) => applyHostStyling(ctx);

app.ontoolinput = () => {};

app.ontoolresult = (result) => {
  const payload = parseRpcPayload(result);
  if (payload?.ok) {
    applyPayload(payload, { fit: true });
  }
};

app.ontoolcancelled = () => {
  showToast("操作已取消");
};

app.onteardown = async () => {
  if (state.pollTimer) clearInterval(state.pollTimer);
  try {
    await rpc("unregister_shell", { shell_id: shellId });
  } catch {
    // Ignore teardown network errors
  }
  return {};
};

async function bootstrap() {
  el.docSelect = $("docSelect");
  el.connBadge = $("connBadge");
  el.btnRedpen = $("btnRedpen");
  el.btnDesktop = $("btnDesktop");
  el.btnMore = $("btnMore");
  el.moreMenu = $("moreMenu");
  el.stageWrap = $("stageWrap");
  el.stage = $("stage");
  el.emptyHint = $("emptyHint");
  el.valenceBar = $("valenceBar");
  el.redpenPopover = $("redpenPopover");
  el.redpenInput = $("redpenInput");
  el.btnRpSave = $("btnRpSave");
  el.btnRpSend = $("btnRpSend");
  el.btnRpCancel = $("btnRpCancel");
  el.rpModeBar = $("rpModeBar");
  el.diffBar = $("diffBar");
  el.btnDiffHold = $("btnDiffHold");
  el.btnRevertAi = $("btnRevertAi");
  el.ctxBadges = $("ctxBadges");
  el.notesWrap = $("notesWrap");
  el.notesCount = $("notesCount");
  el.notesList = $("notesList");
  el.msgInput = $("msgInput");
  el.btnSend = $("btnSend");
  el.btnAttach = $("btnAttach");
  el.demoBar = $("demoBar");
  el.demoCaption = $("demoCaption");
  el.btnDemoPrev = $("btnDemoPrev");
  el.btnDemoNext = $("btnDemoNext");
  el.btnDemoPlay = $("btnDemoPlay");
  el.btnDemoAll = $("btnDemoAll");
  el.demoStepPill = $("demoStepPill");
  el.toast = $("toast");

  wireEvents();
  await app.connect();
  applyHostStyling(app.getHostContext());
  refreshCapabilities();

  // Pull initial latest doc right away in case aux_pane opened with empty tool result
  if (!state.doc) {
    const res = await rpc("snapshot", {});
    if (res?.ok) applyPayload(res, { fit: true });
  }
  startPolling();
}

bootstrap().catch((err) => {
  console.error("ChemSmith MCP App bootstrap error:", err);
});
