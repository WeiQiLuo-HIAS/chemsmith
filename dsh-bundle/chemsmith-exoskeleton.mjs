import { existsSync, readFileSync, writeFileSync, copyFileSync, mkdirSync } from "node:fs";
import { join, dirname, resolve, basename, relative } from "node:path";
import { execFile } from "node:child_process";

const MAX_IMAGE_BYTES = 8 * 1024 * 1024;
let chassisRef = null;
let envHomeDir = "";

export function resolvePythonBin(homeDir) {
  const envPy = process.env.CHEMSMITH_PYTHON?.trim();
  if (envPy) return envPy;
  if (homeDir) {
    const venvPy = process.platform === "win32"
      ? join(dirname(homeDir), "chemsmith", "venv", "Scripts", "python.exe")
      : join(dirname(homeDir), "chemsmith", "venv", "bin", "python");
    if (existsSync(venvPy)) return venvPy;
  }
  return process.platform === "win32" ? "python" : "python3";
}

function escapeHtml(value) {
  return String(value ?? "")
    .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;").replace(/'/g, "&#39;");
}

function runVerify(pythonBin, absCdxml, cwd) {
  return new Promise((done) => {
    execFile(pythonBin, ["-X", "utf8", "-m", "chemsmith", "verify", absCdxml, "--json"], { cwd, timeout: 30000, maxBuffer: 4 * 1024 * 1024 }, (error, stdout, stderr) => {
      done({ error, stdout: String(stdout || ""), stderr: String(stderr || "") });
    });
  });
}

function formatGateStatus(gate, emptyLabel) {
  if (gate == null) return emptyLabel;
  if (Array.isArray(gate)) return gate.every((g) => Boolean(g?.ok)) ? `PASS (${gate.length})` : "FAIL";
  return gate.ok ? "PASS" : "FAIL";
}

function localIsoDate() {
  const d = new Date();
  return `${d.getFullYear()}-${String(d.getMonth() + 1).padStart(2, "0")}-${String(d.getDate()).padStart(2, "0")}`;
}

function sanitizeExpId(raw) {
  const cleaned = String(raw ?? "").trim().replace(/[^A-Za-z0-9_-]+/g, "_").replace(/^_+|_+$/g, "");
  return (!cleaned || cleaned === "." || cleaned === "..") ? "" : cleaned;
}

function wrapPreviewHtml(title, extraCss, bodyHtml) {
  const baseCss = [
    "body{font-family:system-ui,-apple-system,sans-serif;margin:24px;background:#f8fafc;color:#0f172a;}",
    ".card{max-width:980px;margin:0 auto;background:#fff;border:1px solid #e2e8f0;border-radius:12px;padding:20px;}",
    ".figure{margin:16px 0;padding:12px;border:1px solid #e2e8f0;border-radius:8px;text-align:center;background:#fff;}",
    ".figure img{max-width:100%;height:auto;}.meta{font-size:13px;color:#475569;word-break:break-all;}",
    extraCss || "",
  ].join("");
  return `<!doctype html>\n<html lang="en"><head><meta charset="utf-8" /><title>${escapeHtml(title)}</title><style>${baseCss}</style></head><body><div class="card">${bodyHtml}</div></body></html>\n`;
}

function buildPreviewHtml({ label, absCdxml, absPng, absSvg, pngName, svgName, verifyResult }) {
  const overall = verifyResult?.ok ? "PASS" : "FAIL";
  const g1 = formatGateStatus(verifyResult?.gate1, "N/A (not requested)");
  const g2 = formatGateStatus(verifyResult?.gate2, "N/A");
  const g2Errs = Array.isArray(verifyResult?.gate2?.errors) ? verifyResult.gate2.errors.length : 0;
  const imgSrc = pngName || svgName || "";
  const mediaHtml = imgSrc
    ? `<div class="figure"><img src="./${escapeHtml(imgSrc)}" alt="${escapeHtml(label)}" /></div>`
    : `<p class="muted">No PNG or SVG preview file found next to CDXML.</p>`;
  const svgLink = svgName ? `<p><strong>SVG:</strong> <a href="./${escapeHtml(svgName)}" target="_blank" rel="noopener">${escapeHtml(absSvg)}</a></p>` : "";
  const css = ".badges{display:flex;gap:10px;flex-wrap:wrap;margin:12px 0;}.badge{padding:4px 10px;border-radius:999px;font-size:13px;font-weight:600;background:#e2e8f0;}.ok{background:#ccfbf1;color:#0f766e;}.fail{background:#fee2e2;color:#b91c1c;}";
  const body = [
    `<h2>${escapeHtml(label)}</h2>`,
    `<div class="badges"><span class="badge ${verifyResult?.ok ? "ok" : "fail"}">Overall: ${escapeHtml(overall)}</span>`,
    `<span class="badge">Gate 1: ${escapeHtml(g1)}</span><span class="badge">Gate 2: ${escapeHtml(g2)} (errors: ${g2Errs})</span></div>`,
    mediaHtml,
    `<div class="meta"><p><strong>CDXML:</strong> ${escapeHtml(absCdxml)}</p>${absPng ? `<p><strong>PNG:</strong> ${escapeHtml(absPng)}</p>` : ""}${svgLink}</div>`,
  ].join("\n");
  return wrapPreviewHtml(`${label} - ChemSmith Preview`, css, body);
}

function buildNotebookPreviewHtml({ title, imgName, stoichObj, notesMd, archiveDir }) {
  const entries = Array.isArray(stoichObj?.entries) ? stoichObj.entries : [];
  const rowsHtml = entries.map((r) => {
    const isProd = r?.role === "product";
    const mmol = isProd ? (r?.theoretical_mmol ?? "-") : (r?.mmol ?? "-");
    const mass = isProd ? (r?.theoretical_mg ?? "-") : (r?.mass_mg ?? "-");
    const extra = isProd
      ? [r?.actual_mass_mg != null ? `actual ${r.actual_mass_mg} mg` : "", r?.yield_pct != null ? `yield ${r.yield_pct}%` : ""].filter(Boolean).join("; ") || "-"
      : [r?.mol_pct != null ? `${r.mol_pct} mol%` : "", r?.volume_ml != null ? `${r.volume_ml} mL` : ""].filter(Boolean).join("; ") || "-";
    return `<tr><td>${escapeHtml(r?.name || "-")}</td><td>${escapeHtml(r?.role || "-")}</td><td>${escapeHtml(r?.formula || "-")}</td><td>${escapeHtml(r?.mw ?? "-")}</td><td>${escapeHtml(r?.equiv ?? (r?.molarity_m != null ? `${r.molarity_m} M` : "-"))}</td><td>${escapeHtml(mmol)}</td><td>${escapeHtml(mass)}</td><td>${escapeHtml(extra)}</td></tr>`;
  }).join("");
  const stoichHtml = rowsHtml
    ? `<table><thead><tr><th>Name</th><th>Role</th><th>Formula</th><th>MW</th><th>Equiv</th><th>mmol</th><th>Mass (mg)</th><th>Notes / Yield</th></tr></thead><tbody>${rowsHtml}</tbody></table>`
    : (stoichObj?.markdown_table ? `<pre>${escapeHtml(stoichObj.markdown_table)}</pre>` : "");
  const notesHtml = notesMd ? `<div class="notes"><h3>Notes</h3><pre>${escapeHtml(notesMd)}</pre></div>` : "";
  const mediaHtml = imgName ? `<div class="figure"><img src="./${escapeHtml(imgName)}" alt="${escapeHtml(title)}" /></div>` : "";
  const css = "table{width:100%;border-collapse:collapse;margin:16px 0;font-size:13px;}th,td{border:1px solid #cbd5e1;padding:6px 8px;text-align:left;}th{background:#f1f5f9;}pre{background:#f8fafc;padding:12px;border-radius:8px;overflow:auto;font-size:13px;white-space:pre-wrap;}";
  const body = [`<h2>${escapeHtml(title)}</h2>`, mediaHtml, stoichHtml, notesHtml, `<p class="meta"><strong>Archive:</strong> ${escapeHtml(archiveDir)}</p>`].filter(Boolean).join("\n");
  return wrapPreviewHtml(`${title} - Lab Notebook`, css, body);
}

async function registerWorkbenchPreview(wsDir, versionId, label, htmlName, htmlContent) {
  const previewDir = join(wsDir, ".workbench", "preview", "chemsmith");
  mkdirSync(previewDir, { recursive: true });
  writeFileSync(join(previewDir, htmlName), htmlContent, "utf8");
  const relEntry = `.workbench/preview/chemsmith/${htmlName}`;
  const wbPlan = chassisRef?.getTools?.().find((t) => t.name === "wb_plan");
  if (!wbPlan) return false;
  const planCtx = { actor: "chemsmith", role: "coordinator", workspaceDir: wsDir };
  await wbPlan.execute({ action: "preview", op: "register", versionId, label, filePath: relEntry, entryFile: relEntry }, planCtx);
  await wbPlan.execute({ action: "preview", op: "switch", versionId }, planCtx);
  return true;
}

export const roleToolGrants = [
  { id: "chemsmith-worker", roles: ["worker"], allow: ["mcp__chemsmith__*", "skill"] },
  { id: "chemsmith-qa", roles: ["qa"], allow: ["mcp__chemsmith__chem_verify", "mcp__chemsmith__chem_read", "mcp__chemsmith__chem_catalog", "mcp__chemsmith__chem_stoich"] },
  { id: "chemsmith-coordinator", roles: ["coordinator"], allow: ["mcp__chemsmith__chem_catalog", "mcp__chemsmith__chem_read", "mcp__chemsmith__chem_verify", "mcp__chemsmith__chem_stoich"] },
];

const wbChemVerifyTool = {
  name: "wb_chem_verify",
  description: "Verify a rendered .cdxml figure with ChemSmith dual gates, return multimodal PNG inspection data, and optionally register it to workbench /preview.",
  roles: ["coordinator", "worker", "qa"],
  parameters: {
    cdxmlPath: { type: "string", description: "Path to the rendered .cdxml file to verify.", required: true },
    pngPath: { type: "string", description: "Optional path to rendered .png preview for multimodal inspection." },
    registerPreview: { type: "boolean", description: "Set true to register and switch the figure into workbench /preview." },
    label: { type: "string", description: "Short display label shown in /preview version switcher." },
  },
  async execute(args, callCtx) {
    const wsDir = resolve(callCtx?.workspaceDir || process.cwd());
    const rawCdxml = typeof args?.cdxmlPath === "string" ? args.cdxmlPath.trim() : "";
    const absCdxml = rawCdxml ? resolve(wsDir, rawCdxml) : "";
    if (!rawCdxml || !existsSync(absCdxml)) return { ok: false, error: `cdxmlPath not found: ${rawCdxml || "(empty)"}` };
    const { error, stdout, stderr } = await runVerify(resolvePythonBin(envHomeDir), absCdxml, wsDir);
    let verifyResult = null;
    const trimmed = stdout.trim();
    if (trimmed) {
      try { verifyResult = JSON.parse(trimmed); } catch { verifyResult = null; }
    }
    if (!verifyResult) {
      if (error) return { ok: false, error: (stderr || error.message || "chemsmith verify failed").trim(), cdxmlPath: absCdxml };
      verifyResult = { ok: true, raw: trimmed };
    }
    const stem = absCdxml.replace(/\.cdxml$/i, "");
    const rawPng = typeof args?.pngPath === "string" ? args.pngPath.trim() : "";
    const candPng = rawPng ? resolve(wsDir, rawPng) : `${stem}.png`;
    const absPng = existsSync(candPng) ? candPng : null;
    const candSvg = `${stem}.svg`;
    const absSvg = existsSync(candSvg) ? candSvg : null;
    const images = [];
    if (absPng) {
      const buf = readFileSync(absPng);
      if (buf.byteLength <= MAX_IMAGE_BYTES) images.push({ mimeType: "image/png", base64: buf.toString("base64") });
    }
    let previewRegistered = false;
    if (args?.registerPreview === true) {
      const previewDir = join(wsDir, ".workbench", "preview", "chemsmith");
      mkdirSync(previewDir, { recursive: true });
      const rawSlug = basename(stem).replace(/[^A-Za-z0-9_-]+/g, "_").replace(/^_+|_+$/g, "") || "figure";
      const pngName = absPng ? `${rawSlug}.png` : "";
      const svgName = absSvg ? `${rawSlug}.svg` : "";
      if (absPng) copyFileSync(absPng, join(previewDir, pngName));
      if (absSvg) copyFileSync(absSvg, join(previewDir, svgName));
      const label = (typeof args?.label === "string" && args.label.trim()) ? args.label.trim() : basename(absCdxml);
      const htmlContent = buildPreviewHtml({ label, absCdxml, absPng, absSvg, pngName, svgName, verifyResult });
      previewRegistered = await registerWorkbenchPreview(wsDir, `chem_${rawSlug}`, label, `chem_${rawSlug}.html`, htmlContent);
    }
    return { ok: Boolean(verifyResult.ok), verifyResult, cdxmlPath: absCdxml, pngPath: absPng, previewRegistered, images };
  },
};

const wbChemNotebookArchiveTool = {
  name: "wb_chem_notebook_archive",
  description: "Archive a lab-notebook reaction (.cdxml/.cdx/.png/.svg), stoichiometry JSON, and record.md under lab_notebook/<date>_<expId>/ and mount a /preview card.",
  roles: ["coordinator", "worker"],
  parameters: {
    expId: { type: "string", description: "Experiment ID slug (e.g. EXP-2026-041).", required: true },
    date: { type: "string", description: "Optional YYYY-MM-DD date (defaults to today's local date)." },
    cdxmlPath: { type: "string", description: "Path to the rendered .cdxml figure.", required: true },
    stoichJson: { type: ["object", "string"], description: "Optional chem_stoich JSON object or JSON string." },
    notesMd: { type: "string", description: "Optional experimental procedure or observation notes in Markdown." },
    registerPreview: { type: "boolean", description: "Register and switch a preview card under /preview (default true)." },
  },
  async execute(args, callCtx) {
    const wsDir = resolve(callCtx?.workspaceDir || process.cwd());
    const safeExpId = sanitizeExpId(args?.expId);
    if (!safeExpId) return { ok: false, error: "Invalid or empty expId." };
    const dateStr = args?.date != null && String(args.date).trim() ? String(args.date).trim() : localIsoDate();
    if (!/^\d{4}-\d{2}-\d{2}$/.test(dateStr)) return { ok: false, error: `Invalid date '${dateStr}'; expected YYYY-MM-DD.` };
    const rawCdxml = typeof args?.cdxmlPath === "string" ? args.cdxmlPath.trim() : "";
    const absCdxml = rawCdxml ? resolve(wsDir, rawCdxml) : "";
    if (!rawCdxml || !existsSync(absCdxml)) return { ok: false, error: `cdxmlPath not found: ${rawCdxml || "(empty)"}` };
    let stoichObj = null;
    if (args?.stoichJson != null && args.stoichJson !== "") {
      if (typeof args.stoichJson === "string") {
        try { stoichObj = JSON.parse(args.stoichJson); } catch (e) { return { ok: false, error: `Invalid stoichJson string: ${e.message}` }; }
      } else if (typeof args.stoichJson === "object") {
        stoichObj = args.stoichJson;
      } else {
        return { ok: false, error: "stoichJson must be an object or JSON string." };
      }
    }
    const nbRoot = resolve(wsDir, "lab_notebook");
    const folderName = `${dateStr}_${safeExpId}`;
    const archiveDir = resolve(nbRoot, folderName);
    const relCheck = relative(nbRoot, archiveDir);
    if (!relCheck || relCheck.startsWith("..") || relCheck.includes("/") || relCheck.includes("\\")) {
      return { ok: false, error: "Refusing archive path outside lab_notebook/." };
    }
    mkdirSync(archiveDir, { recursive: true });
    const stem = absCdxml.replace(/\.cdxml$/i, "");
    const copied = {};
    for (const ext of [".cdxml", ".cdx", ".png", ".svg"]) {
      const src = ext === ".cdxml" ? absCdxml : `${stem}${ext}`;
      if (existsSync(src)) {
        const dst = join(archiveDir, `${safeExpId}${ext}`);
        copyFileSync(src, dst);
        copied[ext.slice(1)] = dst;
      }
    }
    let stoichPath = null;
    if (stoichObj) {
      stoichPath = join(archiveDir, "stoichiometry.json");
      writeFileSync(stoichPath, `${JSON.stringify(stoichObj, null, 2)}\n`, "utf8");
    }
    const notesMd = typeof args?.notesMd === "string" ? args.notesMd.trim() : "";
    const mdLines = [`# ${folderName}`, ""];
    if (copied.png) mdLines.push(`![${safeExpId}](./${safeExpId}.png)`, "");
    else if (copied.svg) mdLines.push(`![${safeExpId}](./${safeExpId}.svg)`, "");
    mdLines.push(`- **CDXML**: [${safeExpId}.cdxml](./${safeExpId}.cdxml)`);
    if (copied.cdx) mdLines.push(`- **CDX**: [${safeExpId}.cdx](./${safeExpId}.cdx)`);
    mdLines.push("");
    if (stoichObj?.markdown_table) mdLines.push("## Stoichiometry", "", String(stoichObj.markdown_table), "");
    if (notesMd) mdLines.push("## Notes", "", notesMd, "");
    const recordPath = join(archiveDir, "record.md");
    writeFileSync(recordPath, `${mdLines.join("\n").trimEnd()}\n`, "utf8");
    let previewRegistered = false;
    if (args?.registerPreview !== false) {
      const previewDir = join(wsDir, ".workbench", "preview", "chemsmith");
      mkdirSync(previewDir, { recursive: true });
      const pvPrefix = `nb_${folderName}`;
      const pvImgName = copied.png ? `${pvPrefix}.png` : (copied.svg ? `${pvPrefix}.svg` : "");
      if (copied.png) copyFileSync(copied.png, join(previewDir, `${pvPrefix}.png`));
      if (copied.svg) copyFileSync(copied.svg, join(previewDir, `${pvPrefix}.svg`));
      const htmlContent = buildNotebookPreviewHtml({ title: folderName, imgName: pvImgName, stoichObj, notesMd, archiveDir });
      previewRegistered = await registerWorkbenchPreview(wsDir, pvPrefix, folderName, `${pvPrefix}.html`, htmlContent);
    }
    return { ok: true, archiveDir, recordPath, stoichPath, files: copied, previewRegistered };
  },
};

export default {
  id: "chemsmith",
  name: "ChemSmith 化学制图与双阀质检",
  summary: "注册化学画师工位 (worker.chem)、沙盘配图灯箱、立体化学双阀质检与实验记录归档",
  roleToolGrants,
  tools: [wbChemVerifyTool, wbChemNotebookArchiveTool],
  mount(chassis, env) {
    chassisRef = chassis;
    envHomeDir = env?.homeDir || "";
    for (const g of roleToolGrants) chassis.registerRoleToolGrant?.(g);
    chassis.registerRole({
      id: "worker.chem",
      extends: "worker.dev",
      category: "worker",
      name: "化学画师",
      icon: "⚗️",
      color: "#0d9488",
      promptInjection: [
        "你专精学术化学制图与实验记录数字化：按需用 chem_catalog 查阅模板、样式或 workbench 原语，涉及当量/HRMS/收率核算时调 chem_stoich；简单单分子或一步反应可用 chem_draw，复杂机理、催化循环与多栏组图优先用 draw_workbench 或 Python Canvas/Mol 积木生成 CDXML/CDX/PNG。",
        "chem_draw 与 draw_workbench 已内置 Gate 1 + Gate 2 双阀校验，返回 ok: true 后直接肉眼核对 PNG 即可，无需重复调 chem_verify；仅在需要把成图挂载到工作台 /preview 灯箱或检查外部 CDXML 时调用 wb_chem_verify，实验记录归档调用 wb_chem_notebook_archive，完成后调 wb_submit 交卷。",
      ].join("\n"),
      tools: { pythonRuntime: true },
      runtime: { isolation: "none", preCheck: [] },
      workflowSteps: [
        "按需调用 chem_catalog（styles/templates/workbench/gallery）确认原语，涉及计量/HRMS/收率时调用 chem_stoich",
        "用 draw_workbench（或 Python Canvas/Mol 积木）或 chem_draw 生成并导出 CDXML/CDX/PNG（自动完成内置 Gate 1 + Gate 2 质检）",
        "确认返回 ok: true 并肉眼审视 PNG 图面（如需挂载 /preview 灯箱调 wb_chem_verify；实验记录归档调 wb_chem_notebook_archive）",
        "图面整洁无碰撞后调用 wb_submit 交卷",
      ],
      rules: [
        "化学结构式、反应式、机理图与 CDX/CDXML 统一由 ChemSmith 工具生成（普通实验数据折线图/柱图/谱图不受限制）；分子量、HRMS 与产率统一调用 chem_stoich。",
        "交卷前以内置 Gate 1 + Gate 2 通过（ok: true）及肉眼审视 PNG 图面为准，无需对已通过结果重复跑 chem_verify。",
        "环境异常或缺失能力时经 wb_sync 上报主控。",
      ],
      qaHint: "使用 wb_chem_verify 复核 CDXML 双阀通过状态并检查多模态 PNG 图面。",
    });
    chassis.contributeState?.("chemsmith", () => ({
      installed: existsSync(resolvePythonBin(envHomeDir)),
      pythonBin: resolvePythonBin(envHomeDir),
      roleId: "worker.chem",
    }));
    return () => { chassisRef = null; };
  },
};
