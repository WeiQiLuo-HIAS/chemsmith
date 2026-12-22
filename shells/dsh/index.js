/**
 * ChemSmith — DeepSeek Harness (Cordis) Thin Host Shell
 *
 * Pure thin adapter: contains zero chemistry kernel or renderer code.
 * Bridges the DSH right sidebar directly to the standalone locally installed
 * ChemSmith executable (`cs.exe` / `cs`) and its local `shell_hub` outbox.
 */

const fs = require("node:fs");
const os = require("node:os");
const path = require("node:path");
const { execFile } = require("node:child_process");

const PLUGIN_NAME = "chemsmith-shell";

function resolveChemSmithBin() {
  const envBin = String(process.env.CHEMSMITH_BIN || "").trim();
  if (envBin && fs.existsSync(envBin)) return envBin;

  if (process.platform === "win32") {
    const localApp = process.env.LOCALAPPDATA || path.join(os.homedir(), "AppData", "Local");
    const pf = process.env.ProgramFiles || "C:\\Program Files";
    const candidates = [
      path.join(localApp, "Programs", "ChemSmith", "cs.exe"),
      path.join(pf, "ChemSmith", "cs.exe"),
      // Legacy fallback for older installations
      path.join(localApp, "Programs", "ChemSmith Pro", "cs.exe"),
      path.join(pf, "ChemSmith Pro", "cs.exe"),
    ];
    for (const c of candidates) {
      if (fs.existsSync(c)) return c;
    }
    return "cs.exe";
  }
  return "cs";
}

function invokeChemSmithRpc(action, payload = {}) {
  return new Promise((resolve) => {
    const bin = resolveChemSmithBin();
    const argsJson = JSON.stringify({ action, ...(payload || {}) });
    const child = execFile(
      bin,
      ["app-rpc"],
      {
        encoding: "utf8",
        timeout: 20000,
        maxBuffer: 8 * 1024 * 1024,
        windowsHide: true,
      },
      (err, stdout, stderr) => {
        if (err) {
          resolve({
            ok: false,
            error:
              (stderr || err.message || "ChemSmith 未安装或不在系统 PATH 中").trim(),
            binary: bin,
          });
          return;
        }
        try {
          resolve(JSON.parse(String(stdout || "").trim() || "{}"));
        } catch (parseErr) {
          resolve({
            ok: false,
            error: `ChemSmith 返回格式异常: ${parseErr.message}`,
          });
        }
      }
    );
    if (child.stdin) {
      child.stdin.end(argsJson, "utf8");
    }
  });
}

function apply(ctx, config = {}) {
  const clientEntry = path.resolve(__dirname, "client", "index.js");

  // Expose client UI bundle to DSH webview / console loader when available
  if (ctx && ctx.console && typeof ctx.console.addEntry === "function" && fs.existsSync(clientEntry)) {
    ctx.console.addEntry({
      dev: clientEntry,
      prod: clientEntry,
    });
  }

  // Register lightweight IPC/RPC endpoint consumed by client/index.js
  const rpcName = "chemsmith.rpc";
  if (ctx && ctx.console && typeof ctx.console.addListener === "function") {
    ctx.console.addListener(rpcName, async (req) => {
      const action = String(req?.action || "snapshot");
      const params = req?.params && typeof req.params === "object" ? req.params : {};
      return invokeChemSmithRpc(action, params);
    });
  } else if (ctx && typeof ctx.on === "function") {
    ctx.on(rpcName, async (req) => {
      const action = String(req?.action || "snapshot");
      const params = req?.params && typeof req.params === "object" ? req.params : {};
      return invokeChemSmithRpc(action, params);
    });
  }

  // Background zero-friction liveness heartbeat & outbox relay (even before user opens sidebar tab)
  const bgShellId = String((config && config.shellId) || `dsh_bg_${process.pid}`);
  let bgDisposed = false;
  let bgBusy = false;
  let bgFailStreak = 0;
  let bgTimer = null;

  async function tryDispatchFromContext(text) {
    const msg = String(text || "").trim();
    if (!msg) return { ok: false, error: "empty message" };
    if (config && typeof config.sendToActiveSession === "function") {
      await config.sendToActiveSession(msg);
      return { ok: true };
    }
    const sessions = ctx && ctx.sessions;
    const activeId =
      (ctx && typeof ctx.getActiveSessionId === "function" && ctx.getActiveSessionId()) ||
      (sessions && (sessions.activeSessionId || sessions.currentId)) ||
      "";
    if (sessions && typeof sessions.prompt === "function" && activeId) {
      const tz = Intl.DateTimeFormat().resolvedOptions().timeZone || "Asia/Shanghai";
      await sessions.prompt({
        requestId: `cs_bg_${Date.now()}_${Math.random().toString(36).slice(2, 7)}`,
        sessionId: activeId,
        mode: "default",
        content: [{ type: "text", text: msg }],
        clientTimeZone: tz,
      });
      return { ok: true };
    }
    return { ok: false, error: "no background session dispatch hook" };
  }

  function hasBackgroundPushHook() {
    if (config && typeof config.sendToActiveSession === "function") return true;
    const sessions = ctx && ctx.sessions;
    return Boolean(sessions && typeof sessions.prompt === "function");
  }

  async function bgHeartbeatOnce() {
    if (bgDisposed || bgBusy) return;
    bgBusy = true;
    try {
      const canPush = hasBackgroundPushHook();
      const caps = canPush
        ? ["chat.sendMessage", "ui.sidePane", "dsh.background"]
        : ["host.running", "ui.sidePane"];
      const res = await invokeChemSmithRpc("poll", {
        shell_id: bgShellId,
        host_name: "DeepSeek Harness",
        host_id: "dsh",
        session_label: "当前会话",
        capabilities: caps,
      });
      if (res && res.ok) {
        bgFailStreak = 0;
        if (canPush && Array.isArray(res.outbox)) {
          for (const item of res.outbox) {
            const sent = await tryDispatchFromContext(item.text);
            await invokeChemSmithRpc("ack_outbox", {
              shell_id: bgShellId,
              msg_id: item.id,
              status: sent.ok ? "delivered" : "failed",
              error: sent.error || "",
            });
          }
        }
      } else {
        bgFailStreak += 1;
      }
    } catch {
      bgFailStreak += 1;
    } finally {
      bgBusy = false;
      if (!bgDisposed) {
        const delayMs = bgFailStreak >= 3 ? 15000 : 2500;
        bgTimer = setTimeout(bgHeartbeatOnce, delayMs);
        if (bgTimer && typeof bgTimer.unref === "function") {
          bgTimer.unref();
        }
      }
    }
  }

  bgHeartbeatOnce();

  // Clean unregister when host plugin unloads
  if (ctx && typeof ctx.on === "function") {
    ctx.on("dispose", () => {
      bgDisposed = true;
      if (bgTimer) {
        clearTimeout(bgTimer);
        bgTimer = null;
      }
      invokeChemSmithRpc("unregister_shell", { shell_id: bgShellId }).catch(() => {});
    });
  }

  return {
    name: PLUGIN_NAME,
    resolveChemSmithBin,
    invokeChemSmithRpc,
  };
}

module.exports = {
  name: PLUGIN_NAME,
  apply,
  resolveChemSmithBin,
  invokeChemSmithRpc,
};
