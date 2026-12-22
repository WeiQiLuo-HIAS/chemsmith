import fs from "node:fs";
import path from "node:path";
import { createRequire } from "node:module";

const repoRoot = path.resolve(import.meta.dirname, "..", "..", "..");
const srcJs = path.join(import.meta.dirname, "app.js");
const tplHtml = path.join(import.meta.dirname, "template.html");
const outHtml = path.join(repoRoot, "src", "chemsmith", "assets", "mcp_app_canvas.html");

const buildDir = process.env.CHEMSMITH_UI_NODE_MODULES
  ? path.resolve(process.env.CHEMSMITH_UI_NODE_MODULES)
  : path.resolve(import.meta.dirname, "node_modules");

const req = createRequire(path.join(buildDir, "_anchor.js"));
const esbuild = req("esbuild");

const result = await esbuild.build({
  entryPoints: [srcJs],
  bundle: true,
  minify: true,
  format: "esm",
  target: ["es2020"],
  write: false,
  nodePaths: [buildDir],
});

const bundleCode = result.outputFiles[0].text.replaceAll("</script>", "<\\/script>");
const tpl = fs.readFileSync(tplHtml, "utf8");
const finalHtml = tpl.replace("/*__CHEMSMITH_APP_BUNDLE__*/", () => bundleCode);

fs.mkdirSync(path.dirname(outHtml), { recursive: true });
fs.writeFileSync(outHtml, finalHtml, "utf8");
console.log(`Built ${outHtml} (${(Buffer.byteLength(finalHtml, "utf8") / 1024).toFixed(1)} KB)`);
