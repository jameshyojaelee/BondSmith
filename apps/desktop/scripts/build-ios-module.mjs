#!/usr/bin/env node
import { execFileSync } from "node:child_process";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);
const desktopDir = path.resolve(__dirname, "..");
const repoRoot = path.resolve(desktopDir, "../..");
const distIosDir = path.join(desktopDir, "dist-ios");
const iconSrc = path.join(repoRoot, "docs", "site", "bondsmith-icon.svg");
const iconDest = path.join(distIosDir, "icon.svg");
const manifestDest = path.join(distIosDir, "studio.manifest.json");

function resolveBin(name) {
  const localBin = path.join(
    desktopDir,
    "node_modules",
    ".bin",
    process.platform === "win32" ? `${name}.cmd` : name,
  );
  if (fs.existsSync(localBin)) return localBin;
  return name;
}

function run(bin, args, extraEnv = {}) {
  execFileSync(bin, args, {
    cwd: desktopDir,
    stdio: "inherit",
    env: { ...process.env, ...extraEnv },
  });
}

/** Newest modification time below `dir`, skipping build output and other crates' lock files. */
function newestSource(dir) {
  let newest = 0;
  for (const entry of fs.readdirSync(dir, { withFileTypes: true })) {
    if (["target", "node_modules", "tests", "Cargo.lock"].includes(entry.name)) continue;
    const full = path.join(dir, entry.name);
    if (entry.isDirectory()) newest = Math.max(newest, newestSource(full));
    else if (/\.(rs|toml|ttf|otf)$/.test(entry.name)) newest = Math.max(newest, fs.statSync(full).mtimeMs);
  }
  return newest;
}

// The engine for browsers. Rebuilt only when the Rust sources are newer.
const wasmFile = path.join(desktopDir, "src", "wasm", "bondsmith_wasm_bg.wasm");
const rustSources = ["crates", "styles", "apps/desktop/src-tauri/src"].map((d) => path.join(repoRoot, d));
if (!fs.existsSync(wasmFile) || fs.statSync(wasmFile).mtimeMs < Math.max(...rustSources.map(newestSource))) {
  console.log("[build:ios-module] Building the WebAssembly engine...");
  run(process.execPath, [path.join(__dirname, "build-wasm.mjs")]);
}

console.log("[build:ios-module] Running TypeScript check (tsc --noEmit)...");
run(resolveBin("tsc"), ["--noEmit"]);

console.log("[build:ios-module] Building mobile bundle with VITE_OSI_MOBILE=1...");
run(resolveBin("vite"), ["build"], { VITE_OSI_MOBILE: "1" });

// Strip desktop-only guide/ and download/ directories if present
for (const dirName of ["guide", "download"]) {
  const target = path.join(distIosDir, dirName);
  if (fs.existsSync(target)) {
    fs.rmSync(target, { recursive: true, force: true });
    console.log(`[build:ios-module] Stripped desktop-only directory: ${dirName}/`);
  }
}

if (!fs.existsSync(iconSrc)) {
  throw new Error(`[build:ios-module] Missing icon source: ${iconSrc}`);
}
fs.copyFileSync(iconSrc, iconDest);
console.log(`[build:ios-module] Copied icon -> ${path.relative(repoRoot, iconDest)}`);

const manifest = {
  schemaVersion: 1,
  slug: "bondsmith",
  name: "BondSmith",
  version: "0.4.0",
  discipline: "chemistry",
  tagline: "Publication-grade chemical CAD, 120 fps multi-vendor 1D NMR & BYO AI",
  replaces: "Legacy Chemical Drawing & NMR Suites",
  accentHex: "#fb7185",
  icon: "icon.svg",
  entry: "index.html",
  pluginName: "bondsmith",
  supportedExtensions: [
    "chemz",
    "chem",
    "cdx",
    "cdxml",
    "mol",
    "sdf",
    "jdx",
    "dx",
    "jcamp",
    "fid",
    "csv",
    "tsv",
  ],
  handoffIn: [
    "application/vnd.bondsmith.scene+json",
    "chemical/x-mdl-molfile",
    "chemical/x-cdxml",
  ],
  handoffOut: [
    "image/svg+xml",
    "application/pdf",
    "image/png",
    "application/vnd.bondsmith.scene+json",
  ],
  minRamMb: 384,
  supportsApplePencil: true,
  requiresCamera: false,
  requiresVideoExport: false,
  odrPacks: [],
};

fs.writeFileSync(manifestDest, `${JSON.stringify(manifest, null, 2)}\n`, "utf8");
console.log(`[build:ios-module] Wrote manifest -> ${path.relative(repoRoot, manifestDest)}`);

const indexPath = path.join(distIosDir, "index.html");
if (!fs.existsSync(indexPath)) {
  throw new Error(`[build:ios-module] Expected entry file not found: ${indexPath}`);
}
if (fs.existsSync(path.join(distIosDir, "guide")) || fs.existsSync(path.join(distIosDir, "download"))) {
  throw new Error("[build:ios-module] Desktop-only guide/ or download/ still present in dist-ios/");
}

// Cloudflare Pages refuses files over 25 MiB; the web app keeps a margin.
const MAX_FILE_BYTES = 20 * 1024 * 1024;
const emitted = fs
  .readdirSync(distIosDir, { recursive: true, withFileTypes: true })
  .filter((entry) => entry.isFile())
  .map((entry) => path.join(entry.parentPath, entry.name));
for (const file of emitted) {
  const { size } = fs.statSync(file);
  if (size > MAX_FILE_BYTES) {
    throw new Error(`[build:ios-module] ${path.relative(repoRoot, file)} is ${size} bytes (limit ${MAX_FILE_BYTES})`);
  }
}
if (!emitted.some((file) => file.endsWith(".wasm"))) {
  throw new Error("[build:ios-module] The WebAssembly engine is missing from dist-ios/");
}

console.log("[build:ios-module] Done! BondSmith iOS Studio Module is ready in apps/desktop/dist-ios/");
