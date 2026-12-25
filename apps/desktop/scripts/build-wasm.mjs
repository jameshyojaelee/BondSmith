#!/usr/bin/env node
// Builds crates/bondsmith-wasm (the engine behind the browser version) into src/wasm/.
import { execFileSync } from "node:child_process";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { fileURLToPath } from "node:url";

const desktopDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const repoRoot = path.resolve(desktopDir, "../..");
const crateDir = path.join(repoRoot, "crates", "bondsmith-wasm");
const outDir = path.join(desktopDir, "src", "wasm");
const cargoHome = process.env.CARGO_HOME ?? path.join(os.homedir(), ".cargo");

// The .wasm is published, so panic messages must not carry this computer's folder names.
const rustflags = [
  process.env.RUSTFLAGS,
  `--remap-path-prefix=${cargoHome}=/cargo`,
  `--remap-path-prefix=${repoRoot}=/bondsmith`,
]
  .filter(Boolean)
  .join(" ");

const env = {
  CARGO_BUILD_JOBS: "2",
  ...process.env,
  PATH: `${path.join(cargoHome, "bin")}${path.delimiter}${process.env.PATH ?? ""}`,
  RUSTFLAGS: rustflags,
};

// wasm-pack reads the crate without `--locked` first, which rewrites a stale Cargo.lock before the
// locked build sees it. Checked here so that a stale lock file stops the build.
execFileSync(
  "cargo",
  ["metadata", "--locked", "--format-version", "1", "--manifest-path", path.join(crateDir, "Cargo.toml")],
  { stdio: ["ignore", "ignore", "inherit"], env },
);

execFileSync(
  "wasm-pack",
  [
    "build", crateDir, "--release", "--target", "web",
    "--out-dir", outDir, "--out-name", "bondsmith_wasm",
    "--", "--locked",
  ],
  { stdio: "inherit", env },
);

const wasm = fs.readFileSync(path.join(outDir, "bondsmith_wasm_bg.wasm"));
for (const local of [os.homedir(), repoRoot]) {
  if (wasm.includes(local)) {
    throw new Error(`[build:wasm] the .wasm still contains the local path ${local}`);
  }
}
console.log(`[build:wasm] ${(wasm.length / 2 ** 20).toFixed(1)} MiB -> ${path.relative(repoRoot, outDir)}/`);
