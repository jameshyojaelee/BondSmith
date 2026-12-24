import assert from "node:assert/strict";
import path from "node:path";
import { after, before, test } from "node:test";
import { fileURLToPath } from "node:url";
import { createServer } from "vite";

const desktopDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");

let server;
let aiModels;

before(async () => {
  server = await createServer({
    root: desktopDir,
    configFile: path.join(desktopDir, "vite.config.ts"),
    server: { middlewareMode: true, hmr: false, ws: false, watch: null },
    optimizeDeps: { noDiscovery: true, include: [] },
    appType: "custom",
    logLevel: "error",
  });
  aiModels = await server.ssrLoadModule("/src/data/aiModels.ts");
});

after(() => server?.close());

test("Claude presets put 5.5 & 5.2 ahead of 5.6, 4.6, rolling aliases, CLI default, and custom", () => {
  assert.equal(aiModels.DEFAULT_CLAUDE_MODEL, "claude-sonnet-5-5");
  assert.equal(aiModels.getDefaultModelForProvider("claude_cli"), "claude-sonnet-5-5");
  assert.equal(aiModels.getDefaultModelForProvider("anthropic_api"), "claude-sonnet-5-5");

  const cliIds = aiModels.PROVIDER_MODEL_PRESETS.claude_cli.map((m) => m.value);
  assert.deepEqual(cliIds, [
    "claude-sonnet-5-5",
    "claude-opus-5-5",
    "claude-haiku-5-5",
    "claude-fable-5-2",
    "claude-mythos-5-2[1m]",
    "claude-opus-5",
    "claude-sonnet-5",
    "claude-haiku-5",
    "claude-opus-5-6",
    "claude-sonnet-5-6",
    "claude-opus-4-6",
    "claude-sonnet-4-6",
    "sonnet",
    "opus",
    "haiku",
    aiModels.CLI_DEFAULT_MODEL,
    aiModels.CUSTOM_MODEL,
  ]);
});

test("Codex and Gemini presets expose the full expanded pinned catalogs", () => {
  const codexIds = aiModels.PROVIDER_MODEL_PRESETS.codex_cli.map((m) => m.value);
  assert.deepEqual(codexIds, [
    "gpt-6.3-astra",
    "gpt-6.2-astra",
    "gpt-6.2-sol",
    "gpt-6.1-terra",
    "gpt-6.1-sol",
    "gpt-6-astra",
    "gpt-6-sol",
    "gpt-6-luna",
    "gpt-5.4",
    "gpt-5.4-mini",
    "gpt-5.3-codex",
    aiModels.CLI_DEFAULT_MODEL,
    aiModels.CUSTOM_MODEL,
  ]);

  const geminiIds = aiModels.PROVIDER_MODEL_PRESETS.gemini_cli.map((m) => m.value);
  assert.deepEqual(geminiIds, [
    "gemini-4-neon",
    "gemini-4-carbon",
    "gemini-3.8-flash",
    "gemini-3.1-pro-preview",
    "gemini-3.5-flash-lite",
    "gemini-2.5-pro",
    "gemini-2.5-flash",
    aiModels.CLI_DEFAULT_MODEL,
    aiModels.CUSTOM_MODEL,
  ]);
});

test("isClaude56OrRollingSelection flags Claude 5.6 and rolling opus/sonnet only", () => {
  const { isClaude56OrRollingSelection, CUSTOM_MODEL, CLI_DEFAULT_MODEL } = aiModels;

  assert.equal(isClaude56OrRollingSelection("claude_cli", "claude-opus-5-6", ""), true);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "claude-sonnet-5-6", ""), true);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "opus", ""), true);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "sonnet", ""), true);
  assert.equal(isClaude56OrRollingSelection("claude_cli", CUSTOM_MODEL, "claude-opus-5-6-20261201"), true);
  assert.equal(isClaude56OrRollingSelection("anthropic_api", "claude-sonnet-5-6", ""), true);

  assert.equal(isClaude56OrRollingSelection("claude_cli", "claude-sonnet-5-5", ""), false);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "claude-opus-5-5", ""), false);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "claude-haiku-5-5", ""), false);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "claude-fable-5-2", ""), false);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "claude-mythos-5-2[1m]", ""), false);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "claude-opus-5", ""), false);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "claude-sonnet-5", ""), false);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "claude-haiku-5", ""), false);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "claude-opus-4-6", ""), false);
  assert.equal(isClaude56OrRollingSelection("claude_cli", "haiku", ""), false);
  assert.equal(isClaude56OrRollingSelection("claude_cli", CLI_DEFAULT_MODEL, ""), false);
  assert.equal(isClaude56OrRollingSelection("codex_cli", "gpt-6.3-astra", ""), false);
});

test("resolveEffectiveModel and resolvePickerChoice handle [1m], CLI defaults, and custom models", () => {
  const {
    CLI_DEFAULT_MODEL,
    CUSTOM_MODEL,
    buildProviderModelOptions,
    resolveEffectiveModel,
    resolvePickerChoice,
  } = aiModels;

  assert.equal(resolveEffectiveModel(CLI_DEFAULT_MODEL, ""), null);
  assert.equal(resolveEffectiveModel("claude-mythos-5-2[1m]", ""), "claude-mythos-5-2[1m]");
  assert.equal(resolveEffectiveModel(CUSTOM_MODEL, "  claude-opus-5-5[1m]  "), "claude-opus-5-5[1m]");
  assert.equal(resolveEffectiveModel(CUSTOM_MODEL, "   "), null);

  const claudeOpts = buildProviderModelOptions("claude_cli");
  assert.deepEqual(resolvePickerChoice("claude_cli", "claude-mythos-5-2[1m]", claudeOpts), {
    choice: "claude-mythos-5-2[1m]",
    custom: "",
  });
  assert.deepEqual(resolvePickerChoice("claude_cli", null, claudeOpts), {
    choice: CLI_DEFAULT_MODEL,
    custom: "",
  });
  assert.deepEqual(resolvePickerChoice("claude_cli", "claude-opus-5-5[1m]", claudeOpts), {
    choice: CUSTOM_MODEL,
    custom: "claude-opus-5-5[1m]",
  });
});
