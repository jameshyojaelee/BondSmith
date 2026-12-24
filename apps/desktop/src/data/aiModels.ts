import type { AiModelInfoDto, AiProviderKind } from "../ipc/client";

export const CLI_DEFAULT_MODEL = "__cli_default__";
export const CUSTOM_MODEL = "__custom__";
export const DEFAULT_CLAUDE_MODEL = "claude-sonnet-5-5";

export interface AiModelPreset {
  readonly value: string;
  readonly label: string;
  readonly badge?: string;
  readonly subtitle?: string;
}

const PINNED_CLAUDE_MODELS: readonly AiModelPreset[] = [
  {
    value: "claude-sonnet-5-5",
    label: "Claude Sonnet 5.5",
    badge: "Recommended",
    subtitle: "Pinned 5.5: fast & reliable for chemistry & NMR",
  },
  {
    value: "claude-opus-5-5",
    label: "Claude Opus 5.5",
    badge: "5.5 Flagship",
    subtitle: "Pinned 5.5: deep synthesis without 5.6 science warnings",
  },
  {
    value: "claude-haiku-5-5",
    label: "Claude Haiku 5.5",
    badge: "5.5 Fast",
    subtitle: "Pinned 5.5: quick structure & annotation edits",
  },
  {
    value: "claude-fable-5-2",
    label: "Claude Fable 5.2",
    badge: "5.2",
    subtitle: "Pinned 5.2: creative schematic & visual synthesis",
  },
  {
    value: "claude-mythos-5-2[1m]",
    label: "Claude Mythos 5.2 (1M)",
    badge: "5.2 · 1M",
    subtitle: "Pinned 5.2 with 1M context window",
  },
  {
    value: "claude-opus-5",
    label: "Claude Opus 5",
    badge: "5 Series",
    subtitle: "Pinned 5 series: deep chemistry reasoning without 5.6 warnings",
  },
  {
    value: "claude-sonnet-5",
    label: "Claude Sonnet 5",
    badge: "5 Series",
    subtitle: "Pinned 5 series: balanced chemistry & NMR reasoning",
  },
  {
    value: "claude-haiku-5",
    label: "Claude Haiku 5",
    badge: "5 Fast",
    subtitle: "Pinned 5 series: fast structure & annotation edits",
  },
  {
    value: "claude-opus-5-6",
    label: "Claude Opus 5.6",
    badge: "5.6",
    subtitle: "Pinned 5.6 flagship (may trigger stricter bio/chem warnings)",
  },
  {
    value: "claude-sonnet-5-6",
    label: "Claude Sonnet 5.6",
    badge: "5.6",
    subtitle: "Pinned 5.6 (may trigger stricter bio/chem warnings)",
  },
  {
    value: "claude-opus-4-6",
    label: "Claude Opus 4.6",
    badge: "4.6",
    subtitle: "Legacy pinned 4.6 flagship",
  },
  {
    value: "claude-sonnet-4-6",
    label: "Claude Sonnet 4.6",
    badge: "4.6",
    subtitle: "Legacy pinned 4.6",
  },
];

const CODEX_MODELS: readonly AiModelPreset[] = [
  {
    value: "gpt-6.3-astra",
    label: "GPT-6.3 Astra",
    badge: "Flagship",
    subtitle: "Highest-craft scientific & visual reasoning",
  },
  { value: "gpt-6.2-astra", label: "GPT-6.2 Astra", subtitle: "Balanced Astra reasoning" },
  { value: "gpt-6.2-sol", label: "GPT-6.2 Sol", subtitle: "Fast Sol 6.2 reasoning" },
  { value: "gpt-6.1-terra", label: "GPT-6.1 Terra", subtitle: "Fast high-throughput model" },
  { value: "gpt-6.1-sol", label: "GPT-6.1 Sol", subtitle: "Balanced Sol 6.1 model" },
  { value: "gpt-6-astra", label: "GPT-6 Astra", subtitle: "GPT-6 series flagship" },
  { value: "gpt-6-sol", label: "GPT-6 Sol", subtitle: "GPT-6 series balanced" },
  { value: "gpt-6-luna", label: "GPT-6 Luna", subtitle: "GPT-6 lightweight model" },
  { value: "gpt-5.4", label: "GPT-5.4", subtitle: "General-purpose GPT-5.4 Codex model" },
  { value: "gpt-5.4-mini", label: "GPT-5.4 Mini", subtitle: "Lightweight GPT-5.4 model" },
  { value: "gpt-5.3-codex", label: "GPT-5.3 Codex", subtitle: "Pinned GPT-5.3 Codex model" },
];

const GEMINI_MODELS: readonly AiModelPreset[] = [
  {
    value: "gemini-4-neon",
    label: "Gemini 4 Neon",
    badge: "4 Series",
    subtitle: "High-speed Gemini 4 reasoning",
  },
  {
    value: "gemini-4-carbon",
    label: "Gemini 4 Carbon",
    badge: "4 Series",
    subtitle: "Deep Gemini 4 reasoning",
  },
  {
    value: "gemini-3.8-flash",
    label: "Gemini 3.8 Flash",
    badge: "Fast",
    subtitle: "Fast Gemini 3.8 model",
  },
  {
    value: "gemini-3.1-pro-preview",
    label: "Gemini 3.1 Pro Preview",
    badge: "Pro",
    subtitle: "Gemini 3.1 Pro preview",
  },
  {
    value: "gemini-3.5-flash-lite",
    label: "Gemini 3.5 Flash-Lite",
    subtitle: "Lightweight low-latency model",
  },
  {
    value: "gemini-2.5-pro",
    label: "Gemini 2.5 Pro",
    badge: "Pro",
    subtitle: "Strongest 2.5 reasoning",
  },
  {
    value: "gemini-2.5-flash",
    label: "Gemini 2.5 Flash",
    badge: "Fast",
    subtitle: "Low-latency 2.5 chemistry edits",
  },
];

/**
 * Curated per-provider model presets for the AI Assistant drawer.
 *
 * For Claude, explicit 5.5 and 5.2 series IDs are listed ahead of 5.6, 4.6, and
 * rolling aliases (`sonnet`/`opus`/`haiku`) so researchers can avoid 5.6
 * false-positive science refusals without manually typing model strings.
 */
export const PROVIDER_MODEL_PRESETS: Readonly<Record<AiProviderKind, readonly AiModelPreset[]>> = {
  claude_cli: [
    ...PINNED_CLAUDE_MODELS,
    {
      value: "sonnet",
      label: "Claude Sonnet (latest alias)",
      badge: "Alias",
      subtitle: "Rolling CLI alias (--model sonnet; resolves to latest)",
    },
    {
      value: "opus",
      label: "Claude Opus (latest alias)",
      badge: "Alias",
      subtitle: "Rolling CLI alias (--model opus; resolves to latest)",
    },
    {
      value: "haiku",
      label: "Claude Haiku (latest alias)",
      badge: "Alias",
      subtitle: "Rolling CLI alias (--model haiku; resolves to latest)",
    },
    {
      value: CLI_DEFAULT_MODEL,
      label: "CLI default",
      subtitle: "Inherit ~/.claude/settings.json",
    },
    {
      value: CUSTOM_MODEL,
      label: "Custom model ID…",
      subtitle: "Enter any exact Claude model name (e.g. claude-opus-5-5[1m])",
    },
  ],
  anthropic_api: [
    ...PINNED_CLAUDE_MODELS,
    {
      value: CUSTOM_MODEL,
      label: "Custom model ID…",
      subtitle: "Enter any exact Anthropic model name (e.g. claude-opus-5-5[1m])",
    },
  ],
  codex_cli: [
    ...CODEX_MODELS,
    {
      value: CLI_DEFAULT_MODEL,
      label: "CLI default",
      subtitle: "Inherit ~/.codex/config.toml",
    },
    {
      value: CUSTOM_MODEL,
      label: "Custom model ID…",
      subtitle: "Enter any exact Codex model name",
    },
  ],
  open_ai_compatible_api: [
    ...CODEX_MODELS,
    {
      value: CUSTOM_MODEL,
      label: "Custom model ID…",
      subtitle: "Enter any exact OpenAI, OpenRouter, or local model name",
    },
  ],
  gemini_cli: [
    ...GEMINI_MODELS,
    {
      value: CLI_DEFAULT_MODEL,
      label: "CLI default",
      subtitle: "Inherit ~/.gemini/settings.json",
    },
    {
      value: CUSTOM_MODEL,
      label: "Custom model ID…",
      subtitle: "Enter any exact Gemini model name",
    },
  ],
  gemini_api: [
    ...GEMINI_MODELS,
    {
      value: CUSTOM_MODEL,
      label: "Custom model ID…",
      subtitle: "Enter any exact Gemini API model name",
    },
  ],
  ollama_local: [
    { value: "qwen2.5:14b", label: "qwen2.5:14b", badge: "Local", subtitle: "Air-gap 14B local model" },
    { value: "qwen2.5:7b", label: "qwen2.5:7b", badge: "Fast", subtitle: "Lightweight local model" },
    { value: "llama3.3", label: "llama3.3", badge: "Local", subtitle: "Meta Llama 3.3 local" },
    { value: "deepseek-r1:14b", label: "deepseek-r1:14b", badge: "Reason", subtitle: "Local reasoning model" },
    {
      value: CUSTOM_MODEL,
      label: "Custom model ID…",
      subtitle: "Enter any installed `ollama list` tag",
    },
  ],
};

export function isCliProvider(kind: AiProviderKind): boolean {
  return kind === "claude_cli" || kind === "codex_cli" || kind === "gemini_cli";
}

export function isClaudeProvider(kind: AiProviderKind): boolean {
  return kind === "claude_cli" || kind === "anthropic_api";
}

export function isCliDefaultValue(value: string | null | undefined): boolean {
  if (!value) return true;
  const norm = value.trim().toLowerCase();
  return (
    norm === "" ||
    norm === CLI_DEFAULT_MODEL ||
    norm === "default" ||
    norm === "claude-subscription" ||
    norm === "codex-subscription" ||
    norm === "gemini-subscription"
  );
}

export function getDefaultModelForProvider(kind: AiProviderKind): string {
  switch (kind) {
    case "claude_cli":
    case "anthropic_api":
      return DEFAULT_CLAUDE_MODEL;
    case "codex_cli":
    case "gemini_cli":
      return CLI_DEFAULT_MODEL;
    case "open_ai_compatible_api":
      return "gpt-6.3-astra";
    case "gemini_api":
      return "gemini-4-neon";
    case "ollama_local":
      return "qwen2.5:14b";
  }
}

export function formatModelOptionLabel(option: AiModelPreset): string {
  return option.badge ? `${option.label} - ${option.badge}` : option.label;
}

/**
 * Merges curated presets with any live/detected models while preserving curated
 * ordering (keeping Claude 5.5 & 5.2 ahead of 5.6 and rolling aliases, and
 * keeping `CLI default` / `Custom model ID…` anchored at the bottom).
 */
export function buildProviderModelOptions(
  kind: AiProviderKind,
  liveModels?: readonly AiModelInfoDto[],
  detectedModels?: readonly string[],
): readonly AiModelPreset[] {
  const base = PROVIDER_MODEL_PRESETS[kind] ?? [];
  const head: AiModelPreset[] = [];
  const tail: AiModelPreset[] = [];
  for (const preset of base) {
    if (preset.value === CLI_DEFAULT_MODEL || preset.value === CUSTOM_MODEL) {
      tail.push(preset);
    } else {
      head.push(preset);
    }
  }

  const seen = new Set<string>(base.map((p) => p.value));
  const extras: AiModelPreset[] = [];
  const installed: AiModelPreset[] = [];

  if (kind === "ollama_local" && detectedModels && detectedModels.length > 0) {
    const installedSeen = new Set<string>();
    for (const id of detectedModels) {
      const trimmed = id.trim();
      if (!trimmed || installedSeen.has(trimmed)) continue;
      installedSeen.add(trimmed);
      installed.push({
        value: trimmed,
        label: trimmed,
        badge: "Installed",
        subtitle: "Detected via local Ollama server",
      });
    }
    const filteredHead = head.filter((p) => !installedSeen.has(p.value));
    return [...installed, ...filteredHead, ...tail];
  }

  for (const id of detectedModels ?? []) {
    const trimmed = id.trim();
    if (!trimmed || isCliDefaultValue(trimmed) || seen.has(trimmed)) continue;
    seen.add(trimmed);
    extras.push({ value: trimmed, label: trimmed, badge: "Detected" });
  }

  for (const m of liveModels ?? []) {
    const trimmed = m.id.trim();
    if (!trimmed || isCliDefaultValue(trimmed) || seen.has(trimmed)) continue;
    seen.add(trimmed);
    extras.push({
      value: trimmed,
      label: m.label || trimmed,
      badge: m.local ? "Local" : m.supports_vision ? "Vision" : undefined,
    });
  }

  return [...head, ...extras, ...tail];
}

export function resolveEffectiveModel(choice: string, customModelValue: string): string | null {
  if (isCliDefaultValue(choice)) return null;
  if (choice === CUSTOM_MODEL) {
    const trimmed = customModelValue.trim();
    return isCliDefaultValue(trimmed) ? null : trimmed;
  }
  return choice.trim() || null;
}

export function resolvePickerChoice(
  kind: AiProviderKind,
  savedValue: string | null | undefined,
  options: readonly AiModelPreset[],
): { readonly choice: string; readonly custom: string } {
  const trimmed = (savedValue ?? "").trim();
  if (isCliDefaultValue(trimmed)) {
    if (isCliProvider(kind)) {
      return { choice: CLI_DEFAULT_MODEL, custom: "" };
    }
    return { choice: getDefaultModelForProvider(kind), custom: "" };
  }
  const exact = options.find((opt) => opt.value === trimmed);
  if (exact && exact.value !== CUSTOM_MODEL) {
    return { choice: exact.value, custom: "" };
  }
  return { choice: CUSTOM_MODEL, custom: trimmed };
}

/**
 * Returns true when the active Claude selection targets 5.6 or a rolling alias
 * (`opus`/`sonnet`) that resolves to 5.6, so the UI can show a quiet inline
 * note with one-click buttons to switch to `claude-sonnet-5-5` or
 * `claude-opus-5-5`.
 */
export function isClaude56OrRollingSelection(
  kind: AiProviderKind,
  choice: string,
  customModelValue: string,
): boolean {
  if (!isClaudeProvider(kind)) return false;
  const eff = resolveEffectiveModel(choice, customModelValue);
  if (!eff) return false;
  const norm = eff.toLowerCase();
  return (
    norm === "opus" ||
    norm === "sonnet" ||
    norm.startsWith("claude-opus-5-6") ||
    norm.startsWith("claude-sonnet-5-6")
  );
}
