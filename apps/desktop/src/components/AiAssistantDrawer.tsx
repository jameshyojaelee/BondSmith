import React, { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { listen } from "@tauri-apps/api/event";
import {
  aiChatCancel,
  aiChatStream,
  aiCompactHandoff,
  aiDetectProviders,
  aiLaunchCliLogin,
  aiListModels,
  aiSaveSettings,
  aiTestConnection,
  mcpGetHubInfo,
  mcpInstallClientConfig,
  mcpToggleLiveBridge,
  type AiChatMessage,
  type AiConnectionTestDto,
  type AiImageAttachment,
  type AiModelInfoDto,
  type AiProviderKind,
  type AiProvidersInfo,
  type AiSettingsSummary,
  type AiStreamEvent,
  type AiStreamMessage,
  type AiToolCall,
  type DetectedProvider,
  type McpClientKind,
  type McpHubInfo,
} from "../ipc/client";
import { hasNativeBondSmithPlugin } from "../ipc/osiBridge";
import {
  CUSTOM_MODEL,
  DEFAULT_CLAUDE_MODEL,
  buildProviderModelOptions,
  formatModelOptionLabel,
  getDefaultModelForProvider,
  isClaude56OrRollingSelection,
  isClaudeProvider,
  isCliDefaultValue,
  isCliProvider,
  resolveEffectiveModel,
  resolvePickerChoice,
} from "../data/aiModels";
import { MarkdownChem } from "./MarkdownChem";
import { DEFAULT_PANE_LAYOUT, ResizeHandle } from "./ResizeHandle";

type DrawerTab = "assistant" | "providers" | "mcp";

export interface PendingAiPrompt {
  readonly id: number;
  readonly prompt: string;
  readonly focusProvidersIfUnready?: boolean;
}

export interface InjectedAiMessage {
  readonly id: number;
  readonly content: string;
  readonly meta?: string;
}

import {
  buildStructureReviewPrompt,
  type StructureReviewContext,
} from "./aiPrompts";
export { buildStructureReviewPrompt, type StructureReviewContext };

interface RunningToolBadge {
  readonly name: string;
  readonly done: boolean;
  readonly summary?: string;
}

interface ChatEntry {
  readonly id: number;
  readonly role: "user" | "assistant" | "error";
  readonly content: string;
  readonly thinking?: string;
  readonly thinkingSeconds?: number;
  readonly handoffBadge?: string;
  readonly hiddenFromUi?: boolean;
  readonly images?: readonly AiImageAttachment[];
  readonly toolCalls?: readonly AiToolCall[];
  readonly runningTools?: readonly RunningToolBadge[];
  readonly streaming?: boolean;
  readonly statusPhase?: string;
  readonly sceneChanged?: boolean;
  readonly meta?: string;
}

export interface AiAssistantDrawerProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly activeCompoundId: string | null;
  readonly appVersion: string;
  readonly updateAvailable: boolean;
  readonly onSceneChanged: () => Promise<void>;
  readonly onUndoAiEdit: () => Promise<void>;
  readonly onOpenUpdates: () => void;
  readonly onToast: (kind: "ok" | "info" | "error", text: string) => void;
  readonly pendingAiPrompt?: PendingAiPrompt | null;
  readonly onConsumePendingAiPrompt?: (id: number) => void;
  readonly structureContext?: StructureReviewContext;
  readonly blockingModalOpen?: boolean;
  // v0.5-v1.0 Rich Chemistry Markdown, Click-to-Jump, CASE Referee & Per-Study History
  readonly onJumpToAtom?: (atomId: string) => void;
  readonly onJumpToPpm?: (ppm: number) => void;
  readonly onJumpToCorrelation?: (correlation: string) => void;
  readonly onOpenCaseReferee?: () => void;
  readonly injectedAssistantMessage?: InjectedAiMessage | null;
  readonly onConsumeInjectedMessage?: (id: number) => void;
  readonly studyKey?: string;
  readonly studyResetSeq?: number;
  readonly widthPx?: number;
  readonly onResizeWidth?: (nextPx: number) => void;
  readonly resizable?: boolean;
}

interface ProviderCard {
  readonly kind: AiProviderKind;
  readonly title: string;
  readonly blurb: string;
}

const PROVIDER_CARDS: readonly ProviderCard[] = [
  { kind: "claude_cli", title: "Claude Subscription CLI", blurb: "Pro / Max / Team via the local `claude` CLI" },
  { kind: "codex_cli", title: "ChatGPT / Codex CLI", blurb: "Plus / Pro / Team via the local `codex` CLI" },
  { kind: "gemini_cli", title: "Gemini CLI", blurb: "Google AI Pro / Ultra via the local `gemini` CLI" },
  { kind: "ollama_local", title: "Ollama (Local Offline)", blurb: "Runs entirely on this machine" },
  { kind: "anthropic_api", title: "Anthropic API", blurb: "Your own API key, direct HTTPS" },
  { kind: "open_ai_compatible_api", title: "OpenAI / OpenRouter / Custom", blurb: "Any OpenAI-compatible endpoint" },
  { kind: "gemini_api", title: "Google Gemini API", blurb: "Your own API key, direct HTTPS" },
];

const QUICK_ACTIONS: readonly { readonly label: string; readonly prompt: string }[] = [
  {
    label: "Draft Reaction Scheme",
    prompt:
      "Draft a clean publication-style reaction scheme on the canvas around the active compound using build_reaction_scheme: reactant → product with reagents above the arrow and conditions below. Keep it to one row.",
  },
  {
    label: "Highlight Reactive Site",
    prompt:
      "Identify the most reactive site of the active structure and highlight it with style_and_annotate_scene (one colored atom badge plus a short callout). Briefly explain the reasoning.",
  },
  {
    label: "Check NMR vs Structure",
    prompt:
      "Use inspect_study to find the loaded 1D NMR experiment, then run check_nmr_structure_consistency against the active structure. Summarize matched regions, solvent peaks and discrepancies, and state that shift windows are heuristic checks.",
  },
  {
    label: "Experimental & HRMS Text",
    prompt:
      "Write an Experimental Section entry for the active compound with draft_experimental_section, including calculated HRMS (ESI) [M+H]+ and [M+Na]+ values.",
  },
  {
    label: "Review Structure & Warnings",
    prompt: "__REVIEW_STRUCTURE__",
  },
  {
    label: "Rank Isomers (CASE)",
    prompt: "__CASE_REFEREE__",
  },
];

const CASE_FALLBACK_PROMPT =
  "Run a Computer-Assisted Structure Elucidation (CASE) isomer ranking on the active study: inspect HRMS, 1H/13C NMR, and any 2D correlations (HSQC, HMBC, COSY, NOESY), compare candidate constitutional or stereoisomers, and report a ranked evidence table citing atoms like [C4] and shifts like [δ 7.26].";

const CHAT_STORAGE_PREFIX = "bondsmith:ai-chat:v1:";
const CHAT_STORAGE_MAX_ENTRIES = 40;
const CHAT_STORAGE_MAX_CHARS_PER_MSG = 12000;
const CHAT_STORAGE_MAX_BYTES = 64 * 1024;

interface PersistedChatEntry {
  readonly id: number;
  readonly role: "user" | "assistant" | "error";
  readonly content: string;
  readonly thinking?: string;
  readonly thinkingSeconds?: number;
  readonly handoffBadge?: string;
  readonly hiddenFromUi?: boolean;
  readonly toolCalls?: readonly AiToolCall[];
  readonly meta?: string;
}

function fnv1a64Hex(input: string): string {
  let hash = 0xcbf29ce484222325n;
  const prime = 0x100000001b3n;
  const mask = 0xffffffffffffffffn;
  const bytes = new TextEncoder().encode(input);
  for (let i = 0; i < bytes.length; i++) {
    hash ^= BigInt(bytes[i]!);
    hash = (hash * prime) & mask;
  }
  return hash.toString(16).padStart(16, "0");
}

function chatStorageKey(studyKey?: string): string | null {
  const clean = studyKey?.trim();
  if (!clean) return null;
  return `${CHAT_STORAGE_PREFIX}${fnv1a64Hex(clean)}`;
}

function loadStudyChatHistory(studyKey?: string): readonly ChatEntry[] {
  const key = chatStorageKey(studyKey);
  if (!key || typeof window === "undefined") return [];
  try {
    const raw = window.localStorage.getItem(key);
    if (!raw || raw.length > CHAT_STORAGE_MAX_BYTES * 2) return [];
    const parsed: unknown = JSON.parse(raw);
    if (!Array.isArray(parsed)) return [];
    const valid: ChatEntry[] = [];
    for (const item of parsed) {
      if (typeof item !== "object" || item === null) continue;
      const obj = item as Record<string, unknown>;
      const role = obj.role;
      if (role !== "user" && role !== "assistant" && role !== "error") continue;
      if (typeof obj.content !== "string") continue;
      const id = typeof obj.id === "number" && Number.isFinite(obj.id) ? obj.id : valid.length + 1;
      const toolCalls = Array.isArray(obj.toolCalls)
        ? obj.toolCalls.filter(
            (tc): tc is AiToolCall =>
              typeof tc === "object" &&
              tc !== null &&
              typeof (tc as Record<string, unknown>).name === "string" &&
              typeof (tc as Record<string, unknown>).summary === "string" &&
              typeof (tc as Record<string, unknown>).ok === "boolean",
          )
        : undefined;
      valid.push({
        id,
        role,
        content: obj.content.slice(0, CHAT_STORAGE_MAX_CHARS_PER_MSG),
        ...(typeof obj.thinking === "string" && obj.thinking.length > 0
          ? { thinking: obj.thinking.slice(0, 4000) }
          : {}),
        ...(typeof obj.thinkingSeconds === "number" && Number.isFinite(obj.thinkingSeconds)
          ? { thinkingSeconds: obj.thinkingSeconds }
          : {}),
        ...(typeof obj.handoffBadge === "string" ? { handoffBadge: obj.handoffBadge } : {}),
        ...(obj.hiddenFromUi === true ? { hiddenFromUi: true } : {}),
        ...(toolCalls && toolCalls.length > 0 ? { toolCalls } : {}),
        ...(typeof obj.meta === "string" ? { meta: obj.meta } : {}),
      });
    }
    return valid.slice(-CHAT_STORAGE_MAX_ENTRIES);
  } catch {
    return [];
  }
}

function saveStudyChatHistory(studyKey: string | undefined, entries: readonly ChatEntry[]): void {
  const key = chatStorageKey(studyKey);
  if (!key || typeof window === "undefined") return;
  try {
    // Strip transient streaming state and image attachments; cap count & serialized bytes.
    const compact: PersistedChatEntry[] = entries
      .filter((m) => !m.streaming && m.content.trim().length > 0)
      .slice(-CHAT_STORAGE_MAX_ENTRIES)
      .map((m) => ({
        id: m.id,
        role: m.role,
        content:
          m.content.length > CHAT_STORAGE_MAX_CHARS_PER_MSG
            ? `${m.content.slice(0, CHAT_STORAGE_MAX_CHARS_PER_MSG)}…`
            : m.content,
        ...(m.thinking ? { thinking: m.thinking.slice(0, 4000) } : {}),
        ...(typeof m.thinkingSeconds === "number" ? { thinkingSeconds: m.thinkingSeconds } : {}),
        ...(m.handoffBadge ? { handoffBadge: m.handoffBadge } : {}),
        ...(m.hiddenFromUi ? { hiddenFromUi: true } : {}),
        ...(m.toolCalls && m.toolCalls.length > 0 ? { toolCalls: m.toolCalls } : {}),
        ...(m.meta ? { meta: m.meta } : {}),
      }));
    if (compact.length === 0) {
      window.localStorage.removeItem(key);
      return;
    }
    let trimmed = compact;
    let serialized = JSON.stringify(trimmed);
    while (serialized.length > CHAT_STORAGE_MAX_BYTES && trimmed.length > 1) {
      trimmed = trimmed.slice(1);
      serialized = JSON.stringify(trimmed);
    }
    if (serialized.length <= CHAT_STORAGE_MAX_BYTES) {
      window.localStorage.setItem(key, serialized);
    }
  } catch {
    // Ignore storage quota or private browsing restrictions.
  }
}

function clearStudyChatHistory(studyKey?: string): void {
  const key = chatStorageKey(studyKey);
  if (!key || typeof window === "undefined") return;
  try {
    window.localStorage.removeItem(key);
  } catch {
    // Ignore storage restrictions.
  }
}

const BARE_ATOM_CITE_RE =
  /\[((?:Cl|Br|Si|Se|Na|Li|Mg|Ca|Fe|Cu|Zn|Pd|Pt|[CHNOPSFBI])-?\d+[a-z']?)\](?!\()/g;

/**
 * Normalizes bare chemistry atom labels like `[C4]` or `[H-5]` (outside fenced/inline code)
 * into `[atom:C4]` so `MarkdownChem` renders them as clickable canvas-jump pills alongside
 * `[a_4]`, `[atom:...]`, `[δ 7.26]`, and `[HMBC: ...]`.
 */
function preprocessChemCitations(markdown: string): string {
  if (!markdown || !markdown.includes("[")) return markdown;
  const parts = markdown.split(/(```[\s\S]*?```|`[^`\n]+`)/g);
  for (let i = 0; i < parts.length; i += 2) {
    const seg = parts[i];
    if (seg) {
      parts[i] = seg.replace(BARE_ATOM_CITE_RE, "[atom:$1]");
    }
  }
  return parts.join("");
}

const MCP_CLIENTS: readonly { readonly id: McpClientKind; readonly label: string; readonly installable: boolean }[] = [
  { id: "claude_desktop", label: "Claude Desktop", installable: true },
  { id: "claude_code", label: "Claude Code", installable: false },
  { id: "cursor", label: "Cursor", installable: true },
  { id: "open_ai_codex", label: "OpenAI Codex", installable: false },
  { id: "gemini_cli", label: "Gemini CLI", installable: false },
  { id: "vs_code_windsurf", label: "VS Code", installable: false },
  { id: "windsurf", label: "Windsurf", installable: false },
];

const ALLOWED_MIMES = new Set(["image/png", "image/jpeg", "image/webp"]);

function isCli(kind: AiProviderKind): boolean {
  return isCliProvider(kind);
}

function hasApiKey(kind: AiProviderKind): boolean {
  return kind === "anthropic_api" || kind === "open_ai_compatible_api" || kind === "gemini_api";
}

function hasBaseUrl(kind: AiProviderKind): boolean {
  return kind === "open_ai_compatible_api" || kind === "ollama_local";
}

function isLoopbackUrl(url: string): boolean {
  return /^https?:\/\/(127\.0\.0\.1|localhost|\[::1\])(:|\/|$)/i.test(url.trim());
}

function privacyBadge(kind: AiProviderKind, s: AiSettingsSummary | null): { label: string; tone: string } {
  if (kind === "ollama_local") return { label: "100% Local Offline", tone: "is-local" };
  if (kind === "open_ai_compatible_api" && s && isLoopbackUrl(s.openai_base_url ?? "")) {
    return { label: "100% Local Offline", tone: "is-local" };
  }
  if (isCli(kind)) return { label: "Subscription CLI", tone: "is-cli" };
  return { label: "Direct HTTPS", tone: "is-https" };
}

function redactedKey(kind: AiProviderKind, s: AiSettingsSummary | null): string | null {
  if (!s) return null;
  if (kind === "anthropic_api") return s.anthropic_key_redacted ?? null;
  if (kind === "open_ai_compatible_api") return s.openai_key_redacted ?? null;
  if (kind === "gemini_api") return s.gemini_key_redacted ?? null;
  return null;
}

function savedModel(kind: AiProviderKind, s: AiSettingsSummary | null): string {
  if (!s) return "";
  switch (kind) {
    case "anthropic_api":
      return s.anthropic_model ?? "";
    case "open_ai_compatible_api":
      return s.openai_model ?? "";
    case "gemini_api":
      return s.gemini_model ?? "";
    case "ollama_local":
      return s.ollama_model ?? "";
    case "claude_cli":
      return s.claude_cli_model ?? "";
    case "codex_cli":
      return s.codex_cli_model ?? "";
    case "gemini_cli":
      return s.gemini_cli_model ?? "";
    default:
      return "";
  }
}

function savedBaseUrl(kind: AiProviderKind, s: AiSettingsSummary | null): string {
  if (!s) return "";
  if (kind === "open_ai_compatible_api") return s.openai_base_url ?? "";
  if (kind === "ollama_local") return s.ollama_base_url ?? "";
  return "";
}

function isProviderReady(info: AiProvidersInfo): boolean {
  const active = info.settings.active_provider;
  const detected = info.providers.find((p) => p.kind === active);
  if (detected?.auth_status === "signed_in" || detected?.auth_status === "local_running" || detected?.auth_status === "api_key_configured") {
    return true;
  }
  if (detected?.auth_status === "signed_out" || detected?.auth_status === "not_installed" || detected?.auth_status === "desktop_only") {
    return false;
  }
  if (hasApiKey(active)) {
    if (redactedKey(active, info.settings)) return true;
    return Boolean(detected?.available && detected.mode === "local_server");
  }
  return Boolean(detected?.available);
}

function estimateContextLimitForModel(kind: AiProviderKind, model: string): number {
  const lower = model.trim().toLowerCase();
  if (lower.includes("[1m]") || lower.includes("1m")) return 1_000_000;
  if (kind === "gemini_cli" || kind === "gemini_api") return 1_000_000;
  if (kind === "claude_cli" || kind === "anthropic_api") return 200_000;
  if (kind === "codex_cli" || kind === "open_ai_compatible_api") {
    if (lower.includes("gemini")) return 1_000_000;
    if (lower.includes("gpt-5") || lower.includes("gpt-6") || lower.includes("o3") || lower.includes("o4") || lower.includes("codex")) {
      return 272_000;
    }
    if (lower.includes("claude")) return 200_000;
    return 128_000;
  }
  return lower.includes("qwen3") || lower.includes("deepseek") ? 65_536 : 32_768;
}

function isDetectedReady(p: DetectedProvider | undefined, s: AiSettingsSummary | null): boolean {
  if (!p) return false;
  if (p.auth_status === "signed_in" || p.auth_status === "local_running" || p.auth_status === "api_key_configured") {
    return true;
  }
  if (p.auth_status === "signed_out" || p.auth_status === "not_installed" || p.auth_status === "desktop_only") {
    return false;
  }
  if (hasApiKey(p.kind)) {
    return Boolean(redactedKey(p.kind, s) || (p.available && p.mode === "local_server"));
  }
  return p.available;
}

function shortProviderLabel(kind: AiProviderKind): string {
  switch (kind) {
    case "claude_cli":
      return "Claude";
    case "codex_cli":
      return "Codex";
    case "gemini_cli":
      return "Gemini";
    case "ollama_local":
      return "Ollama";
    case "anthropic_api":
      return "Anthropic";
    case "open_ai_compatible_api":
      return "OpenAI";
    case "gemini_api":
      return "Gemini API";
    default:
      return kind;
  }
}

function errorText(err: unknown): string {
  if (err instanceof Error) return err.message;
  return typeof err === "string" ? err : JSON.stringify(err);
}

function appendStoppedSuffix(text: string): string {
  const trimmed = text.trimEnd();
  if (!trimmed) return "(stopped)";
  if (/\(stopped\)$/i.test(trimmed)) return trimmed;
  return `${trimmed} (stopped)`;
}

async function copyText(text: string): Promise<boolean> {
  try {
    await navigator.clipboard.writeText(text);
    return true;
  } catch {
    return false;
  }
}

function fileToImageAttachment(file: Blob): Promise<AiImageAttachment | null> {
  return new Promise((resolve) => {
    const mime = file.type.toLowerCase();
    if (!ALLOWED_MIMES.has(mime)) {
      resolve(null);
      return;
    }
    const reader = new FileReader();
    reader.onload = () => {
      const result = typeof reader.result === "string" ? reader.result : "";
      const comma = result.indexOf(",");
      if (comma < 0) {
        resolve(null);
        return;
      }
      resolve({
        mime_type: mime as AiImageAttachment["mime_type"],
        base64_data: result.slice(comma + 1),
      });
    };
    reader.onerror = () => resolve(null);
    reader.readAsDataURL(file);
  });
}

export const AiAssistantDrawer: React.FC<AiAssistantDrawerProps> = ({
  open,
  onClose,
  activeCompoundId,
  appVersion,
  updateAvailable,
  onSceneChanged,
  onUndoAiEdit,
  onOpenUpdates,
  onToast,
  pendingAiPrompt = null,
  onConsumePendingAiPrompt,
  structureContext,
  blockingModalOpen = false,
  onJumpToAtom,
  onJumpToPpm,
  onJumpToCorrelation,
  onOpenCaseReferee,
  injectedAssistantMessage = null,
  onConsumeInjectedMessage,
  studyKey,
  studyResetSeq = 0,
  widthPx,
  onResizeWidth,
  resizable = true,
}) => {
  const [tab, setTab] = useState<DrawerTab>("assistant");
  const [providers, setProviders] = useState<AiProvidersInfo | null>(null);
  const [detecting, setDetecting] = useState(false);
  const [liveModels, setLiveModels] = useState<readonly AiModelInfoDto[]>([]);
  const [loadingModels, setLoadingModels] = useState(false);
  const [connTest, setConnTest] = useState<AiConnectionTestDto | null>(null);
  const [testingConn, setTestingConn] = useState(false);

  const [hub, setHub] = useState<McpHubInfo | null>(null);
  const [chatState, setChatState] = useState<{
    readonly studyKey: string | undefined;
    readonly resetSeq: number;
    readonly entries: readonly ChatEntry[];
  }>(() => ({
    studyKey,
    resetSeq: studyResetSeq,
    entries: loadStudyChatHistory(studyKey),
  }));
  const messages = chatState.entries;
  const setMessages = useCallback(
    (updater: readonly ChatEntry[] | ((prev: readonly ChatEntry[]) => readonly ChatEntry[])) => {
      setChatState((cur) => ({
        studyKey: cur.studyKey,
        resetSeq: cur.resetSeq,
        entries: typeof updater === "function" ? updater(cur.entries) : updater,
      }));
    },
    [],
  );
  const [prompt, setPrompt] = useState("");
  const [attachments, setAttachments] = useState<readonly AiImageAttachment[]>([]);
  const [busy, setBusy] = useState(false);
  const [elapsedSec, setElapsedSec] = useState(0);
  const streamStartedAtRef = useRef<number | null>(null);
  const [activeRequestId, setActiveRequestId] = useState<string | null>(null);
  const [expanded, setExpanded] = useState<Readonly<Record<string, boolean>>>({});
  const [selectedKind, setSelectedKind] = useState<AiProviderKind | null>(null);
  const [modelChoice, setModelChoice] = useState<string>(DEFAULT_CLAUDE_MODEL);
  const [customModelDraft, setCustomModelDraft] = useState("");
  const [baseUrlDraft, setBaseUrlDraft] = useState("");
  const [keyDraft, setKeyDraft] = useState("");
  const [saving, setSaving] = useState(false);
  const [mcpClient, setMcpClient] = useState<McpClientKind>("claude_desktop");
  const [bridgeBusy, setBridgeBusy] = useState(false);
  const [connectBanner, setConnectBanner] = useState<string | null>(null);
  const [thinkingExpanded, setThinkingExpanded] = useState<Readonly<Record<number, boolean>>>({});
  const [switcherOpen, setSwitcherOpen] = useState(false);
  const [switcherProvider, setSwitcherProvider] = useState<AiProviderKind | null>(null);
  const [compacting, setCompacting] = useState(false);
  const [signingInKind, setSigningInKind] = useState<AiProviderKind | null>(null);
  const [signInBanner, setSignInBanner] = useState<{
    readonly kind: AiProviderKind;
    readonly message: string;
    readonly url?: string | null;
    readonly commandHint?: string;
  } | null>(null);

  const busyRef = useRef(false);
  const handledPendingIdRef = useRef<number | null>(null);
  const handledInjectedIdRef = useRef<number | null>(null);
  const activeReqRef = useRef<{ requestId: string; entryId: number } | null>(null);
  const thinkingStartedAtRef = useRef<number | null>(null);
  const signInPollTimerRef = useRef<number | null>(null);
  const cancelledReqIdsRef = useRef<Set<string>>(new Set());
  const listenerReadyRef = useRef<Promise<void>>(Promise.resolve());
  const modelDraftTouchedRef = useRef(false);
  const loadedStudyKeyRef = useRef<string | undefined>(studyKey);
  const prevResetSeqRef = useRef<number>(studyResetSeq);
  const seqRef = useRef(
    chatState.entries.reduce((maxId, entry) => (entry.id > maxId ? entry.id : maxId), 0),
  );
  const listRef = useRef<HTMLDivElement | null>(null);
  const inputRef = useRef<HTMLTextAreaElement | null>(null);
  const fileInputRef = useRef<HTMLInputElement | null>(null);

  const settings = providers?.settings ?? null;
  const activeKind: AiProviderKind = settings?.active_provider ?? "claude_cli";
  const activeTitle = PROVIDER_CARDS.find((c) => c.kind === activeKind)?.title ?? "Claude Subscription CLI";
  const activeSavedModel = savedModel(activeKind, settings);
  const activeDisplayModel =
    activeSavedModel || (isClaudeProvider(activeKind) ? DEFAULT_CLAUDE_MODEL : isCli(activeKind) ? "CLI default" : "");
  const badge = privacyBadge(activeKind, settings);
  const showActiveClaude56Hint = isClaude56OrRollingSelection(activeKind, activeSavedModel, "");

  const detect = useCallback(async () => {
    setDetecting(true);
    try {
      const info = await aiDetectProviders();
      if (info && Array.isArray(info.providers) && info.settings) setProviders(info);
    } catch (err) {
      onToast("error", `Provider detection failed: ${errorText(err)}`);
    } finally {
      setDetecting(false);
    }
  }, [onToast]);

  const refreshModels = useCallback(async () => {
    setLoadingModels(true);
    try {
      const list = await aiListModels();
      setLiveModels(list);
    } catch {
      setLiveModels([]);
    } finally {
      setLoadingModels(false);
    }
  }, []);

  const runTestConnection = useCallback(async () => {
    setTestingConn(true);
    setConnTest(null);
    try {
      const res = await aiTestConnection();
      const normalizedModels: AiModelInfoDto[] = Array.isArray(res.models)
        ? res.models
            .map((entry: AiModelInfoDto | string) =>
              typeof entry === "string"
                ? { id: entry, label: entry, supports_vision: false, local: false }
                : entry,
            )
            .filter((m): m is AiModelInfoDto => Boolean(m && typeof m.id === "string"))
        : [];
      setConnTest({ ...res, models: normalizedModels });
      if (normalizedModels.length > 0) {
        setLiveModels((prev) => (prev.length > 0 ? prev : normalizedModels));
      }
      if (res.ok) {
        onToast("ok", `AI connection OK (${res.latency_ms.toFixed(0)} ms)`);
      } else {
        onToast("error", `Connection check: ${res.summary}`);
      }
    } catch (err) {
      const msg = errorText(err);
      setConnTest({ ok: false, latency_ms: 0, summary: msg, detected_version: null, models: [] });
      onToast("error", `Connection test failed: ${msg}`);
    } finally {
      setTestingConn(false);
    }
  }, [onToast]);

  const loadHub = useCallback(async () => {
    try {
      const info = await mcpGetHubInfo();
      if (info && Array.isArray(info.snippets)) setHub(info);
    } catch (err) {
      onToast("error", `MCP Hub unavailable: ${errorText(err)}`);
    }
  }, [onToast]);

  // Keep streaming AI listener mounted cleanly so open-and-send never races listener registration
  useEffect(() => {
    if (!hasNativeBondSmithPlugin()) {
      listenerReadyRef.current = Promise.resolve();
      return;
    }
    let disposed = false;
    let unlisten: (() => void) | null = null;
    const readyPromise = listen<AiStreamEvent>("bondsmith://ai-stream", (event) => {
      const ev = event.payload;
      const cur = activeReqRef.current;
      if (!cur || ev.request_id !== cur.requestId) return;
      const entryId = cur.entryId;
      const evKind = ev.kind ?? (ev as { type?: AiStreamEvent["kind"] }).type;
      if (evKind === "delta" && ev.text) {
        const startedThink = thinkingStartedAtRef.current;
        const thinkSecs =
          startedThink !== null ? Math.max(0.1, (Date.now() - startedThink) / 1000) : undefined;
        if (startedThink !== null) {
          thinkingStartedAtRef.current = null;
        }
        setMessages((prev) =>
          prev.map((m) =>
            m.id === entryId
              ? {
                  ...m,
                  content: m.content + ev.text,
                  statusPhase: "Responding…",
                  ...(thinkSecs !== undefined && m.thinking && m.thinkingSeconds === undefined
                    ? { thinkingSeconds: thinkSecs }
                    : {}),
                }
              : m,
          ),
        );
      } else if (evKind === "thinking_delta" && ev.text) {
        if (thinkingStartedAtRef.current === null) {
          thinkingStartedAtRef.current = Date.now();
        }
        setMessages((prev) =>
          prev.map((m) =>
            m.id === entryId
              ? {
                  ...m,
                  thinking: (m.thinking ?? "") + ev.text,
                  statusPhase: "Reasoning…",
                }
              : m,
          ),
        );
      } else if (evKind === "status" && ev.phase) {
        setMessages((prev) =>
          prev.map((m) => (m.id === entryId ? { ...m, statusPhase: ev.phase } : m)),
        );
      } else if (evKind === "tool_start" && ev.name) {
        setMessages((prev) =>
          prev.map((m) =>
            m.id === entryId
              ? {
                  ...m,
                  statusPhase: `Running ${ev.name}…`,
                  runningTools: [
                    ...(m.runningTools ?? []),
                    { name: ev.name!, done: false },
                  ],
                }
              : m,
          ),
        );
      } else if (evKind === "tool_finish" && ev.name) {
        setMessages((prev) =>
          prev.map((m) =>
            m.id === entryId
              ? {
                  ...m,
                  statusPhase: "Analyzing tool output…",
                  runningTools: (m.runningTools ?? []).map((rt) =>
                    rt.name === ev.name && !rt.done
                      ? { ...rt, done: true, summary: ev.summary }
                      : rt,
                  ),
                }
              : m,
          ),
        );
      } else if (evKind === "error" && ev.message) {
        const wasCancelled =
          cancelledReqIdsRef.current.has(ev.request_id) || /cancel|abort|stopped/i.test(ev.message);
        setMessages((prev) =>
          prev.map((m) =>
            m.id === entryId
              ? wasCancelled
                ? {
                    ...m,
                    role: "assistant",
                    content: appendStoppedSuffix(m.content),
                    streaming: false,
                    runningTools: undefined,
                  }
                : { ...m, role: "error", content: ev.message!, streaming: false, runningTools: undefined }
              : m,
          ),
        );
      }
    })
      .then((fn) => {
        if (disposed) fn();
        else unlisten = fn;
      })
      .catch(() => undefined);
    listenerReadyRef.current = readyPromise;
    return () => {
      disposed = true;
      unlisten?.();
    };
  }, []);

  useEffect(() => {
    if (!open) return;
    if (!providers) void detect();
    if (tab === "providers") void refreshModels();
    if (tab === "mcp") void loadHub();
    window.setTimeout(() => inputRef.current?.focus(), 30);
  }, [open, tab]);

  useEffect(() => {
    if (!open || blockingModalOpen) return;
    const onKey = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        onClose();
      }
    };
    window.addEventListener("keydown", onKey, true);
    return () => window.removeEventListener("keydown", onKey, true);
  }, [open, blockingModalOpen, onClose]);

  useEffect(() => {
    listRef.current?.scrollTo({ top: listRef.current.scrollHeight });
  }, [messages, busy]);

  useEffect(() => {
    if (!busy) {
      streamStartedAtRef.current = null;
      setElapsedSec(0);
      return;
    }
    const started = streamStartedAtRef.current ?? Date.now();
    streamStartedAtRef.current = started;
    setElapsedSec(0);
    const id = window.setInterval(() => {
      setElapsedSec((Date.now() - started) / 1000);
    }, 100);
    return () => window.clearInterval(id);
  }, [busy]);

  // Reload per-study persisted chat history when `studyKey` or `studyResetSeq` changes.
  // - Only migrate the current in-memory transcript & keep an active stream alive when
  //   `studyResetSeq === prevResetSeqRef.current` (genuine Save / Save As of the SAME open study).
  // - Whenever `studyResetSeq !== prevResetSeqRef.current` (New, Open, Lab Example, Restore),
  //   always cancel any active stream immediately, never copy prior messages into the opened
  //   study's localStorage, and load the opened study's own persisted history.
  useEffect(() => {
    const keyChanged = loadedStudyKeyRef.current !== studyKey;
    const resetChanged = prevResetSeqRef.current !== studyResetSeq;
    if (!keyChanged && !resetChanged) return;

    loadedStudyKeyRef.current = studyKey;
    prevResetSeqRef.current = studyResetSeq;

    if (keyChanged && !resetChanged) {
      setChatState((cur) => {
        if (studyKey && !cur.entries.some((m) => m.streaming)) {
          saveStudyChatHistory(studyKey, cur.entries);
        }
        return { studyKey, resetSeq: studyResetSeq, entries: cur.entries };
      });
      return;
    }

    if (activeReqRef.current) {
      const staleReqId = activeReqRef.current.requestId;
      cancelledReqIdsRef.current.add(staleReqId);
      activeReqRef.current = null;
      setActiveRequestId(null);
      busyRef.current = false;
      setBusy(false);
      void aiChatCancel(staleReqId).catch(() => undefined);
    }

    const loaded = loadStudyChatHistory(studyKey);
    const maxLoadedId = loaded.reduce((acc, item) => (item.id > acc ? item.id : acc), 0);
    if (maxLoadedId > seqRef.current) {
      seqRef.current = maxLoadedId;
    }
    setChatState({ studyKey, resetSeq: studyResetSeq, entries: loaded });
  }, [studyKey, studyResetSeq]);

  // Persist non-streaming chat history ONLY when `chatState` belongs to the active study & reset epoch
  useEffect(() => {
    if (!studyKey || chatState.studyKey !== studyKey || chatState.resetSeq !== studyResetSeq) return;
    if (chatState.entries.some((m) => m.streaming)) return;
    saveStudyChatHistory(studyKey, chatState.entries);
  }, [studyKey, studyResetSeq, chatState]);

  const selectProvider = useCallback(
    (kind: AiProviderKind) => {
      if (kind !== selectedKind) {
        modelDraftTouchedRef.current = false;
      }
      const preserveModel = selectedKind === kind;
      setSelectedKind(kind);
      setConnTest(null);
      const detected = providers?.providers.find((p) => p.kind === kind);
      const savedUrl = savedBaseUrl(kind, settings);
      const savedMod = savedModel(kind, settings);
      const options = buildProviderModelOptions(
        kind,
        kind === activeKind ? liveModels : undefined,
        detected?.models,
      );
      const applyModel = (value: string | null | undefined) => {
        const resolved = resolvePickerChoice(kind, value, options);
        setModelChoice(resolved.choice);
        setCustomModelDraft(resolved.custom);
      };
      if (
        kind === "open_ai_compatible_api" &&
        detected?.available &&
        detected.mode === "local_server" &&
        !redactedKey(kind, settings)
      ) {
        setBaseUrlDraft(isLoopbackUrl(savedUrl) ? savedUrl : "http://127.0.0.1:1234/v1");
        if (!preserveModel) applyModel(detected.models?.[0] || savedMod);
      } else if (
        kind === "ollama_local" &&
        detected?.models?.length &&
        (!savedMod || !detected.models.includes(savedMod))
      ) {
        setBaseUrlDraft(savedUrl);
        if (!preserveModel) applyModel(detected.models[0]!);
      } else {
        if (!preserveModel) {
          const initial =
            savedMod === "" && settings === null ? getDefaultModelForProvider(kind) : savedMod;
          applyModel(initial);
        }
        setBaseUrlDraft(savedUrl);
      }
      setKeyDraft("");
    },
    [activeKind, liveModels, providers, selectedKind, settings],
  );

  useEffect(() => {
    if (!open || tab !== "providers") return;
    if (selectedKind === null && providers) {
      selectProvider(activeKind);
    }
  }, [open, tab, selectedKind, providers, activeKind, selectProvider]);

  const save = useCallback(
    async (clearKey: boolean) => {
      if (!selectedKind) return;
      const effectiveModel = resolveEffectiveModel(modelChoice, customModelDraft);
      if (modelChoice === CUSTOM_MODEL && !effectiveModel) {
        onToast("error", "Enter a custom model ID or select a preset");
        return;
      }
      setSaving(true);
      try {
        const summary = await aiSaveSettings({
          provider: selectedKind,
          model: effectiveModel,
          base_url: baseUrlDraft.trim() || null,
          api_key: keyDraft.trim() || null,
          clear_api_key: clearKey,
        });
        modelDraftTouchedRef.current = false;
        setKeyDraft("");
        setProviders((prev) => (prev ? { ...prev, settings: summary } : prev));
        setConnectBanner(null);
        const title = PROVIDER_CARDS.find((c) => c.kind === selectedKind)?.title ?? selectedKind;
        onToast("ok", clearKey ? `Cleared API key · ${title}` : `Active AI provider: ${title}`);
        void refreshModels();
      } catch (err) {
        onToast("error", `Save failed: ${errorText(err)}`);
      } finally {
        setSaving(false);
      }
    },
    [selectedKind, modelChoice, customModelDraft, baseUrlDraft, keyDraft, onToast, refreshModels],
  );

  const quickSwitchClaudeModel = useCallback(
    async (targetModel: "claude-sonnet-5-5" | "claude-opus-5-5", persistImmediately: boolean) => {
      if (!persistImmediately) {
        modelDraftTouchedRef.current = true;
        setModelChoice(targetModel);
        setCustomModelDraft("");
        return;
      }
      setSaving(true);
      try {
        const summary = await aiSaveSettings({
          provider: activeKind,
          model: targetModel,
        });
        setProviders((prev) => (prev ? { ...prev, settings: summary } : prev));
        if (selectedKind === activeKind) {
          setModelChoice(targetModel);
          setCustomModelDraft("");
        }
        onToast("ok", `Switched Claude model to ${targetModel}`);
      } catch (err) {
        onToast("error", `Switch failed: ${errorText(err)}`);
      } finally {
        setSaving(false);
      }
    },
    [activeKind, selectedKind, onToast],
  );

  const cancelStream = useCallback(
    async (silent = false) => {
      const cur = activeReqRef.current;
      const reqId = cur?.requestId ?? activeRequestId;
      if (!reqId) return;
      cancelledReqIdsRef.current.add(reqId);
      if (cur) {
        const stoppedEntryId = cur.entryId;
        setMessages((prev) =>
          prev.map((m) =>
            m.id === stoppedEntryId
              ? {
                  ...m,
                  role: "assistant",
                  content: appendStoppedSuffix(m.content),
                  streaming: false,
                  runningTools: undefined,
                }
              : m,
          ),
        );
      }
      activeReqRef.current = null;
      setActiveRequestId(null);
      busyRef.current = false;
      setBusy(false);
      await aiChatCancel(reqId);
      if (!silent) onToast("info", "Stopped AI generation");
    },
    [activeRequestId, onToast],
  );

  const send = useCallback(
    async (text: string, opts?: { readonly includeAttachments?: boolean }) => {
      const trimmed = text.trim();
      const includeAttachments = opts?.includeAttachments !== false;
      const attached = includeAttachments ? attachments : [];
      if ((!trimmed && attached.length === 0) || busyRef.current) return;
      busyRef.current = true;

      const cleanEntries: ChatEntry[] = [];
      for (let i = 0; i < messages.length; i++) {
        const m = messages[i]!;
        if (m.role === "error") continue;
        if (m.role === "user" && messages[i + 1]?.role === "error") continue;
        cleanEntries.push(m);
      }
      // Handle `/compact [optional focus note]` slash command right in the chat box.
      if (/^\/compact(?:\s+([\s\S]*))?$/i.test(trimmed) && attached.length === 0) {
        const focusNote = trimmed.replace(/^\/compact\s*/i, "").trim() || null;
        busyRef.current = false;
        setPrompt("");
        await runCompactOrHandoff({
          toProvider: activeKind,
          toModel: activeSavedModel || activeDisplayModel,
          note: focusNote,
        });
        return;
      }
      const sliced = cleanEntries.slice(-12);
      while (sliced.length > 0 && sliced[0]!.role !== "user") {
        sliced.shift();
      }

      const streamMessages: AiStreamMessage[] = [
        ...sliced.map((m) => ({
          role: m.role as "user" | "assistant",
          content: m.content,
          ...(m.images && m.images.length > 0 ? { images: m.images } : {}),
        })),
        {
          role: "user",
          content: trimmed || "Transcribe this chemistry image into an editable BondSmith structure.",
          ...(attached.length > 0 ? { images: attached } : {}),
        },
      ];

      seqRef.current += 1;
      const userId = seqRef.current;
      seqRef.current += 1;
      const assistantId = seqRef.current;
      const requestId = `req_${Date.now()}_${assistantId}`;

      activeReqRef.current = { requestId, entryId: assistantId };
      thinkingStartedAtRef.current = null;
      streamStartedAtRef.current = Date.now();
      setElapsedSec(0);
      setActiveRequestId(requestId);
      setMessages((prev) => [
        ...prev,
        {
          id: userId,
          role: "user",
          content: trimmed || "[Attached image]",
          images: attached.length > 0 ? attached : undefined,
        },
        {
          id: assistantId,
          role: "assistant",
          content: "",
          runningTools: [],
          streaming: true,
          statusPhase: activeDisplayModel ? `Thinking (${activeDisplayModel})…` : "Thinking…",
        },
      ]);
      setPrompt("");
      if (includeAttachments && attached.length > 0) setAttachments([]);
      setBusy(true);

      try {
        void activeCompoundId;
        await listenerReadyRef.current;
        const res = await aiChatStream(requestId, streamMessages);
        // Ignore completion if user switched to a different study while streaming.
        if (activeReqRef.current?.requestId !== requestId) return;
        const wasCancelled = cancelledReqIdsRef.current.has(requestId) || res.cancelled === true;
        const meta = [res.provider_label, res.model].filter(Boolean).join(" · ");
        setMessages((prev) =>
          prev.map((m) => {
            if (m.id !== assistantId) return m;
            if (wasCancelled) {
              const preserved =
                m.content ||
                (res.assistant_text && !/^stopped by user\.?$/i.test(res.assistant_text.trim())
                  ? res.assistant_text
                  : "");
              return {
                ...m,
                role: "assistant",
                content: appendStoppedSuffix(preserved),
                toolCalls: Array.isArray(res.tool_calls) && res.tool_calls.length > 0 ? res.tool_calls : m.toolCalls,
                runningTools: undefined,
                streaming: false,
                meta: meta || m.meta,
              };
            }
            const finalThinkSecs =
              thinkingStartedAtRef.current !== null
                ? Math.max(0.1, (Date.now() - thinkingStartedAtRef.current) / 1000)
                : m.thinkingSeconds;
            return {
              ...m,
              content: res.assistant_text || m.content || "(no text reply)",
              ...(finalThinkSecs !== undefined && m.thinking ? { thinkingSeconds: finalThinkSecs } : {}),
              toolCalls: Array.isArray(res.tool_calls) ? res.tool_calls : [],
              runningTools: undefined,
              streaming: false,
              sceneChanged: res.scene_changed === true,
              meta: res.scene_note ? `${meta} · ${res.scene_note}` : meta,
            };
          }),
        );
        if (!wasCancelled && res.scene_changed === true && activeReqRef.current?.requestId === requestId) {
          await onSceneChanged();
          onToast("ok", "AI edit applied · Undo with ⌘Z");
        }
      } catch (err) {
        if (activeReqRef.current?.requestId !== requestId) return;
        const msg = errorText(err);
        const wasCancelled =
          cancelledReqIdsRef.current.has(requestId) || /cancel|abort|stopped/i.test(msg);
        setMessages((prev) =>
          prev.map((m) =>
            m.id === assistantId
              ? wasCancelled
                ? {
                    ...m,
                    role: "assistant",
                    content: appendStoppedSuffix(m.content),
                    streaming: false,
                    runningTools: undefined,
                  }
                : { ...m, role: "error", content: msg, streaming: false, runningTools: undefined }
              : m,
          ),
        );
      } finally {
        cancelledReqIdsRef.current.delete(requestId);
        thinkingStartedAtRef.current = null;
        if (activeReqRef.current?.requestId === requestId) {
          activeReqRef.current = null;
          setActiveRequestId(null);
          busyRef.current = false;
          setBusy(false);
        }
      }
    },
    [messages, attachments, activeCompoundId, onSceneChanged, onToast],
  );

  const dispatchWithProviderCheck = useCallback(
    async (text: string, focusProvidersIfUnready: boolean) => {
      if (busyRef.current) {
        await cancelStream(true);
      }
      setPrompt(text);
      let info = providers;
      if (!info) {
        try {
          const detected = await aiDetectProviders();
          if (detected && Array.isArray(detected.providers) && detected.settings) {
            info = detected;
            setProviders(detected);
          }
        } catch {
          info = null;
        }
      }
      if (info && !isProviderReady(info) && focusProvidersIfUnready) {
        setConnectBanner(
          "Connect your own Claude, Codex, Gemini, Ollama, or API key below to ask your AI about these structure warnings (zero BondSmith cloud).",
        );
        setTab("providers");
        return;
      }
      setConnectBanner(null);
      setTab("assistant");
      await send(text, { includeAttachments: false });
    },
    [cancelStream, providers, send],
  );

  // Handle external "Ask My AI" prompts from Inspector Structure Check or Command Palette
  useEffect(() => {
    if (!open || !pendingAiPrompt) return;
    if (handledPendingIdRef.current === pendingAiPrompt.id) return;
    handledPendingIdRef.current = pendingAiPrompt.id;
    onConsumePendingAiPrompt?.(pendingAiPrompt.id);
    void dispatchWithProviderCheck(
      pendingAiPrompt.prompt,
      pendingAiPrompt.focusProvidersIfUnready !== false,
    );
  }, [open, pendingAiPrompt, onConsumePendingAiPrompt, dispatchWithProviderCheck]);

  // Append structured local tool reports (e.g., CASE Isomer Referee markdown_summary) into chat
  useEffect(() => {
    if (!injectedAssistantMessage) return;
    if (handledInjectedIdRef.current === injectedAssistantMessage.id) return;
    handledInjectedIdRef.current = injectedAssistantMessage.id;
    onConsumeInjectedMessage?.(injectedAssistantMessage.id);
    const trimmed = injectedAssistantMessage.content.trim();
    if (!trimmed) return;
    seqRef.current += 1;
    const entryId = seqRef.current;
    setTab("assistant");
    setMessages((prev) => [
      ...prev,
      {
        id: entryId,
        role: "assistant",
        content: trimmed,
        meta: injectedAssistantMessage.meta ?? "CASE Referee",
      },
    ]);
  }, [injectedAssistantMessage, onConsumeInjectedMessage]);

  const handlePasteImage = async (e: React.ClipboardEvent<HTMLTextAreaElement>): Promise<void> => {
    const items = e.clipboardData?.items;
    if (!items) return;
    const found: AiImageAttachment[] = [];
    for (let i = 0; i < items.length; i++) {
      const it = items[i]!;
      if (it.kind === "file" && ALLOWED_MIMES.has(it.type.toLowerCase())) {
        const blob = it.getAsFile();
        if (blob) {
          const att = await fileToImageAttachment(blob);
          if (att) found.push(att);
        }
      }
    }
    if (found.length > 0) {
      e.preventDefault();
      setAttachments((prev) => [...prev, ...found].slice(0, 4));
      onToast("info", `Attached ${found.length} image${found.length > 1 ? "s" : ""} for vision analysis`);
    }
  };

  const handleFileAttach = async (e: React.ChangeEvent<HTMLInputElement>): Promise<void> => {
    const files = e.target.files;
    if (!files || files.length === 0) return;
    const found: AiImageAttachment[] = [];
    for (let i = 0; i < files.length; i++) {
      const att = await fileToImageAttachment(files[i]!);
      if (att) found.push(att);
    }
    e.target.value = "";
    if (found.length > 0) {
      setAttachments((prev) => [...prev, ...found].slice(0, 4));
    } else {
      onToast("error", "Supported vision formats: PNG, JPEG, WebP");
    }
  };

  const undoAi = useCallback(
    async (id: number) => {
      try {
        await onUndoAiEdit();
        setMessages((prev) => prev.map((m) => (m.id === id ? { ...m, sceneChanged: false } : m)));
      } catch (err) {
        onToast("error", `Undo failed: ${errorText(err)}`);
      }
    },
    [onUndoAiEdit, onToast],
  );

  const toggleBridge = useCallback(async () => {
    if (!hub) return;
    setBridgeBusy(true);
    try {
      const st = await mcpToggleLiveBridge(!hub.live_bridge_enabled);
      setHub({ ...hub, live_bridge_enabled: st.enabled === true, live_bridge_port: st.port ?? null });
      onToast(
        st.enabled ? "ok" : "info",
        st.enabled ? `Live Canvas Bridge on 127.0.0.1:${st.port}` : "Live Canvas Bridge stopped",
      );
    } catch (err) {
      onToast("error", `Live Bridge: ${errorText(err)}`);
    } finally {
      setBridgeBusy(false);
    }
  }, [hub, onToast]);

  const install = useCallback(
    async (client: McpClientKind) => {
      try {
        const res = await mcpInstallClientConfig(client);
        onToast(
          "ok",
          `Installed into ${res.path}${res.backup_path ? ` (backup: ${res.backup_path})` : ""} · restart the client`,
        );
      } catch (err) {
        onToast("error", `Install failed: ${errorText(err)}`);
      }
    },
    [onToast],
  );

  const stopSignInPolling = useCallback(() => {
    if (signInPollTimerRef.current !== null) {
      window.clearInterval(signInPollTimerRef.current);
      signInPollTimerRef.current = null;
    }
  }, []);

  useEffect(() => () => stopSignInPolling(), [stopSignInPolling]);

  const handleCliSignIn = useCallback(
    async (kind: AiProviderKind) => {
      if (!isCli(kind)) return;
      stopSignInPolling();
      setSigningInKind(kind);
      try {
        const res = await aiLaunchCliLogin(kind);
        if (res.already_signed_in || res.auth_status === "signed_in") {
          const summary = await aiSaveSettings({ provider: kind });
          const refreshed = await aiDetectProviders().catch(() => null);
          if (refreshed && Array.isArray(refreshed.providers)) {
            setProviders({ ...refreshed, settings: summary });
          } else {
            setProviders((prev) => (prev ? { ...prev, settings: summary } : prev));
          }
          setSignInBanner(null);
          setSigningInKind(null);
          onToast("ok", `Connected to ${shortProviderLabel(kind)} (${res.account_hint || "subscription"})`);
          return;
        }
        setSignInBanner({
          kind,
          message: res.message,
          url: res.verification_url ?? null,
          commandHint: res.command_hint,
        });
        if (!res.launched) {
          setSigningInKind(null);
          onToast("info", res.message);
          return;
        }
        onToast("info", `Browser sign-in opened for ${shortProviderLabel(kind)}`);
        let attempts = 0;
        signInPollTimerRef.current = window.setInterval(() => {
          attempts += 1;
          if (attempts > 36) {
            stopSignInPolling();
            setSigningInKind(null);
            return;
          }
          void aiDetectProviders()
            .then(async (info) => {
              if (!info || !Array.isArray(info.providers)) return;
              const match = info.providers.find((p) => p.kind === kind);
              if (match?.auth_status === "signed_in") {
                stopSignInPolling();
                const summary = await aiSaveSettings({ provider: kind }).catch(() => info.settings);
                setProviders({ ...info, settings: summary });
                setSignInBanner(null);
                setSigningInKind(null);
                setConnectBanner(null);
                onToast(
                  "ok",
                  `Signed in to ${shortProviderLabel(kind)} (${match.account_hint || "subscription"})`,
                );
              }
            })
            .catch(() => undefined);
        }, 2500);
      } catch (err) {
        setSigningInKind(null);
        onToast("error", `Sign-in launch failed: ${errorText(err)}`);
      }
    },
    [onToast, stopSignInPolling],
  );

  const runCompactOrHandoff = useCallback(
    async (opts: {
      readonly toProvider: AiProviderKind;
      readonly toModel: string;
      readonly note?: string | null;
      readonly switchProvider?: boolean;
    }) => {
      if (busyRef.current || compacting) return;
      const isSwitch =
        opts.switchProvider === true ||
        opts.toProvider !== activeKind ||
        (opts.toModel && opts.toModel !== activeSavedModel);
      const cleanTranscript: AiChatMessage[] = messages
        .filter((m) => m.role === "user" || m.role === "assistant")
        .map((m) => ({ role: m.role as "user" | "assistant", content: m.content }));

      setCompacting(true);
      try {
        if (isSwitch) {
          const summary = await aiSaveSettings({
            provider: opts.toProvider,
            model: opts.toModel || null,
          });
          setProviders((prev) => (prev ? { ...prev, settings: summary } : prev));
          if (selectedKind === opts.toProvider) {
            setModelChoice(opts.toModel || getDefaultModelForProvider(opts.toProvider));
            setCustomModelDraft("");
          }
        }

        if (cleanTranscript.length > 0 && (opts.toProvider !== activeKind || !isSwitch || opts.note)) {
          const capsule = await aiCompactHandoff({
            from_provider: activeKind,
            from_model: activeDisplayModel || activeKind,
            to_provider: opts.toProvider,
            to_model: opts.toModel || getDefaultModelForProvider(opts.toProvider) || opts.toProvider,
            messages: cleanTranscript,
            keep_recent_turns: opts.toProvider !== activeKind ? 4 : 2,
            note: opts.note ?? null,
          });
          const rebuilt: ChatEntry[] = capsule.compacted_messages.map((m, idx) => {
            seqRef.current += 1;
            const isLeadInUser = idx === 0 && m.role === "user" && m.content.startsWith("[BondSmith Chemistry Handoff Capsule");
            const isLeadInAck = idx === 1 && m.role === "assistant" && m.content.startsWith("Context handoff received");
            if (isLeadInUser) {
              return {
                id: seqRef.current,
                role: "user",
                content: m.content,
                hiddenFromUi: true,
              };
            }
            if (isLeadInAck) {
              const badgeText =
                opts.toProvider !== activeKind
                  ? `Handoff: ${shortProviderLabel(activeKind)} → ${shortProviderLabel(opts.toProvider)}`
                  : `Compacted ${capsule.compacted_turn_count} turn${capsule.compacted_turn_count === 1 ? "" : "s"}`;
              return {
                id: seqRef.current,
                role: "assistant",
                content: capsule.summary_markdown,
                handoffBadge: badgeText,
                meta: `${capsule.tokens_before} → ${capsule.tokens_after} est. tokens · ${capsule.pinned_facts.length} pinned lab fact${capsule.pinned_facts.length === 1 ? "" : "s"}`,
              };
            }
            return {
              id: seqRef.current,
              role: m.role,
              content: m.content,
            };
          });
          setMessages(rebuilt);
          onToast(
            "ok",
            opts.toProvider !== activeKind
              ? `Handed off to ${shortProviderLabel(opts.toProvider)} (${opts.toModel || "default"}) with pinned chemistry context`
              : `Compacted context (${capsule.tokens_before} → ${capsule.tokens_after} est. tokens)`,
          );
        } else if (isSwitch) {
          onToast(
            "ok",
            `Switched to ${shortProviderLabel(opts.toProvider)} · ${opts.toModel || "default"}`,
          );
        } else {
          onToast("info", "Nothing to compact yet");
        }
      } catch (err) {
        onToast("error", `Handoff/compact failed: ${errorText(err)}`);
      } finally {
        setCompacting(false);
        setSwitcherOpen(false);
      }
    },
    [
      activeDisplayModel,
      activeKind,
      activeSavedModel,
      compacting,
      messages,
      onToast,
      selectedKind,
      setMessages,
    ],
  );

  const contextStats = useMemo(() => {
    const limit = estimateContextLimitForModel(activeKind, activeDisplayModel);
    const chars = messages.reduce((acc, m) => acc + m.content.length, 0);
    const estTokens = 950 + Math.ceil(chars / 3.8) + messages.length * 12;
    const pct = Math.min(100, Math.max(0, Math.round((estTokens / Math.max(8192, limit)) * 100)));
    return { estTokens, limit, pct, warn: pct >= 65 || messages.length >= 16 };
  }, [activeDisplayModel, activeKind, messages]);

  const providerStatus = useCallback(
    (kind: AiProviderKind): { label: string; tone: string } => {
      const detected = providers?.providers.find((p) => p.kind === kind);
      if (detected?.auth_status === "signed_in") {
        return { label: detected.account_hint ? `Connected · ${detected.account_hint}` : "Connected", tone: "is-ready" };
      }
      if (detected?.auth_status === "signed_out") {
        return { label: "Sign in", tone: "is-signin" };
      }
      if (detected?.auth_status === "not_installed") {
        return { label: "Not installed", tone: "is-missing" };
      }
      if (detected?.auth_status === "local_running") {
        return { label: "Local ready", tone: "is-ready" };
      }
      if (detected?.auth_status === "local_stopped") {
        return { label: "Not running", tone: "is-missing" };
      }
      if (detected?.auth_status === "api_key_configured") {
        return { label: "Key saved", tone: "is-ready" };
      }
      if (detected?.auth_status === "api_key_missing") {
        return { label: "No key", tone: "is-missing" };
      }
      if (hasApiKey(kind)) {
        if (redactedKey(kind, settings)) return { label: "Key saved", tone: "is-ready" };
        if (detected?.available && detected.mode === "local_server") {
          return { label: "Local ready", tone: "is-ready" };
        }
        return { label: "No key", tone: "is-missing" };
      }
      if (detected?.available) return { label: "Ready", tone: "is-ready" };
      return { label: kind === "ollama_local" ? "Not running" : "Not installed", tone: "is-missing" };
    },
    [providers, settings],
  );

  const snippet = useMemo(
    () => (Array.isArray(hub?.snippets) ? hub.snippets.find((s) => s.client === mcpClient) ?? null : null),
    [hub, mcpClient],
  );

  if (!open) return null;

  const drawerMaxWidth =
    typeof window !== "undefined" ? Math.max(360, Math.min(860, window.innerWidth - 120)) : 860;
  const effectiveDrawerWidth = widthPx ?? DEFAULT_PANE_LAYOUT.aiDrawerWidth;

  return (
    <aside
      className="ai-drawer"
      role="dialog"
      aria-label="AI Assistant & MCP Hub"
      style={widthPx ? { width: `${widthPx}px` } : undefined}
    >
      {resizable && onResizeWidth && (
        <ResizeHandle
          label="Resize AI Assistant drawer"
          direction={-1}
          value={effectiveDrawerWidth}
          min={320}
          max={drawerMaxWidth}
          defaultValue={DEFAULT_PANE_LAYOUT.aiDrawerWidth}
          onChange={onResizeWidth}
          className="bs-resize-handle-drawer"
        />
      )}
      <header className="ai-drawer-head">
        <div className="ai-drawer-title">
          <span className={`brand-dot${busy ? " is-pulsing" : ""}`} />
          <strong>AI &amp; MCP</strong>
          {busy ? (
            <span className="ai-head-working-pill" role="status" aria-live="polite">
              <span className="ai-thinking-dots" aria-hidden="true">
                <span />
                <span />
                <span />
              </span>
              <span>Working · {elapsedSec.toFixed(1)}s</span>
            </span>
          ) : (
            <span className="ai-drawer-shortcut">⇧⌘I</span>
          )}
        </div>
        <button type="button" className="chrome-icon-btn" onClick={onClose} aria-label="Close AI drawer" title="Close (Esc)">
          ×
        </button>
      </header>

      <nav className="ai-tabs" aria-label="AI drawer sections">
        {(
          [
            ["assistant", "Assistant"],
            ["providers", "Providers"],
            ["mcp", "MCP Hub"],
          ] as const
        ).map(([id, label]) => (
          <button
            key={id}
            type="button"
            className={`ai-tab ${tab === id ? "is-active" : ""}`}
            onClick={() => setTab(id)}
          >
            {label}
          </button>
        ))}
      </nav>

      {tab === "assistant" && (
        <section className="ai-pane ai-assistant">
          <div className="ai-provider-strip">
            <span className="ai-provider-name">{activeTitle}</span>
            {activeDisplayModel && (
              <span className="ai-provider-model" title={`Active model: ${activeDisplayModel}`}>
                {activeDisplayModel}
              </span>
            )}
            <span className={`ai-badge ${badge.tone}`}>{badge.label}</span>
            {messages.length > 0 && (
              <button
                type="button"
                className="ai-link-btn"
                disabled={busy}
                onClick={() => {
                  setMessages([]);
                  clearStudyChatHistory(studyKey);
                }}
                title="Clear chat history"
              >
                Clear
              </button>
            )}
            <button type="button" className="ai-link-btn" onClick={() => setTab("providers")}>
              Change
            </button>
          </div>

          {showActiveClaude56Hint && (
            <div className="ai-claude-tip" data-testid="ai-claude-56-hint" role="note">
              <span>
                Note: Claude 5.6 (and latest aliases) can trigger extra warnings on routine chemistry or biology prompts.
              </span>
              <div className="ai-claude-tip-actions">
                <button
                  type="button"
                  className="ai-preset-chip"
                  disabled={saving}
                  onClick={() => void quickSwitchClaudeModel("claude-sonnet-5-5", true)}
                >
                  Use Sonnet 5.5
                </button>
                <button
                  type="button"
                  className="ai-preset-chip"
                  disabled={saving}
                  onClick={() => void quickSwitchClaudeModel("claude-opus-5-5", true)}
                >
                  Use Opus 5.5
                </button>
              </div>
            </div>
          )}

          <div className="ai-quick-actions">
            {QUICK_ACTIONS.map((q) => {
              const isReview = q.prompt === "__REVIEW_STRUCTURE__";
              const isCase = q.prompt === "__CASE_REFEREE__";
              const resolvedPrompt = isReview
                ? structureContext
                  ? buildStructureReviewPrompt(structureContext)
                  : "Run validate_structure and analyze_molecule on the active compound, explain any valence or stereochemistry warnings, and recommend or apply verified fixes."
                : isCase
                  ? CASE_FALLBACK_PROMPT
                  : q.prompt;
              return (
                <button
                  key={q.label}
                  type="button"
                  className="ai-chip"
                  disabled={!isCase && busy}
                  onClick={() => {
                    if (isCase && onOpenCaseReferee) {
                      onOpenCaseReferee();
                    } else if (isReview) {
                      void dispatchWithProviderCheck(resolvedPrompt, true);
                    } else {
                      void send(resolvedPrompt, { includeAttachments: false });
                    }
                  }}
                  title={isCase && onOpenCaseReferee ? "Open CASE Isomer Referee" : resolvedPrompt}
                >
                  {q.label}
                </button>
              );
            })}
          </div>

          {(() => {
            const activeDetected = providers?.providers.find((p) => p.kind === activeKind);
            const activeReady = providers ? isProviderReady(providers) : true;
            const readyAlt = providers?.providers.find(
              (p) => p.kind !== activeKind && isDetectedReady(p, settings),
            );
            if (!providers || activeReady) return null;
            return (
              <div className="ai-signin-card" role="status">
                <div className="ai-signin-card-text">
                  <strong>
                    {activeDetected?.auth_status === "signed_out"
                      ? `Sign in to ${shortProviderLabel(activeKind)} to start`
                      : `${shortProviderLabel(activeKind)} isn't connected yet`}
                  </strong>
                  <span>
                    {activeDetected?.auth_status === "signed_out"
                      ? "Uses your existing subscription in 1 click (opens your browser, zero API keys)."
                      : readyAlt
                        ? `You're already signed in to ${shortProviderLabel(readyAlt.kind)}${readyAlt.account_hint ? ` (${readyAlt.account_hint})` : ""}.`
                        : "Connect Claude, ChatGPT/Codex, Gemini, Ollama, or an API key."}
                  </span>
                </div>
                <div className="ai-signin-card-actions">
                  {activeDetected?.auth_status === "signed_out" && isCli(activeKind) && (
                    <button
                      type="button"
                      className="chrome-pill-btn is-primary"
                      disabled={signingInKind !== null}
                      onClick={() => void handleCliSignIn(activeKind)}
                    >
                      {signingInKind === activeKind
                        ? "Waiting for browser…"
                        : `Sign in with ${shortProviderLabel(activeKind)}`}
                    </button>
                  )}
                  {readyAlt && (
                    <button
                      type="button"
                      className="chrome-pill-btn is-primary"
                      disabled={compacting || saving}
                      onClick={() =>
                        void runCompactOrHandoff({
                          toProvider: readyAlt.kind,
                          toModel: savedModel(readyAlt.kind, settings) || getDefaultModelForProvider(readyAlt.kind),
                          switchProvider: true,
                        })
                      }
                    >
                      Use {shortProviderLabel(readyAlt.kind)} (Connected)
                    </button>
                  )}
                  <button type="button" className="chrome-pill-btn" onClick={() => setTab("providers")}>
                    All Providers
                  </button>
                </div>
              </div>
            );
          })()}

          {signInBanner && (
            <div className="ai-signin-card is-waiting" role="status">
              <div className="ai-signin-card-text">
                <strong>Waiting for {shortProviderLabel(signInBanner.kind)} sign-in…</strong>
                <span>{signInBanner.message}</span>
              </div>
              <div className="ai-signin-card-actions">
                {signInBanner.url && (
                  <a
                    className="chrome-pill-btn is-primary"
                    href={signInBanner.url}
                    target="_blank"
                    rel="noreferrer"
                  >
                    Open Login URL
                  </a>
                )}
                <button
                  type="button"
                  className="chrome-pill-btn"
                  onClick={() => void detect()}
                >
                  Check Now
                </button>
                <button
                  type="button"
                  className="chrome-pill-btn"
                  onClick={() => {
                    stopSignInPolling();
                    setSigningInKind(null);
                    setSignInBanner(null);
                  }}
                >
                  Dismiss
                </button>
              </div>
            </div>
          )}

          <div className="ai-messages" ref={listRef}>
            {messages.length === 0 && (
              <p className="ai-empty">
                Ask about the active compound, paste a whiteboard photo (⌘V), draft a scheme, check an NMR
                spectrum, or type <code>/compact</code> to condense context. Masses, InChIKeys and peaks come from BondSmith's own tools.
              </p>
            )}
            {messages
              .filter((m) => !m.hiddenFromUi)
              .map((m) => {
                const hasThinking = Boolean(m.thinking && m.thinking.trim().length > 0);
                // Show thinking expanded automatically while actively reasoning; collapse cleanly
                // once final answer text starts streaming (unless the user toggled it explicitly).
                const defaultThinkOpen = Boolean(m.streaming && !m.content);
                const isThinkOpen = thinkingExpanded[m.id] ?? defaultThinkOpen;
                return (
              <div key={m.id} className={`ai-msg ai-msg-${m.role}${m.streaming ? " is-streaming" : ""}${m.handoffBadge ? " is-handoff" : ""}`}>
                {m.handoffBadge && (
                  <div className="ai-handoff-pill">{m.handoffBadge}</div>
                )}
                {m.images && m.images.length > 0 && (
                  <div className="ai-msg-thumbs">
                    {m.images.map((img, i) => (
                      <img
                        key={i}
                        className="ai-msg-thumb"
                        src={`data:${img.mime_type};base64,${img.base64_data}`}
                        alt={`Attachment ${i + 1}`}
                      />
                    ))}
                  </div>
                )}
                {m.role === "assistant" ? (
                  <div className="ai-msg-body" style={{ whiteSpace: "normal" }}>
                    {hasThinking && (
                      <div className={`ai-thought-box${isThinkOpen ? " is-open" : ""}${m.streaming && !m.content ? " is-live" : ""}`}>
                        <button
                          type="button"
                          className="ai-thought-toggle"
                          aria-expanded={isThinkOpen}
                          onClick={() =>
                            setThinkingExpanded((prev) => ({ ...prev, [m.id]: !isThinkOpen }))
                          }
                        >
                          <span className="ai-thought-caret" aria-hidden="true">
                            {isThinkOpen ? "▾" : "▸"}
                          </span>
                          <span>
                            {m.streaming && !m.content
                              ? `Thinking live… (${elapsedSec.toFixed(1)}s)`
                              : m.thinkingSeconds !== undefined
                                ? `Thought for ${m.thinkingSeconds.toFixed(1)}s`
                                : "Thinking trace"}
                          </span>
                        </button>
                        {isThinkOpen && (
                          <pre className="ai-thought-stream">{m.thinking}</pre>
                        )}
                      </div>
                    )}
                    {m.content ? (
                      <>
                        <MarkdownChem
                          compact
                          content={preprocessChemCitations(m.content)}
                          onFocusAtom={onJumpToAtom}
                          onFocusPpm={onJumpToPpm}
                          onFocusCorrelation={onJumpToCorrelation}
                          onCopyCode={(_code, lang) =>
                            onToast("ok", lang ? `Copied ${lang} block` : "Copied code block")
                          }
                        />
                        {m.streaming && <span className="ai-stream-cursor" aria-hidden="true" />}
                      </>
                    ) : null}
                    {m.streaming && (
                      <div className="ai-thinking-bar" role="status" aria-live="polite">
                        <span className="ai-thinking-dots" aria-hidden="true">
                          <span />
                          <span />
                          <span />
                        </span>
                        <span className="ai-thinking-label">{m.statusPhase || "Thinking…"}</span>
                        <span className="ai-thinking-timer">{elapsedSec.toFixed(1)}s</span>
                      </div>
                    )}
                  </div>
                ) : (
                  <div className="ai-msg-body">
                    {m.content || (m.streaming ? "Thinking…" : "")}
                    {m.streaming && <span className="ai-stream-cursor" aria-hidden="true" />}
                  </div>
                )}
                {m.runningTools && m.runningTools.length > 0 && (
                  <div className="ai-tool-pills">
                    {m.runningTools.map((rt, i) => (
                      <span key={i} className={`ai-tool-pill ${rt.done ? "is-ok" : "is-running"}`}>
                        {rt.done ? `✓ ${rt.name}` : `Running ${rt.name}…`}
                      </span>
                    ))}
                  </div>
                )}
                {m.toolCalls && m.toolCalls.length > 0 && (
                  <div className="ai-tool-pills">
                    {m.toolCalls.map((t, i) => {
                      const key = `${m.id}:${i}`;
                      const isOpen = expanded[key] ?? !t.ok;
                      return (
                        <button
                          key={key}
                          type="button"
                          className={`ai-tool-pill ${t.ok ? "is-ok" : "is-fail"} ${isOpen ? "is-open" : ""}`}
                          onClick={() => setExpanded((prev) => ({ ...prev, [key]: !isOpen }))}
                          title={t.summary}
                        >
                          <span>
                            {t.ok ? "✓" : "✕"} {t.name}
                          </span>
                          {isOpen && t.summary && <span className="ai-tool-summary">{t.summary}</span>}
                        </button>
                      );
                    })}
                  </div>
                )}
                {m.sceneChanged && (
                  <button type="button" className="ai-undo-btn" onClick={() => void undoAi(m.id)}>
                    Undo AI Edit (⌘Z)
                  </button>
                )}
                {m.meta && <div className="ai-msg-meta">{m.meta}</div>}
              </div>
                );
              })}
          </div>

          {switcherOpen && (
            <div className="ai-switcher-popover" role="region" aria-label="Switch AI provider or model">
              <div className="ai-switcher-head">
                <strong>Switch Model &amp; Hand Off Context</strong>
                <button
                  type="button"
                  className="ai-link-btn"
                  onClick={() => setSwitcherOpen(false)}
                >
                  Close
                </button>
              </div>
              <div className="ai-switcher-providers">
                {PROVIDER_CARDS.map((card) => {
                  const det = providers?.providers.find((p) => p.kind === card.kind);
                  const ready = isDetectedReady(det, settings);
                  const picked = (switcherProvider ?? activeKind) === card.kind;
                  return (
                    <button
                      key={card.kind}
                      type="button"
                      className={`ai-switcher-prov-btn ${picked ? "is-selected" : ""} ${ready ? "is-ready" : ""}`}
                      onClick={() => setSwitcherProvider(card.kind)}
                    >
                      <span className={`ai-switcher-dot ${ready ? "is-ready" : det?.auth_status === "signed_out" ? "is-signin" : ""}`} />
                      <span>{shortProviderLabel(card.kind)}</span>
                    </button>
                  );
                })}
              </div>
              {(() => {
                const targetKind = switcherProvider ?? activeKind;
                const det = providers?.providers.find((p) => p.kind === targetKind);
                const targetReady = isDetectedReady(det, settings);
                const opts = buildProviderModelOptions(
                  targetKind,
                  targetKind === activeKind ? liveModels : undefined,
                  det?.models,
                ).filter((o) => o.value !== CUSTOM_MODEL);
                return (
                  <div className="ai-switcher-models">
                    {!targetReady && det?.auth_status === "signed_out" && isCli(targetKind) && (
                      <button
                        type="button"
                        className="chrome-pill-btn is-primary"
                        style={{ marginBottom: 6, width: "100%" }}
                        disabled={signingInKind !== null}
                        onClick={() => {
                          setSwitcherOpen(false);
                          void handleCliSignIn(targetKind);
                        }}
                      >
                        Sign in with {shortProviderLabel(targetKind)} (1-Click Browser OAuth)
                      </button>
                    )}
                    <div className="ai-switcher-model-grid">
                      {opts.slice(0, 8).map((opt) => {
                        const isCurrent =
                          targetKind === activeKind &&
                          (opt.value === activeSavedModel ||
                            (!activeSavedModel && opt.value === getDefaultModelForProvider(targetKind)));
                        return (
                          <button
                            key={opt.value}
                            type="button"
                            className={`ai-switcher-model-btn ${isCurrent ? "is-current" : ""}`}
                            disabled={compacting || busy}
                            onClick={() =>
                              void runCompactOrHandoff({
                                toProvider: targetKind,
                                toModel: isCliDefaultValue(opt.value) ? "" : opt.value,
                                switchProvider: true,
                              })
                            }
                          >
                            <span>{opt.label}</span>
                            {targetKind !== activeKind && messages.length > 0 && (
                              <span className="ai-switcher-handoff-tag">Hand off</span>
                            )}
                          </button>
                        );
                      })}
                    </div>
                  </div>
                );
              })()}
            </div>
          )}

          <div className="ai-composer-bar">
            <button
              type="button"
              className={`ai-model-pill ${switcherOpen ? "is-open" : ""}`}
              disabled={busy || compacting}
              onClick={() => {
                setSwitcherProvider(activeKind);
                setSwitcherOpen((v) => !v);
              }}
              title="Switch model or hand off conversation to another AI agent"
            >
              <span className="ai-switcher-dot is-ready" />
              <span className="ai-model-pill-text">
                {shortProviderLabel(activeKind)}
                {activeDisplayModel ? ` · ${activeDisplayModel}` : ""}
              </span>
              <span aria-hidden="true">▾</span>
            </button>
            <span
              className={`ai-ctx-pill ${contextStats.warn ? "is-warn" : ""}`}
              title={`Estimated ${contextStats.estTokens.toLocaleString()} / ${contextStats.limit.toLocaleString()} context tokens`}
            >
              {contextStats.pct}% ctx
            </span>
            <button
              type="button"
              className="ai-compact-btn"
              disabled={busy || compacting || messages.length < 2}
              onClick={() =>
                void runCompactOrHandoff({
                  toProvider: activeKind,
                  toModel: activeSavedModel || activeDisplayModel,
                })
              }
              title="Compact chat into a pinned Chemistry Handoff Capsule (or type /compact)"
            >
              {compacting ? "Compacting…" : "Compact"}
            </button>
          </div>

          {attachments.length > 0 && (
            <div className="ai-attach-preview" aria-label="Attached vision images">
              {attachments.map((att, idx) => (
                <div key={idx} className="ai-attach-chip">
                  <img
                    src={`data:${att.mime_type};base64,${att.base64_data}`}
                    alt={`Attached image ${idx + 1}`}
                  />
                  <button
                    type="button"
                    className="ai-attach-remove"
                    aria-label="Remove image"
                    onClick={() => setAttachments((prev) => prev.filter((_, i) => i !== idx))}
                  >
                    ×
                  </button>
                </div>
              ))}
            </div>
          )}

          <form
            className="ai-composer"
            onSubmit={(e) => {
              e.preventDefault();
              void send(prompt);
            }}
          >
            <input
              ref={fileInputRef}
              type="file"
              accept="image/png,image/jpeg,image/webp"
              multiple
              hidden
              onChange={(e) => void handleFileAttach(e)}
            />
            <button
              type="button"
              className="chrome-icon-btn ai-attach-btn"
              title="Attach PNG/JPG/WebP whiteboard or figure image (or paste ⌘V)"
              aria-label="Attach image"
              disabled={busy}
              onClick={() => fileInputRef.current?.click()}
            >
              Img
            </button>
            <textarea
              ref={inputRef}
              className="ai-input"
              rows={2}
              value={prompt}
              placeholder="Ask BondSmith AI or paste an image (⌘V)…"
              onChange={(e) => setPrompt(e.target.value)}
              onPaste={(e) => void handlePasteImage(e)}
              onKeyDown={(e) => {
                if (e.key === "Enter" && !e.shiftKey && !e.nativeEvent.isComposing) {
                  e.preventDefault();
                  void send(prompt);
                }
              }}
            />
            {busy ? (
              <button
                type="button"
                className="chrome-pill-btn ai-stop-btn"
                onClick={() => void cancelStream()}
              >
                Stop
              </button>
            ) : (
              <button
                type="submit"
                className="chrome-pill-btn is-primary"
                disabled={!prompt.trim() && attachments.length === 0}
              >
                Send
              </button>
            )}
          </form>
        </section>
      )}

      {tab === "providers" && (
        <section className="ai-pane ai-providers">
          {connectBanner && (
            <div className="ai-connect-banner" role="status">
              <span>{connectBanner}</span>
              <div className="ai-connect-banner-actions">
                <button
                  type="button"
                  className="chrome-pill-btn"
                  onClick={() => {
                    setTab("assistant");
                    setConnectBanner(null);
                  }}
                >
                  Back to Prompt
                </button>
              </div>
            </div>
          )}
          <div className="ai-pane-toolbar">
            <span className="ai-muted">Bring your own subscription or key. Keys stay local (0600).</span>
            <div className="ai-toolbar-btns">
              <button
                type="button"
                className="chrome-pill-btn"
                onClick={() => void runTestConnection()}
                disabled={testingConn}
              >
                {testingConn ? "Testing…" : "Test Connection"}
              </button>
              <button type="button" className="chrome-pill-btn" onClick={() => void detect()} disabled={detecting}>
                {detecting ? "Detecting…" : "Refresh"}
              </button>
            </div>
          </div>

          {connTest && (
            <div className={`ai-conn-pill ${connTest.ok ? "is-ok" : "is-warn"}`} role="status">
              <strong>{connTest.ok ? "Connected" : "Check Failed"}</strong>
              {connTest.latency_ms > 0 && <span className="mono">{connTest.latency_ms.toFixed(0)} ms</span>}
              <span>{connTest.summary}</span>
              {connTest.detected_version && <span className="mono muted">({connTest.detected_version})</span>}
            </div>
          )}

          {/* Live Model Picker */}
          {(() => {
            const liveKind = selectedKind ?? activeKind;
            const liveDetected = providers?.providers.find((p) => p.kind === liveKind);
            const liveOptions = buildProviderModelOptions(
              liveKind,
              liveKind === activeKind ? liveModels : undefined,
              liveDetected?.models,
            );
            return (
              <div className="ai-live-models-bar">
                <label className="ai-field" style={{ flex: 1 }}>
                  <span>Model Picker ({liveOptions.length})</span>
                  <select
                    className="solvent-select"
                    aria-label="Live AI model picker"
                    value={modelChoice}
                    onChange={(e) => {
                      const next = e.target.value;
                      if (selectedKind === null) setSelectedKind(activeKind);
                      modelDraftTouchedRef.current = !isCliDefaultValue(next);
                      setModelChoice(next);
                      if (next !== CUSTOM_MODEL) setCustomModelDraft("");
                    }}
                  >
                    {liveOptions.map((opt) => (
                      <option key={opt.value} value={opt.value}>
                        {formatModelOptionLabel(opt)}
                      </option>
                    ))}
                  </select>
                </label>
                <button
                  type="button"
                  className="chrome-pill-btn"
                  style={{ alignSelf: "flex-end" }}
                  disabled={loadingModels}
                  onClick={() => void refreshModels()}
                >
                  {loadingModels ? "…" : "Models"}
                </button>
              </div>
            );
          })()}

          {providers?.settings_note && <p className="ai-warn">{providers.settings_note}</p>}
          <div className="ai-provider-list">
            {PROVIDER_CARDS.map((card) => {
              const st = providerStatus(card.kind);
              const isActive = activeKind === card.kind;
              const isSelected = selectedKind === card.kind;
              const detected = providers?.providers.find((p) => p.kind === card.kind);
              return (
                <div key={card.kind} className={`ai-provider-card ${isActive ? "is-active" : ""} ${isSelected ? "is-selected" : ""}`}>
                  <button type="button" className="ai-provider-card-head" onClick={() => selectProvider(card.kind)}>
                    <span className="ai-provider-card-title">
                      {card.title}
                      {isActive && <span className="ai-active-tag">Active</span>}
                    </span>
                    <span className={`ai-status ${st.tone}`}>{st.label}</span>
                  </button>
                  <div className="ai-provider-card-blurb">{detected?.detail || card.blurb}</div>
                  {isCli(card.kind) && detected?.auth_status === "signed_out" && (
                    <div className="ai-provider-quick-auth">
                      <button
                        type="button"
                        className="chrome-pill-btn is-primary"
                        disabled={signingInKind !== null}
                        onClick={() => void handleCliSignIn(card.kind)}
                      >
                        {signingInKind === card.kind
                          ? "Waiting for browser sign-in…"
                          : `Sign in with ${shortProviderLabel(card.kind)}`}
                      </button>
                    </div>
                  )}
                  {isCli(card.kind) && detected?.auth_status === "not_installed" && detected.install_hint && (
                    <div className="ai-provider-quick-auth">
                      <code className="ai-code-inline">{detected.install_hint}</code>
                      <button
                        type="button"
                        className="chrome-pill-btn"
                        onClick={() =>
                          void copyText(detected.install_hint!).then((ok) =>
                            onToast(ok ? "ok" : "error", ok ? "Copied install command" : "Copy failed"),
                          )
                        }
                      >
                        Copy Install
                      </button>
                    </div>
                  )}
                  {isSelected && (
                    <div className="ai-provider-form">
                      {card.kind === "claude_cli" && (
                        <p className="ai-muted">
                          Uses your local Claude subscription sign-in (no API key). Defaults to pinned <code>claude-sonnet-5-5</code>.
                        </p>
                      )}
                      {card.kind === "codex_cli" && (
                        <p className="ai-muted">
                          Uses your local Codex CLI sign-in (no API key). Pick a pinned model or CLI default.
                        </p>
                      )}
                      {card.kind === "gemini_cli" && (
                        <p className="ai-muted">
                          Uses your local Gemini CLI sign-in (no API key). Pick a pinned model or CLI default.
                        </p>
                      )}
                      {(() => {
                        const options = buildProviderModelOptions(
                          card.kind,
                          card.kind === activeKind ? liveModels : undefined,
                          detected?.models,
                        );
                        const selectedOption = options.find((opt) => opt.value === modelChoice);
                        const showClaude56Hint = isClaude56OrRollingSelection(
                          card.kind,
                          modelChoice,
                          customModelDraft,
                        );
                        const fieldLabel =
                          card.kind === "claude_cli"
                            ? "Claude CLI Model"
                            : card.kind === "codex_cli"
                              ? "Codex CLI Model"
                              : card.kind === "gemini_cli"
                                ? "Gemini CLI Model"
                                : "Model";
                        const customPlaceholder =
                          card.kind === "claude_cli" || card.kind === "anthropic_api"
                            ? "e.g. claude-opus-5-5[1m] or claude-mythos-5-2[1m]"
                            : card.kind === "codex_cli" || card.kind === "open_ai_compatible_api"
                              ? "e.g. gpt-6.3-astra or anthropic/claude-sonnet-5-5"
                              : card.kind === "gemini_cli" || card.kind === "gemini_api"
                                ? "e.g. gemini-4-neon or gemini-3.1-pro-preview"
                                : "e.g. qwen2.5:14b";
                        return (
                          <>
                            <label className="ai-field">
                              <span>{fieldLabel}</span>
                              <select
                                className="solvent-select"
                                aria-label={fieldLabel}
                                value={modelChoice}
                                onChange={(e) => {
                                  const next = e.target.value;
                                  modelDraftTouchedRef.current = !isCliDefaultValue(next);
                                  setModelChoice(next);
                                  if (next !== CUSTOM_MODEL) setCustomModelDraft("");
                                }}
                              >
                                {options.map((opt) => (
                                  <option key={opt.value} value={opt.value}>
                                    {formatModelOptionLabel(opt)}
                                  </option>
                                ))}
                              </select>
                            </label>
                            {selectedOption?.subtitle && (
                              <p className="ai-model-tip">{selectedOption.subtitle}</p>
                            )}
                            {modelChoice === CUSTOM_MODEL && (
                              <label className="ai-field">
                                <span>Custom Model ID</span>
                                <input
                                  type="text"
                                  data-testid="ai-custom-model-input"
                                  value={customModelDraft}
                                  placeholder={customPlaceholder}
                                  onChange={(e) => {
                                    modelDraftTouchedRef.current = e.target.value.trim().length > 0;
                                    setCustomModelDraft(e.target.value);
                                  }}
                                  spellCheck={false}
                                />
                              </label>
                            )}
                            {showClaude56Hint && (
                              <div className="ai-claude-tip" data-testid="ai-claude-56-hint" role="note">
                                <span>
                                  Note: Claude 5.6 (and latest aliases) can trigger extra warnings on routine chemistry or biology prompts.
                                </span>
                                <div className="ai-claude-tip-actions">
                                  <button
                                    type="button"
                                    className="ai-preset-chip"
                                    onClick={() => void quickSwitchClaudeModel("claude-sonnet-5-5", false)}
                                  >
                                    Use Sonnet 5.5
                                  </button>
                                  <button
                                    type="button"
                                    className="ai-preset-chip"
                                    onClick={() => void quickSwitchClaudeModel("claude-opus-5-5", false)}
                                  >
                                    Use Opus 5.5
                                  </button>
                                </div>
                              </div>
                            )}
                          </>
                        );
                      })()}
                      {hasBaseUrl(card.kind) && (
                        <>
                          <label className="ai-field">
                            <span>Base URL (optional)</span>
                            <input
                              type="url"
                              value={baseUrlDraft}
                              onChange={(e) => setBaseUrlDraft(e.target.value)}
                              placeholder={card.kind === "ollama_local" ? "http://127.0.0.1:11434" : "https://api.openai.com/v1"}
                              spellCheck={false}
                            />
                          </label>
                          {card.kind === "open_ai_compatible_api" && (
                            <div className="ai-baseurl-presets" role="group" aria-label="Base URL presets">
                              {(
                                [
                                  { label: "OpenAI", url: "https://api.openai.com/v1" },
                                  { label: "OpenRouter", url: "https://openrouter.ai/api/v1" },
                                  { label: "LM Studio", url: "http://localhost:1234/v1" },
                                ] as const
                              ).map((preset) => (
                                <button
                                  key={preset.label}
                                  type="button"
                                  className={`ai-preset-chip ${baseUrlDraft.trim() === preset.url ? "is-active" : ""}`}
                                  onClick={() => setBaseUrlDraft(preset.url)}
                                >
                                  {preset.label}
                                </button>
                              ))}
                            </div>
                          )}
                        </>
                      )}
                      {hasApiKey(card.kind) && (
                        <label className="ai-field">
                          <span>API key {redactedKey(card.kind, settings) ? `(saved: ${redactedKey(card.kind, settings)})` : ""}</span>
                          <div className="ai-key-row">
                            <input
                              type="password"
                              value={keyDraft}
                              onChange={(e) => setKeyDraft(e.target.value)}
                              placeholder={redactedKey(card.kind, settings) ? "Leave blank to keep the saved key" : "Paste API key"}
                              autoComplete="off"
                              spellCheck={false}
                            />
                            <button
                              type="button"
                              className="chrome-pill-btn"
                              disabled={saving || !redactedKey(card.kind, settings)}
                              onClick={() => void save(true)}
                            >
                              Clear
                            </button>
                          </div>
                        </label>
                      )}
                      <div className="ai-form-actions">
                        <button type="button" className="chrome-pill-btn is-primary" disabled={saving} onClick={() => void save(false)}>
                          {saving ? "Saving…" : "Save & Use"}
                        </button>
                      </div>
                    </div>
                  )}
                </div>
              );
            })}
          </div>
        </section>
      )}

      {tab === "mcp" && (
        <section className="ai-pane ai-mcp">
          <div className="ai-bridge-row">
            <div>
              <div className="ai-section-title">Live Canvas Bridge</div>
              <div className="ai-muted">
                Lets an external MCP client push edits into this canvas. Loopback only, token-protected.
              </div>
            </div>
            <button
              type="button"
              className={`ai-switch ${hub?.live_bridge_enabled ? "is-on" : ""}`}
              role="switch"
              aria-checked={hub?.live_bridge_enabled === true}
              aria-label="Live Canvas Bridge"
              disabled={!hub || bridgeBusy}
              onClick={() => void toggleBridge()}
            >
              <span className="ai-switch-knob" />
            </button>
          </div>
          <div className={`ai-bridge-status ${hub?.live_bridge_enabled ? "is-on" : ""}`}>
            <span className="ai-dot" />
            {hub?.live_bridge_enabled && hub.live_bridge_port ? `Listening on 127.0.0.1:${hub.live_bridge_port}` : "Off"}
          </div>

          <div className="ai-section-title">bondsmith-mcp binary</div>
          <div className="ai-binary-row">
            <code className="ai-code-inline" title={hub?.binary_path}>
              {hub?.binary_path ?? "…"}
            </code>
            <button
              type="button"
              className="chrome-pill-btn"
              disabled={!hub}
              onClick={() =>
                void copyText(hub?.binary_path ?? "").then((ok) =>
                  onToast(ok ? "ok" : "error", ok ? "Copied binary path" : "Copy failed"),
                )
              }
            >
              Copy
            </button>
          </div>
          {hub && !hub.binary_found && (
            <p className="ai-warn">Binary not found next to the app; the snippets assume `bondsmith-mcp` is on PATH.</p>
          )}

          <div className="ai-client-tabs" role="tablist">
            {MCP_CLIENTS.map((c) => (
              <button
                key={c.id}
                type="button"
                role="tab"
                aria-selected={mcpClient === c.id}
                className={`ai-client-tab ${mcpClient === c.id ? "is-active" : ""}`}
                onClick={() => setMcpClient(c.id)}
              >
                {c.label}
              </button>
            ))}
          </div>
          {snippet && (
            <div className="ai-snippet">
              <div className="ai-muted">{snippet.config_path_hint}</div>
              <pre className="ai-code-block">{snippet.snippet}</pre>
              <div className="ai-form-actions">
                <button
                  type="button"
                  className="chrome-pill-btn"
                  onClick={() =>
                    void copyText(snippet.snippet).then((ok) =>
                      onToast(ok ? "ok" : "error", ok ? `Copied ${snippet.display_name} config` : "Copy failed"),
                    )
                  }
                >
                  Copy Config
                </button>
                {MCP_CLIENTS.find((c) => c.id === mcpClient)?.installable && (
                  <button type="button" className="chrome-pill-btn is-primary" onClick={() => void install(mcpClient)}>
                    One-Click Install
                  </button>
                )}
              </div>
            </div>
          )}
        </section>
      )}

      <footer className="ai-drawer-foot">
        <button
          type="button"
          className={`ai-version-btn ${updateAvailable ? "has-update" : ""}`}
          onClick={onOpenUpdates}
          title="Check for Updates…"
        >
          BondSmith v{appVersion}
          {updateAvailable ? " · Update available" : ""}
        </button>
      </footer>
    </aside>
  );
};
