import React, { useCallback, useEffect, useMemo, useRef, useState } from "react";
import {
  aiChat,
  aiDetectProviders,
  aiSaveSettings,
  mcpGetHubInfo,
  mcpInstallClientConfig,
  mcpToggleLiveBridge,
  type AiChatMessage,
  type AiProviderKind,
  type AiProvidersInfo,
  type AiSettingsSummary,
  type AiToolCall,
  type McpClientKind,
  type McpHubInfo,
} from "../ipc/client";

type DrawerTab = "assistant" | "providers" | "mcp";

interface ChatEntry {
  readonly id: number;
  readonly role: "user" | "assistant" | "error";
  readonly content: string;
  readonly toolCalls?: readonly AiToolCall[];
  readonly sceneChanged?: boolean;
  readonly meta?: string;
}

export interface AiAssistantDrawerProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly activeCompoundId: string | null;
  readonly appVersion: string;
  readonly updateAvailable: boolean;
  /** Re-fetch the Draw canvas + study after the assistant edits the scene. */
  readonly onSceneChanged: () => Promise<void>;
  /** One atomic undo of the last AI edit (`history.undo`), then refresh. */
  readonly onUndoAiEdit: () => Promise<void>;
  readonly onOpenUpdates: () => void;
  readonly onToast: (kind: "ok" | "info" | "error", text: string) => void;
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
];

const MCP_CLIENTS: readonly { readonly id: McpClientKind; readonly label: string; readonly installable: boolean }[] = [
  { id: "claude_desktop", label: "Claude Desktop", installable: true },
  { id: "claude_code", label: "Claude Code", installable: false },
  { id: "cursor", label: "Cursor", installable: true },
  { id: "open_ai_codex", label: "OpenAI Codex", installable: false },
  { id: "gemini_cli", label: "Gemini CLI", installable: false },
  { id: "vs_code_windsurf", label: "VS Code", installable: false },
  { id: "windsurf", label: "Windsurf", installable: false },
];

function isCli(kind: AiProviderKind): boolean {
  return kind === "claude_cli" || kind === "codex_cli" || kind === "gemini_cli";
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

function errorText(err: unknown): string {
  if (err instanceof Error) return err.message;
  return typeof err === "string" ? err : JSON.stringify(err);
}

async function copyText(text: string): Promise<boolean> {
  try {
    await navigator.clipboard.writeText(text);
    return true;
  } catch {
    return false;
  }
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
}) => {
  const [tab, setTab] = useState<DrawerTab>("assistant");
  const [providers, setProviders] = useState<AiProvidersInfo | null>(null);
  const [detecting, setDetecting] = useState(false);
  const [hub, setHub] = useState<McpHubInfo | null>(null);
  const [messages, setMessages] = useState<readonly ChatEntry[]>([]);
  const [prompt, setPrompt] = useState("");
  const [busy, setBusy] = useState(false);
  const [expanded, setExpanded] = useState<Readonly<Record<string, boolean>>>({});
  const [selectedKind, setSelectedKind] = useState<AiProviderKind | null>(null);
  const [modelDraft, setModelDraft] = useState("");
  const [baseUrlDraft, setBaseUrlDraft] = useState("");
  const [keyDraft, setKeyDraft] = useState("");
  const [saving, setSaving] = useState(false);
  const [mcpClient, setMcpClient] = useState<McpClientKind>("claude_desktop");
  const [bridgeBusy, setBridgeBusy] = useState(false);
  const busyRef = useRef(false);
  const seqRef = useRef(0);
  const listRef = useRef<HTMLDivElement | null>(null);
  const inputRef = useRef<HTMLTextAreaElement | null>(null);

  const settings = providers?.settings ?? null;
  const activeKind: AiProviderKind = settings?.active_provider ?? "claude_cli";
  const activeTitle = PROVIDER_CARDS.find((c) => c.kind === activeKind)?.title ?? "Claude Subscription CLI";
  const badge = privacyBadge(activeKind, settings);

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

  const loadHub = useCallback(async () => {
    try {
      const info = await mcpGetHubInfo();
      if (info && Array.isArray(info.snippets)) setHub(info);
    } catch (err) {
      onToast("error", `MCP Hub unavailable: ${errorText(err)}`);
    }
  }, [onToast]);

  // IPC only when the drawer is opened (never on app mount).
  useEffect(() => {
    if (!open) return;
    if (!providers) void detect();
    if (tab === "mcp") void loadHub();
    window.setTimeout(() => inputRef.current?.focus(), 30);
  }, [open, tab]);

  useEffect(() => {
    if (!open) return;
    const onKey = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        onClose();
      }
    };
    window.addEventListener("keydown", onKey, true);
    return () => window.removeEventListener("keydown", onKey, true);
  }, [open, onClose]);

  useEffect(() => {
    listRef.current?.scrollTo({ top: listRef.current.scrollHeight });
  }, [messages, busy]);

  const selectProvider = useCallback(
    (kind: AiProviderKind) => {
      setSelectedKind(kind);
      const detected = providers?.providers.find((p) => p.kind === kind);
      const savedUrl = savedBaseUrl(kind, settings);
      const savedMod = savedModel(kind, settings);
      if (
        kind === "open_ai_compatible_api" &&
        detected?.available &&
        detected.mode === "local_server" &&
        !redactedKey(kind, settings)
      ) {
        setBaseUrlDraft(isLoopbackUrl(savedUrl) ? savedUrl : "http://127.0.0.1:1234/v1");
        setModelDraft(detected.models?.[0] || savedMod);
      } else if (
        kind === "ollama_local" &&
        detected?.models?.length &&
        (!savedMod || !detected.models.includes(savedMod))
      ) {
        setBaseUrlDraft(savedUrl);
        setModelDraft(detected.models[0]!);
      } else {
        setModelDraft(savedMod);
        setBaseUrlDraft(savedUrl);
      }
      setKeyDraft("");
    },
    [providers, settings],
  );

  const save = useCallback(
    async (clearKey: boolean) => {
      if (!selectedKind) return;
      setSaving(true);
      try {
        const summary = await aiSaveSettings({
          provider: selectedKind,
          model: modelDraft.trim() || null,
          base_url: baseUrlDraft.trim() || null,
          api_key: keyDraft.trim() || null,
          clear_api_key: clearKey,
        });
        setKeyDraft("");
        setProviders((prev) => (prev ? { ...prev, settings: summary } : prev));
        const title = PROVIDER_CARDS.find((c) => c.kind === selectedKind)?.title ?? selectedKind;
        onToast("ok", clearKey ? `Cleared API key · ${title}` : `Active AI provider: ${title}`);
      } catch (err) {
        onToast("error", `Save failed: ${errorText(err)}`);
      } finally {
        setSaving(false);
      }
    },
    [selectedKind, modelDraft, baseUrlDraft, keyDraft, onToast],
  );

  const send = useCallback(
    async (text: string) => {
      const trimmed = text.trim();
      if (!trimmed || busyRef.current) return;
      busyRef.current = true;
      // Omit failed prompts (user turns followed by an error entry) so Anthropic/Gemini
      // never receive orphan consecutive user turns or leading assistant turns after slicing.
      const cleanEntries: ChatEntry[] = [];
      for (let i = 0; i < messages.length; i++) {
        const m = messages[i]!;
        if (m.role === "error") continue;
        if (m.role === "user" && messages[i + 1]?.role === "error") continue;
        cleanEntries.push(m);
      }
      const sliced = cleanEntries.slice(-12);
      while (sliced.length > 0 && sliced[0]!.role !== "user") {
        sliced.shift();
      }
      const history: AiChatMessage[] = sliced.map((m) => ({
        role: m.role as "user" | "assistant",
        content: m.content,
      }));
      seqRef.current += 1;
      const userEntry: ChatEntry = { id: seqRef.current, role: "user", content: trimmed };
      setMessages((prev) => [...prev, userEntry]);
      setPrompt("");
      setBusy(true);
      try {
        const res = await aiChat(trimmed, history, activeCompoundId);
        seqRef.current += 1;
        const meta = [res.provider_label, res.model].filter(Boolean).join(" · ");
        setMessages((prev) => [
          ...prev,
          {
            id: seqRef.current,
            role: "assistant",
            content: res.assistant_text || "(no text reply)",
            toolCalls: Array.isArray(res.tool_calls) ? res.tool_calls : [],
            sceneChanged: res.scene_changed === true,
            meta: res.scene_note ? `${meta} · ${res.scene_note}` : meta,
          },
        ]);
        if (res.scene_changed === true) {
          await onSceneChanged();
          onToast("ok", "AI edit applied · Undo with ⌘Z");
        }
      } catch (err) {
        seqRef.current += 1;
        setMessages((prev) => [...prev, { id: seqRef.current, role: "error", content: errorText(err) }]);
      } finally {
        busyRef.current = false;
        setBusy(false);
      }
    },
    [messages, activeCompoundId, onSceneChanged, onToast],
  );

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

  const providerStatus = useCallback(
    (kind: AiProviderKind): { label: string; tone: string } => {
      const detected = providers?.providers.find((p) => p.kind === kind);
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

  return (
    <aside className="ai-drawer" role="dialog" aria-label="AI Assistant & MCP Hub">
      <header className="ai-drawer-head">
        <div className="ai-drawer-title">
          <span className="brand-dot" />
          <strong>AI &amp; MCP</strong>
          <span className="ai-drawer-shortcut">⇧⌘I</span>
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
            <span className={`ai-badge ${badge.tone}`}>{badge.label}</span>
            {messages.length > 0 && (
              <button
                type="button"
                className="ai-link-btn"
                disabled={busy}
                onClick={() => setMessages([])}
                title="Clear chat history"
              >
                Clear
              </button>
            )}
            <button type="button" className="ai-link-btn" onClick={() => setTab("providers")}>
              Change
            </button>
          </div>

          <div className="ai-quick-actions">
            {QUICK_ACTIONS.map((q) => (
              <button
                key={q.label}
                type="button"
                className="ai-chip"
                disabled={busy}
                onClick={() => void send(q.prompt)}
                title={q.prompt}
              >
                {q.label}
              </button>
            ))}
          </div>

          <div className="ai-messages" ref={listRef}>
            {messages.length === 0 && (
              <p className="ai-empty">
                Ask about the active compound, draft a scheme, or check an NMR spectrum. Masses, InChIKeys and
                peaks come from BondSmith's own tools, never from the model's memory.
              </p>
            )}
            {messages.map((m) => (
              <div key={m.id} className={`ai-msg ai-msg-${m.role}`}>
                <div className="ai-msg-body">{m.content}</div>
                {m.toolCalls && m.toolCalls.length > 0 && (
                  <div className="ai-tool-pills">
                    {m.toolCalls.map((t, i) => {
                      const key = `${m.id}:${i}`;
                      return (
                        <button
                          key={key}
                          type="button"
                          className={`ai-tool-pill ${t.ok ? "is-ok" : "is-fail"} ${expanded[key] ? "is-open" : ""}`}
                          onClick={() => setExpanded((prev) => ({ ...prev, [key]: !prev[key] }))}
                          title={t.summary}
                        >
                          <span>
                            {t.ok ? "✓" : "✕"} {t.name}
                          </span>
                          {expanded[key] && <span className="ai-tool-summary">{t.summary}</span>}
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
            ))}
            {busy && <div className="ai-msg ai-msg-pending">Working…</div>}
          </div>

          <form
            className="ai-composer"
            onSubmit={(e) => {
              e.preventDefault();
              void send(prompt);
            }}
          >
            <textarea
              ref={inputRef}
              className="ai-input"
              rows={2}
              value={prompt}
              placeholder="Ask BondSmith AI…  (Enter to send · ⇧Enter for a new line)"
              onChange={(e) => setPrompt(e.target.value)}
              onKeyDown={(e) => {
                if (e.key === "Enter" && !e.shiftKey && !e.nativeEvent.isComposing) {
                  e.preventDefault();
                  void send(prompt);
                }
              }}
            />
            <button type="submit" className="chrome-pill-btn is-primary" disabled={busy || !prompt.trim()}>
              Send
            </button>
          </form>
        </section>
      )}

      {tab === "providers" && (
        <section className="ai-pane ai-providers">
          <div className="ai-pane-toolbar">
            <span className="ai-muted">Bring your own subscription or key. Keys stay in a local 0600 file.</span>
            <button type="button" className="chrome-pill-btn" onClick={() => void detect()} disabled={detecting}>
              {detecting ? "Detecting…" : "Refresh Detection"}
            </button>
          </div>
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
                  {isSelected && (
                    <div className="ai-provider-form">
                      {isCli(card.kind) ? (
                        <p className="ai-muted">Uses the CLI's own sign-in and default model. No key needed.</p>
                      ) : (
                        <label className="ai-field">
                          <span>Model</span>
                          <input
                            type="text"
                            value={modelDraft}
                            onChange={(e) => setModelDraft(e.target.value)}
                            list={`ai-models-${card.kind}`}
                            spellCheck={false}
                          />
                          {(detected?.models ?? []).length > 0 && (
                            <datalist id={`ai-models-${card.kind}`}>
                              {(detected?.models ?? []).map((m) => (
                                <option key={m} value={m} />
                              ))}
                            </datalist>
                          )}
                        </label>
                      )}
                      {hasBaseUrl(card.kind) && (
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
