//! BYO AI provider detection, local subscription CLI bridges (`claude`, `codex`, `gemini`),
//! and direct HTTPS/local multi-turn tool-calling clients (Anthropic, OpenAI-compatible,
//! Google Gemini, Ollama).
//!
//! Zero BondSmith cloud proxy — all traffic flows directly from the user's machine to their
//! chosen local CLI, local Ollama/LM Studio server, or personal API endpoint.

use std::collections::BTreeSet;
use std::ffi::OsString;
use std::fs::{self, OpenOptions};
use std::io::{Read as _, Write as _};
use std::net::IpAddr;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::thread;
use std::time::{Duration, Instant};

use chem_model::SceneGraph;
use reqwest::redirect::Policy;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::config::{AiSettings, ProviderKind, default_config_dir, non_empty_env, url_host_is};
use crate::error::AiError;
use crate::tools::{ToolContext, ToolEngine, ToolSpec};

static NEXT_MCP_CFG_SEQ: AtomicU64 = AtomicU64::new(0);

/// Hard execution deadline enforced on local subscription CLI subprocesses (`claude`, `codex`, `gemini`).
pub const CLI_SUBPROCESS_TIMEOUT: Duration = Duration::from_secs(120);

/// Chemistry/NMR assistant system prompt shared across all direct API providers.
pub const SYSTEM_PROMPT: &str = "You are BondSmith AI, a local-first chemistry and NMR spectroscopy assistant. \
Always call the provided BondSmith tools for molecular masses, formulas, InChIKeys, 2D structure layout, \
reaction scheme construction, Bruker 1D NMR processing, and Experimental Section HRMS calculations — NEVER fabricate \
masses, InChIKeys, or NMR peaks. When discussing NMR chemical shifts against a structure, clearly state that \
shift-window checks are heuristic literature checks, not DFT quantum-chemical shift predictions.";

/// Discovery record for one BYO AI provider or local subscription CLI.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct DetectedProvider {
    pub kind: ProviderKind,
    pub name: String,
    pub available: bool,
    /// `"subscription_cli"` | `"local_server"` | `"api_key"`
    pub mode: String,
    pub detail: String,
    #[serde(default)]
    pub models: Vec<String>,
}

/// Chat message role.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ChatRole {
    System,
    User,
    Assistant,
}

/// Single conversation turn supplied to [`AiClient::chat`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ChatMessage {
    pub role: ChatRole,
    pub content: String,
}

/// Record of one tool call executed during a multi-turn assistant response.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ToolCallTrace {
    pub name: String,
    pub arguments: Value,
    pub summary: String,
    pub ok: bool,
}

/// Final response from [`AiClient::chat`].
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ChatResponse {
    pub text: String,
    pub provider: ProviderKind,
    pub model: String,
    pub rounds: usize,
    pub tool_calls_made: Vec<ToolCallTrace>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mutated_scene: Option<SceneGraph>,
}

/// Probes installed subscription CLIs (`claude`, `codex`, `gemini`), running local inference
/// servers (`Ollama` on `11434`, `LM Studio` on `1234` with strict 400ms timeout), and configured
/// environment API keys (`ANTHROPIC_API_KEY`, `OPENAI_API_KEY`, `GEMINI_API_KEY`, `OPENROUTER_API_KEY`).
#[must_use]
pub fn detect_available_providers(settings: Option<&AiSettings>) -> Vec<DetectedProvider> {
    let default_settings = AiSettings::default();
    let cfg = settings.unwrap_or(&default_settings);
    let mut out = Vec::with_capacity(7);

    // 1. Subscription CLIs
    for (kind, bin_default, override_path, desc) in [
        (
            ProviderKind::ClaudeCli,
            "claude",
            cfg.claude_cli_path.as_deref(),
            "Claude Pro/Max/Teams subscription",
        ),
        (
            ProviderKind::CodexCli,
            "codex",
            cfg.codex_cli_path.as_deref(),
            "ChatGPT Plus/Pro/Teams subscription",
        ),
        (
            ProviderKind::GeminiCli,
            "gemini",
            cfg.gemini_cli_path.as_deref(),
            "Google AI Pro/Ultra subscription",
        ),
    ] {
        let found = find_executable(override_path.unwrap_or(bin_default));
        out.push(DetectedProvider {
            kind,
            name: kind.display_name().to_owned(),
            available: found.is_some(),
            mode: "subscription_cli".to_owned(),
            detail: match found {
                Some(p) => format!("{desc} ({})", p.display()),
                None => format!("`{bin_default}` not found on PATH"),
            },
            models: Vec::new(),
        });
    }

    // 2. Local offline servers (strict 400 ms probe timeout)
    let ollama_url = cfg.ollama_base_url.trim_end_matches('/');
    let ollama_models = probe_ollama_models(ollama_url, Duration::from_millis(400));
    let ollama_avail = ollama_models.as_ref().is_some_and(|m| !m.is_empty());
    out.push(DetectedProvider {
        kind: ProviderKind::OllamaLocal,
        name: ProviderKind::OllamaLocal.display_name().to_owned(),
        available: ollama_avail,
        mode: "local_server".to_owned(),
        detail: match &ollama_models {
            Some(m) if m.is_empty() => {
                format!("Ollama running at {ollama_url} (0 models pulled)")
            }
            Some(m) => format!("Ollama running at {ollama_url} ({} model(s))", m.len()),
            None => format!("Ollama not reachable at {ollama_url}"),
        },
        models: ollama_models.unwrap_or_default(),
    });

    let lm_studio_models = probe_openai_models("http://127.0.0.1:1234/v1", Duration::from_millis(400));

    // 3. Direct API keys
    let has_anthropic = cfg.resolve_anthropic_key().is_some();
    out.push(DetectedProvider {
        kind: ProviderKind::AnthropicApi,
        name: ProviderKind::AnthropicApi.display_name().to_owned(),
        available: has_anthropic,
        mode: "api_key".to_owned(),
        detail: if has_anthropic {
            format!("API key configured (model: {})", cfg.anthropic_model)
        } else {
            "Set Anthropic API key in settings or ANTHROPIC_API_KEY".to_owned()
        },
        models: vec![cfg.anthropic_model.clone()],
    });

    let has_openai = cfg.resolve_openai_key().is_some();
    let openai_avail = has_openai || lm_studio_models.is_some();
    let openai_detail = if has_openai {
        let env_hint = if non_empty_env("OPENROUTER_API_KEY").is_some()
            && url_host_is(&cfg.openai_base_url, "openrouter.ai")
        {
            "OpenRouter"
        } else {
            &cfg.openai_base_url
        };
        format!("Configured ({env_hint}, model: {})", cfg.openai_model)
    } else if let Some(ref m) = lm_studio_models {
        format!(
            "LM Studio detected at http://127.0.0.1:1234/v1 ({} model(s))",
            m.len()
        )
    } else {
        "Set OpenAI/OpenRouter/DeepSeek key or start LM Studio on :1234".to_owned()
    };
    out.push(DetectedProvider {
        kind: ProviderKind::OpenAiCompatibleApi,
        name: ProviderKind::OpenAiCompatibleApi.display_name().to_owned(),
        available: openai_avail,
        mode: if has_openai {
            "api_key".to_owned()
        } else {
            "local_server".to_owned()
        },
        detail: openai_detail,
        models: lm_studio_models.unwrap_or_else(|| vec![cfg.openai_model.clone()]),
    });

    let has_gemini = cfg.resolve_gemini_key().is_some();
    out.push(DetectedProvider {
        kind: ProviderKind::GeminiApi,
        name: ProviderKind::GeminiApi.display_name().to_owned(),
        available: has_gemini,
        mode: "api_key".to_owned(),
        detail: if has_gemini {
            format!("API key configured (model: {})", cfg.gemini_model)
        } else {
            "Set Gemini API key in settings or GEMINI_API_KEY".to_owned()
        },
        models: vec![cfg.gemini_model.clone()],
    });

    out
}

/// Returns `PATH` directories augmented with standard macOS/Linux/user CLI locations
/// so Finder-launched `.app` bundles (which inherit minimal `/usr/bin:/bin:/usr/sbin:/sbin`)
/// still discover Homebrew, Volta, Bun, Cargo, npm-global, `~/.local/bin`, and newest NVM Node.
#[must_use]
pub fn augmented_path_dirs() -> Vec<PathBuf> {
    let mut dirs: Vec<PathBuf> = Vec::new();
    let mut seen: BTreeSet<PathBuf> = BTreeSet::new();
    let mut push_unique = |p: PathBuf| {
        if !p.as_os_str().is_empty() && seen.insert(p.clone()) {
            dirs.push(p);
        }
    };

    if let Some(path_var) = std::env::var_os("PATH") {
        for dir in std::env::split_paths(&path_var) {
            push_unique(dir);
        }
    }

    push_unique(PathBuf::from("/opt/homebrew/bin"));
    push_unique(PathBuf::from("/usr/local/bin"));

    if let Some(home) = std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .map(PathBuf::from)
    {
        for rel in [
            ".local/bin",
            ".volta/bin",
            ".bun/bin",
            ".cargo/bin",
            ".npm-global/bin",
        ] {
            push_unique(home.join(rel));
        }

        if let Some(newest_nvm_bin) = find_newest_nvm_node_bin(&home) {
            push_unique(newest_nvm_bin);
        }
    }

    dirs
}

fn find_newest_nvm_node_bin(home: &Path) -> Option<PathBuf> {
    let versions_dir = home.join(".nvm").join("versions").join("node");
    let entries = fs::read_dir(&versions_dir).ok()?;
    let mut candidates: Vec<((u64, u64, u64), String, PathBuf)> = Vec::new();
    for entry in entries.flatten() {
        let path = entry.path();
        let bin = path.join("bin");
        if !bin.is_dir() {
            continue;
        }
        let name = entry.file_name().to_string_lossy().into_owned();
        let trimmed = name.trim_start_matches('v');
        let mut parts = trimmed.split('.');
        let major = parts.next().and_then(|s| s.parse::<u64>().ok()).unwrap_or(0);
        let minor = parts.next().and_then(|s| s.parse::<u64>().ok()).unwrap_or(0);
        let patch = parts
            .next()
            .and_then(|s| s.split('-').next())
            .and_then(|s| s.parse::<u64>().ok())
            .unwrap_or(0);
        candidates.push(((major, minor, patch), name, bin));
    }
    candidates.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.cmp(&a.1)));
    candidates.into_iter().next().map(|(_, _, bin)| bin)
}

fn augmented_path_env() -> OsString {
    let dirs = augmented_path_dirs();
    std::env::join_paths(&dirs)
        .unwrap_or_else(|_| std::env::var_os("PATH").unwrap_or_default())
}

fn is_executable_file(path: &Path) -> bool {
    if !path.is_file() {
        return false;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        fs::metadata(path)
            .map(|m| (m.permissions().mode() & 0o111) != 0)
            .unwrap_or(false)
    }
    #[cfg(not(unix))]
    {
        true
    }
}

pub(crate) fn find_executable_in_dirs(name_or_path: &str, dirs: &[PathBuf]) -> Option<PathBuf> {
    let trimmed = name_or_path.trim();
    if trimmed.is_empty() {
        return None;
    }
    let p = PathBuf::from(trimmed);
    if p.components().count() > 1 {
        return is_executable_file(&p).then_some(p);
    }
    for dir in dirs {
        let candidate = dir.join(trimmed);
        if is_executable_file(&candidate) {
            return Some(candidate);
        }
        #[cfg(windows)]
        {
            for ext in ["exe", "cmd", "bat"] {
                let win_cand = dir.join(format!("{trimmed}.{ext}"));
                if is_executable_file(&win_cand) {
                    return Some(win_cand);
                }
            }
        }
    }
    None
}

/// Resolves an executable by explicit path or across [`augmented_path_dirs`], verifying Unix
/// execute permissions (`mode & 0o111 != 0`).
#[must_use]
pub fn find_executable(name_or_path: &str) -> Option<PathBuf> {
    find_executable_in_dirs(name_or_path, &augmented_path_dirs())
}

fn probe_ollama_models(base_url: &str, timeout: Duration) -> Option<Vec<String>> {
    let client = reqwest::blocking::Client::builder()
        .timeout(timeout)
        .redirect(Policy::none())
        .build()
        .ok()?;
    let resp = client.get(format!("{base_url}/api/tags")).send().ok()?;
    if !resp.status().is_success() {
        return None;
    }
    let json: Value = resp.json().ok()?;
    let models = json
        .get("models")
        .and_then(Value::as_array)
        .map(|arr| {
            arr.iter()
                .filter_map(|m| m.get("name").and_then(Value::as_str).map(ToOwned::to_owned))
                .collect()
        })
        .unwrap_or_default();
    Some(models)
}

fn probe_openai_models(base_url: &str, timeout: Duration) -> Option<Vec<String>> {
    let client = reqwest::blocking::Client::builder()
        .timeout(timeout)
        .redirect(Policy::none())
        .build()
        .ok()?;
    let resp = client
        .get(format!("{}/models", base_url.trim_end_matches('/')))
        .send()
        .ok()?;
    if !resp.status().is_success() {
        return None;
    }
    let json: Value = resp.json().ok()?;
    let models = json
        .get("data")
        .and_then(Value::as_array)
        .map(|arr| {
            arr.iter()
                .filter_map(|m| m.get("id").and_then(Value::as_str).map(ToOwned::to_owned))
                .collect()
        })
        .unwrap_or_default();
    Some(models)
}

/// High-level BYO AI client executing multi-turn tool-calling chats against [`ToolEngine`].
#[derive(Clone, Debug)]
pub struct AiClient {
    http: reqwest::blocking::Client,
    http_local: reqwest::blocking::Client,
    engine: ToolEngine,
}

impl Default for AiClient {
    fn default() -> Self {
        Self::new()
    }
}

impl AiClient {
    #[must_use]
    pub fn new() -> Self {
        let http = reqwest::blocking::Client::builder()
            .timeout(Duration::from_secs(120))
            .redirect(Policy::none())
            .build()
            .expect("blocking reqwest client");
        let http_local = reqwest::blocking::Client::builder()
            .timeout(Duration::from_secs(300))
            .redirect(Policy::none())
            .build()
            .expect("blocking local reqwest client");
        Self {
            http,
            http_local,
            engine: ToolEngine::new(),
        }
    }

    /// Runs a chat turn (with automatic multi-turn tool execution up to `settings.max_tool_rounds`)
    /// using the active provider configured in `settings`.
    pub fn chat(
        &self,
        settings: &AiSettings,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
    ) -> Result<ChatResponse, AiError> {
        let max_rounds = settings.max_tool_rounds.clamp(1, 16);
        match settings.active_provider {
            ProviderKind::AnthropicApi => self.chat_anthropic(settings, messages, ctx, max_rounds),
            ProviderKind::OpenAiCompatibleApi => {
                self.chat_openai_compatible(settings, messages, ctx, max_rounds)
            }
            ProviderKind::GeminiApi => self.chat_gemini(settings, messages, ctx, max_rounds),
            ProviderKind::OllamaLocal => self.chat_ollama(settings, messages, ctx, max_rounds),
            ProviderKind::ClaudeCli => self.chat_claude_cli(settings, messages, ctx, max_rounds),
            ProviderKind::CodexCli => self.chat_codex_cli(settings, messages, ctx, max_rounds),
            ProviderKind::GeminiCli => self.chat_gemini_cli(settings, messages, ctx, max_rounds),
        }
    }

    // ------------------------------------------------------------------------
    // 1. Anthropic Messages API (`x-api-key`, `anthropic-version: 2023-06-01`)
    // ------------------------------------------------------------------------
    fn chat_anthropic(
        &self,
        settings: &AiSettings,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let api_key = settings.resolve_anthropic_key().ok_or_else(|| {
            AiError::Config("Anthropic API key not configured (set in settings or ANTHROPIC_API_KEY)".to_owned())
        })?;
        let base = settings
            .anthropic_base_url
            .as_deref()
            .unwrap_or("https://api.anthropic.com")
            .trim_end_matches('/');
        let url = format!("{base}/v1/messages");

        let tools: Vec<Value> = self
            .engine
            .tool_specs()
            .into_iter()
            .map(tool_to_anthropic)
            .collect();

        let (extra_sys, turns) = sanitize_alternating_history(messages);
        let mut system_parts = vec![SYSTEM_PROMPT.to_owned()];
        system_parts.extend(extra_sys);
        if let Some(ref summary) = ctx.active_study_summary {
            system_parts.push(format_active_study_context(summary));
        }
        let mut convo: Vec<Value> = turns
            .into_iter()
            .map(|(role, content)| {
                let role_str = match role {
                    ChatRole::User => "user",
                    ChatRole::Assistant => "assistant",
                    ChatRole::System => "user",
                };
                json!({ "role": role_str, "content": content })
            })
            .collect();
        let system_prompt = system_parts.join("\n\n");

        let mut traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;

        for round in 1..=max_rounds {
            let body = json!({
                "model": settings.anthropic_model,
                "max_tokens": 4096,
                "system": system_prompt,
                "tools": tools,
                "messages": convo,
            });
            let resp = self
                .http
                .post(&url)
                .header("x-api-key", &api_key)
                .header("anthropic-version", "2023-06-01")
                .json(&body)
                .send()
                .map_err(|e| AiError::Http(e.without_url().to_string()))?;
            let status = resp.status();
            let payload: Value = resp.json().map_err(|e| {
                AiError::Http(format!("Anthropic response parse failed: {}", e.without_url()))
            })?;
            if !status.is_success() {
                return Err(AiError::Provider {
                    provider: "anthropic".to_owned(),
                    message: format!("HTTP {status}: {payload}"),
                });
            }

            let content_blocks = payload
                .get("content")
                .and_then(Value::as_array)
                .cloned()
                .unwrap_or_default();

            let mut text_out = String::new();
            let mut tool_uses = Vec::new();
            for block in &content_blocks {
                match block.get("type").and_then(Value::as_str) {
                    Some("text") => {
                        if let Some(t) = block.get("text").and_then(Value::as_str) {
                            if !text_out.is_empty() {
                                text_out.push('\n');
                            }
                            text_out.push_str(t);
                        }
                    }
                    Some("tool_use") => {
                        let id = block
                            .get("id")
                            .and_then(Value::as_str)
                            .unwrap_or("tool_call")
                            .to_owned();
                        let name = block
                            .get("name")
                            .and_then(Value::as_str)
                            .unwrap_or("")
                            .to_owned();
                        let input = block.get("input").cloned().unwrap_or_else(|| json!({}));
                        tool_uses.push((id, name, input));
                    }
                    _ => {}
                }
            }

            if tool_uses.is_empty() {
                return Ok(ChatResponse {
                    text: text_out,
                    provider: ProviderKind::AnthropicApi,
                    model: settings.anthropic_model.clone(),
                    rounds: round,
                    tool_calls_made: traces,
                    mutated_scene: last_scene,
                });
            }

            convo.push(json!({ "role": "assistant", "content": content_blocks }));
            let mut result_blocks = Vec::with_capacity(tool_uses.len());
            for (id, name, input) in tool_uses {
                let (content_str, is_error) =
                    self.run_tool_and_record(&name, input, ctx, &mut traces, &mut last_scene);
                result_blocks.push(json!({
                    "type": "tool_result",
                    "tool_use_id": id,
                    "content": content_str,
                    "is_error": is_error,
                }));
            }
            convo.push(json!({ "role": "user", "content": result_blocks }));
        }

        Err(AiError::MaxToolRoundsExceeded(max_rounds))
    }

    // ------------------------------------------------------------------------
    // 2. OpenAI-Compatible API (OpenAI, OpenRouter, DeepSeek, Groq, LM Studio, vLLM)
    // ------------------------------------------------------------------------
    fn chat_openai_compatible(
        &self,
        settings: &AiSettings,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let (normalized_base, is_loopback) =
            normalize_openai_base_url(&settings.openai_base_url)?;
        let api_key = settings.resolve_openai_key();
        if api_key.is_none() && !is_loopback {
            return Err(AiError::Config(
                "OpenAI-compatible API key not configured (set in settings or OPENAI_API_KEY)"
                    .to_owned(),
            ));
        }
        let url = format!("{normalized_base}/chat/completions");
        let http_client = if is_loopback {
            &self.http_local
        } else {
            &self.http
        };

        let tools: Vec<Value> = self
            .engine
            .tool_specs()
            .into_iter()
            .map(tool_to_openai)
            .collect();

        let mut sys = SYSTEM_PROMPT.to_owned();
        if let Some(ref summary) = ctx.active_study_summary {
            sys.push_str("\n\n");
            sys.push_str(&format_active_study_context(summary));
        }
        let mut convo = vec![json!({ "role": "system", "content": sys })];
        for m in messages {
            let role = match m.role {
                ChatRole::System => "system",
                ChatRole::User => "user",
                ChatRole::Assistant => "assistant",
            };
            convo.push(json!({ "role": role, "content": m.content }));
        }

        let mut traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;

        for round in 1..=max_rounds {
            let body = json!({
                "model": settings.openai_model,
                "messages": convo,
                "tools": tools,
            });
            let mut req = http_client.post(&url).json(&body);
            if let Some(ref key) = api_key {
                req = req.bearer_auth(key);
            }
            let resp = req
                .send()
                .map_err(|e| AiError::Http(e.without_url().to_string()))?;
            let status = resp.status();
            let payload: Value = resp.json().map_err(|e| {
                AiError::Http(format!("OpenAI response parse failed: {}", e.without_url()))
            })?;
            if !status.is_success() {
                return Err(AiError::Provider {
                    provider: "openai_compatible".to_owned(),
                    message: format!("HTTP {status}: {payload}"),
                });
            }

            let msg = payload
                .get("choices")
                .and_then(Value::as_array)
                .and_then(|c| c.first())
                .and_then(|c| c.get("message"))
                .cloned()
                .ok_or_else(|| AiError::Provider {
                    provider: "openai_compatible".to_owned(),
                    message: "response missing choices[0].message".to_owned(),
                })?;

            let tool_calls = msg
                .get("tool_calls")
                .and_then(Value::as_array)
                .cloned()
                .unwrap_or_default();

            if tool_calls.is_empty() {
                let text = msg
                    .get("content")
                    .and_then(Value::as_str)
                    .unwrap_or("")
                    .to_owned();
                return Ok(ChatResponse {
                    text,
                    provider: ProviderKind::OpenAiCompatibleApi,
                    model: settings.openai_model.clone(),
                    rounds: round,
                    tool_calls_made: traces,
                    mutated_scene: last_scene,
                });
            }

            convo.push(msg);
            for tc in tool_calls {
                let id = tc
                    .get("id")
                    .and_then(Value::as_str)
                    .unwrap_or("call_0")
                    .to_owned();
                let name = tc
                    .get("function")
                    .and_then(|f| f.get("name"))
                    .and_then(Value::as_str)
                    .unwrap_or("")
                    .to_owned();
                let raw_args = tc
                    .get("function")
                    .and_then(|f| f.get("arguments"))
                    .cloned()
                    .unwrap_or_else(|| json!({}));
                let args = match raw_args {
                    Value::String(s) => serde_json::from_str(&s).unwrap_or_else(|_| json!({})),
                    other => other,
                };
                let (content_str, _) =
                    self.run_tool_and_record(&name, args, ctx, &mut traces, &mut last_scene);
                convo.push(json!({
                    "role": "tool",
                    "tool_call_id": id,
                    "content": content_str,
                }));
            }
        }

        Err(AiError::MaxToolRoundsExceeded(max_rounds))
    }

    // ------------------------------------------------------------------------
    // 3. Google Gemini `generateContent` API (`functionDeclarations` loop)
    // ------------------------------------------------------------------------
    fn chat_gemini(
        &self,
        settings: &AiSettings,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let api_key = settings.resolve_gemini_key().ok_or_else(|| {
            AiError::Config(
                "Gemini API key not configured (set in settings or GEMINI_API_KEY)".to_owned(),
            )
        })?;
        let base = settings
            .gemini_base_url
            .as_deref()
            .unwrap_or("https://generativelanguage.googleapis.com")
            .trim_end_matches('/');
        let raw_model = settings.gemini_model.trim();
        let stripped_model = raw_model.strip_prefix("models/").unwrap_or(raw_model);
        let encoded_model = percent_encode_path_segment(stripped_model);
        let url = format!("{base}/v1beta/models/{encoded_model}:generateContent");

        let declarations: Vec<Value> = self
            .engine
            .tool_specs()
            .into_iter()
            .map(tool_to_gemini)
            .collect();

        let (extra_sys, turns) = sanitize_alternating_history(messages);
        let mut system_parts = vec![SYSTEM_PROMPT.to_owned()];
        system_parts.extend(extra_sys);
        if let Some(ref summary) = ctx.active_study_summary {
            system_parts.push(format_active_study_context(summary));
        }

        let mut contents: Vec<Value> = turns
            .into_iter()
            .map(|(role, content)| {
                let role_str = match role {
                    ChatRole::User => "user",
                    ChatRole::Assistant => "model",
                    ChatRole::System => "user",
                };
                json!({
                    "role": role_str,
                    "parts": [{ "text": content }]
                })
            })
            .collect();

        let mut traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;

        for round in 1..=max_rounds {
            let body = json!({
                "systemInstruction": {
                    "parts": [{ "text": system_parts.join("\n\n") }]
                },
                "tools": [{ "functionDeclarations": declarations }],
                "contents": contents,
            });
            let resp = self
                .http
                .post(&url)
                .header("x-goog-api-key", &api_key)
                .json(&body)
                .send()
                .map_err(|e| AiError::Http(e.without_url().to_string()))?;
            let status = resp.status();
            let payload: Value = resp.json().map_err(|e| {
                AiError::Http(format!("Gemini response parse failed: {}", e.without_url()))
            })?;
            if !status.is_success() {
                return Err(AiError::Provider {
                    provider: "gemini".to_owned(),
                    message: format!("HTTP {status}: {payload}"),
                });
            }

            let parts = payload
                .get("candidates")
                .and_then(Value::as_array)
                .and_then(|c| c.first())
                .and_then(|c| c.get("content"))
                .and_then(|c| c.get("parts"))
                .and_then(Value::as_array)
                .cloned()
                .unwrap_or_default();

            let mut text_out = String::new();
            let mut fn_calls = Vec::new();
            for p in &parts {
                if let Some(t) = p.get("text").and_then(Value::as_str) {
                    if !text_out.is_empty() {
                        text_out.push('\n');
                    }
                    text_out.push_str(t);
                }
                if let Some(fc) = p.get("functionCall") {
                    let name = fc
                        .get("name")
                        .and_then(Value::as_str)
                        .unwrap_or("")
                        .to_owned();
                    let args = fc.get("args").cloned().unwrap_or_else(|| json!({}));
                    fn_calls.push((name, args));
                }
            }

            if fn_calls.is_empty() {
                return Ok(ChatResponse {
                    text: text_out,
                    provider: ProviderKind::GeminiApi,
                    model: settings.gemini_model.clone(),
                    rounds: round,
                    tool_calls_made: traces,
                    mutated_scene: last_scene,
                });
            }

            contents.push(json!({ "role": "model", "parts": parts }));
            let mut response_parts = Vec::with_capacity(fn_calls.len());
            for (name, args) in fn_calls {
                let (content_str, _) =
                    self.run_tool_and_record(&name, args, ctx, &mut traces, &mut last_scene);
                let result_val: Value =
                    serde_json::from_str(&content_str).unwrap_or_else(|_| json!({ "output": content_str }));
                response_parts.push(json!({
                    "functionResponse": {
                        "name": name,
                        "response": { "result": result_val }
                    }
                }));
            }
            contents.push(json!({ "role": "user", "parts": response_parts }));
        }

        Err(AiError::MaxToolRoundsExceeded(max_rounds))
    }

    // ------------------------------------------------------------------------
    // 4. Ollama Local Offline Server (`http://127.0.0.1:11434/api/chat`)
    // ------------------------------------------------------------------------
    fn chat_ollama(
        &self,
        settings: &AiSettings,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let url = format!("{}/api/chat", settings.ollama_base_url.trim_end_matches('/'));
        let tools: Vec<Value> = self
            .engine
            .tool_specs()
            .into_iter()
            .map(tool_to_openai)
            .collect();

        let mut sys = SYSTEM_PROMPT.to_owned();
        if let Some(ref summary) = ctx.active_study_summary {
            sys.push_str("\n\n");
            sys.push_str(&format_active_study_context(summary));
        }
        let mut convo = vec![json!({ "role": "system", "content": sys })];
        for m in messages {
            let role = match m.role {
                ChatRole::System => "system",
                ChatRole::User => "user",
                ChatRole::Assistant => "assistant",
            };
            convo.push(json!({ "role": role, "content": m.content }));
        }

        let mut traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;

        for round in 1..=max_rounds {
            let body = json!({
                "model": settings.ollama_model,
                "stream": false,
                "messages": convo,
                "tools": tools,
            });
            let resp = self
                .http_local
                .post(&url)
                .json(&body)
                .send()
                .map_err(|e| AiError::Http(e.without_url().to_string()))?;
            let status = resp.status();
            let payload: Value = resp.json().map_err(|e| {
                AiError::Http(format!("Ollama response parse failed: {}", e.without_url()))
            })?;
            if !status.is_success() {
                let err_text = payload.to_string();
                if status.as_u16() == 400
                    && err_text
                        .to_ascii_lowercase()
                        .contains("does not support tools")
                {
                    return self.chat_ollama_fenced_fallback(
                        &url, settings, messages, ctx, max_rounds,
                    );
                }
                return Err(AiError::Provider {
                    provider: "ollama".to_owned(),
                    message: format!("HTTP {status}: {payload}"),
                });
            }

            let msg = payload.get("message").cloned().unwrap_or_else(|| json!({}));
            let tool_calls = msg
                .get("tool_calls")
                .and_then(Value::as_array)
                .cloned()
                .unwrap_or_default();

            if tool_calls.is_empty() {
                let text = msg
                    .get("content")
                    .and_then(Value::as_str)
                    .unwrap_or("")
                    .to_owned();
                return Ok(ChatResponse {
                    text,
                    provider: ProviderKind::OllamaLocal,
                    model: settings.ollama_model.clone(),
                    rounds: round,
                    tool_calls_made: traces,
                    mutated_scene: last_scene,
                });
            }

            convo.push(msg);
            for tc in tool_calls {
                let name = tc
                    .get("function")
                    .and_then(|f| f.get("name"))
                    .and_then(Value::as_str)
                    .unwrap_or("")
                    .to_owned();
                let raw_args = tc
                    .get("function")
                    .and_then(|f| f.get("arguments"))
                    .cloned()
                    .unwrap_or_else(|| json!({}));
                let args = match raw_args {
                    Value::String(s) => serde_json::from_str(&s).unwrap_or_else(|_| json!({})),
                    other => other,
                };
                let (content_str, _) =
                    self.run_tool_and_record(&name, args, ctx, &mut traces, &mut last_scene);
                convo.push(json!({
                    "role": "tool",
                    "tool_name": name,
                    "content": content_str,
                }));
            }
        }

        Err(AiError::MaxToolRoundsExceeded(max_rounds))
    }

    /// Fallback for Ollama models that reject native `"tools"` (HTTP 400 `"does not support tools"`):
    /// injects the `bondsmith_tool` fenced-block protocol and runs multi-turn follow-up on read tools.
    fn chat_ollama_fenced_fallback(
        &self,
        url: &str,
        settings: &AiSettings,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let mut sys = format!(
            "{SYSTEM_PROMPT}\n\n{}",
            format_cli_tool_instructions(&self.engine)
        );
        if let Some(ref summary) = ctx.active_study_summary {
            sys.push_str("\n\n");
            sys.push_str(&format_active_study_context(summary));
        }

        let mut convo = vec![json!({ "role": "system", "content": sys })];
        for m in messages {
            let role = match m.role {
                ChatRole::System => "system",
                ChatRole::User => "user",
                ChatRole::Assistant => "assistant",
            };
            convo.push(json!({ "role": role, "content": m.content }));
        }

        let mut all_traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;
        let mut prev_call_sig: Option<String> = None;

        for round in 1..=max_rounds {
            let body = json!({
                "model": settings.ollama_model,
                "stream": false,
                "messages": convo,
            });
            let resp = self
                .http_local
                .post(url)
                .json(&body)
                .send()
                .map_err(|e| AiError::Http(e.without_url().to_string()))?;
            let status = resp.status();
            let payload: Value = resp.json().map_err(|e| {
                AiError::Http(format!("Ollama response parse failed: {}", e.without_url()))
            })?;
            if !status.is_success() {
                return Err(AiError::Provider {
                    provider: "ollama".to_owned(),
                    message: format!("HTTP {status}: {payload}"),
                });
            }

            let raw_text = payload
                .get("message")
                .and_then(|m| m.get("content"))
                .and_then(Value::as_str)
                .unwrap_or("")
                .to_owned();
            let outcome = self.execute_cli_tool_blocks_with_results(&raw_text, ctx);
            if outcome.mutated_scene.is_some() {
                last_scene = outcome.mutated_scene;
            }
            let call_sig = round_tool_signature(&outcome.traces);
            all_traces.extend(outcome.traces);

            let has_read_tools = outcome
                .outputs
                .iter()
                .any(|(name, _, _)| is_read_or_analysis_tool(name));
            if !has_read_tools {
                return Ok(ChatResponse {
                    text: outcome.text,
                    provider: ProviderKind::OllamaLocal,
                    model: settings.ollama_model.clone(),
                    rounds: round,
                    tool_calls_made: all_traces,
                    mutated_scene: last_scene,
                });
            }

            if round >= max_rounds || prev_call_sig.as_deref() == Some(call_sig.as_str()) {
                return Ok(ChatResponse {
                    text: append_tool_outputs_to_text(&outcome.text, &outcome.outputs),
                    provider: ProviderKind::OllamaLocal,
                    model: settings.ollama_model.clone(),
                    rounds: round,
                    tool_calls_made: all_traces,
                    mutated_scene: last_scene,
                });
            }
            prev_call_sig = Some(call_sig);
            convo.push(json!({ "role": "assistant", "content": raw_text }));
            convo.push(json!({
                "role": "user",
                "content": format_tool_results_followup(&outcome.outputs),
            }));
        }

        Err(AiError::MaxToolRoundsExceeded(max_rounds))
    }

    // ------------------------------------------------------------------------
    // 5. Local Subscription CLIs (`claude`, `codex`, `gemini`) with Live Tools
    // ------------------------------------------------------------------------

    /// Builds the flattened CLI prompt including the compact BondSmith tool-protocol
    /// specification so subscription CLIs (`claude`, `codex`, `gemini`) can emit
    /// ```` ```bondsmith_tool ```` blocks to mutate the canvas or run chemistry/NMR tools.
    #[must_use]
    pub fn build_cli_prompt(&self, messages: &[ChatMessage]) -> String {
        flatten_messages_for_cli_with_ctx(&self.engine, messages, None)
    }

    /// Builds the flattened CLI prompt including `ctx.active_study_summary` when available.
    #[must_use]
    pub fn build_cli_prompt_with_context(
        &self,
        messages: &[ChatMessage],
        ctx: &ToolContext,
    ) -> String {
        flatten_messages_for_cli_with_ctx(&self.engine, messages, Some(ctx))
    }

    /// Parses any ```` ```bondsmith_tool ... ``` ```` fenced JSON blocks emitted by a
    /// subscription CLI response, executes each tool through [`ToolEngine`] against `ctx`,
    /// updates `ctx.scene`, and returns `(cleaned_assistant_text, traces, last_mutated_scene)`.
    pub fn execute_cli_tool_blocks(
        &self,
        raw_text: &str,
        ctx: &mut ToolContext,
    ) -> (String, Vec<ToolCallTrace>, Option<SceneGraph>) {
        let outcome = self.execute_cli_tool_blocks_with_results(raw_text, ctx);
        (outcome.text, outcome.traces, outcome.mutated_scene)
    }

    fn execute_cli_tool_blocks_with_results(
        &self,
        raw_text: &str,
        ctx: &mut ToolContext,
    ) -> CliToolBlockOutcome {
        let mut kept_lines: Vec<&str> = Vec::new();
        let mut traces: Vec<ToolCallTrace> = Vec::new();
        let mut outputs: Vec<(String, String, bool)> = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;

        let mut in_tool_block = false;
        let mut block_buf = String::new();

        for line in raw_text.lines() {
            let trimmed = line.trim();
            if !in_tool_block {
                if let Some(rest) = trimmed.strip_prefix("```")
                    && rest.trim().eq_ignore_ascii_case("bondsmith_tool")
                {
                    in_tool_block = true;
                    block_buf.clear();
                    continue;
                }
                kept_lines.push(line);
            } else if trimmed == "```" {
                in_tool_block = false;
                self.dispatch_cli_tool_payload(
                    block_buf.trim(),
                    ctx,
                    &mut traces,
                    &mut outputs,
                    &mut last_scene,
                );
                block_buf.clear();
            } else {
                if !block_buf.is_empty() {
                    block_buf.push('\n');
                }
                block_buf.push_str(line);
            }
        }

        // If the model forgot a closing fence on a trailing tool block, still attempt to parse it.
        if in_tool_block && !block_buf.trim().is_empty() {
            self.dispatch_cli_tool_payload(
                block_buf.trim(),
                ctx,
                &mut traces,
                &mut outputs,
                &mut last_scene,
            );
        }

        // Collapse excessive blank lines left where fenced blocks were removed.
        let mut cleaned = String::new();
        let mut blank_run = 0usize;
        for line in kept_lines {
            if line.trim().is_empty() {
                blank_run += 1;
                if blank_run <= 1 && !cleaned.is_empty() {
                    cleaned.push('\n');
                }
            } else {
                blank_run = 0;
                if !cleaned.is_empty() {
                    cleaned.push('\n');
                }
                cleaned.push_str(line);
            }
        }
        let cleaned = cleaned.trim().to_owned();

        let final_text = if cleaned.is_empty() && !traces.is_empty() {
            let summaries: Vec<String> = traces
                .iter()
                .map(|t| format!("{} ({})", t.name, t.summary))
                .collect();
            format!(
                "Executed {} BondSmith tool(s): {}",
                traces.len(),
                summaries.join("; ")
            )
        } else {
            cleaned
        };

        CliToolBlockOutcome {
            text: final_text,
            traces,
            outputs,
            mutated_scene: last_scene,
        }
    }

    fn dispatch_cli_tool_payload(
        &self,
        payload_str: &str,
        ctx: &mut ToolContext,
        traces: &mut Vec<ToolCallTrace>,
        outputs: &mut Vec<(String, String, bool)>,
        last_scene: &mut Option<SceneGraph>,
    ) {
        if payload_str.is_empty() {
            return;
        }
        let parsed: Value = match serde_json::from_str(payload_str) {
            Ok(v) => v,
            Err(err) => {
                traces.push(ToolCallTrace {
                    name: "bondsmith_tool".to_owned(),
                    arguments: json!({ "raw": payload_str }),
                    summary: format!("invalid bondsmith_tool JSON: {err}"),
                    ok: false,
                });
                return;
            }
        };

        let items: Vec<Value> = match parsed {
            Value::Array(arr) => arr,
            other => vec![other],
        };

        for item in items {
            let Some(name) = item.get("name").and_then(Value::as_str) else {
                traces.push(ToolCallTrace {
                    name: "bondsmith_tool".to_owned(),
                    arguments: item,
                    summary: "bondsmith_tool block missing string `name` field".to_owned(),
                    ok: false,
                });
                continue;
            };
            let args = item
                .get("arguments")
                .or_else(|| item.get("input"))
                .cloned()
                .unwrap_or_else(|| json!({}));
            let (result_json, is_error) =
                self.run_tool_and_record(name, args, ctx, traces, last_scene);
            outputs.push((name.to_owned(), result_json, is_error));
        }
    }

    fn run_cli_multi_turn<F>(
        &self,
        provider: ProviderKind,
        model_label: &str,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
        mut invoke_once: F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(&str) -> Result<String, AiError>,
    {
        let mut convo = messages.to_vec();
        let mut all_traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;
        let mut prev_call_sig: Option<String> = None;

        for round in 1..=max_rounds {
            let prompt = self.build_cli_prompt_with_context(&convo, ctx);
            let raw_text = invoke_once(&prompt)?;

            let outcome = self.execute_cli_tool_blocks_with_results(&raw_text, ctx);
            if outcome.mutated_scene.is_some() {
                last_scene = outcome.mutated_scene;
            }
            let call_sig = round_tool_signature(&outcome.traces);
            all_traces.extend(outcome.traces);

            let has_read_tools = outcome
                .outputs
                .iter()
                .any(|(name, _, _)| is_read_or_analysis_tool(name));

            if !has_read_tools {
                return Ok(ChatResponse {
                    text: outcome.text,
                    provider,
                    model: model_label.to_owned(),
                    rounds: round,
                    tool_calls_made: all_traces,
                    mutated_scene: last_scene,
                });
            }

            if round >= max_rounds || prev_call_sig.as_deref() == Some(call_sig.as_str()) {
                return Ok(ChatResponse {
                    text: append_tool_outputs_to_text(&outcome.text, &outcome.outputs),
                    provider,
                    model: model_label.to_owned(),
                    rounds: round,
                    tool_calls_made: all_traces,
                    mutated_scene: last_scene,
                });
            }

            prev_call_sig = Some(call_sig);
            convo.push(ChatMessage {
                role: ChatRole::Assistant,
                content: raw_text,
            });
            convo.push(ChatMessage {
                role: ChatRole::User,
                content: format_tool_results_followup(&outcome.outputs),
            });
        }

        Err(AiError::MaxToolRoundsExceeded(max_rounds))
    }

    fn chat_claude_cli(
        &self,
        settings: &AiSettings,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let bin_raw = settings.claude_cli_path.as_deref().unwrap_or("claude");
        let bin = find_executable(bin_raw).unwrap_or_else(|| PathBuf::from(bin_raw));
        let path_env = augmented_path_env();

        // Optionally wire `--mcp-config <temp_file>` pointing to `bondsmith-mcp` using a unique
        // `O_CREAT | O_EXCL` `0600` file in BondSmith's private config dir with a RAII Drop guard.
        let temp_mcp_guard = match settings
            .mcp_binary_path
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            Some(mcp_bin) => {
                let cfg_json = json!({
                    "mcpServers": {
                        "bondsmith": {
                            "command": mcp_bin,
                            "args": []
                        }
                    }
                });
                let bytes = serde_json::to_vec(&cfg_json)?;
                TempMcpConfigFile::create_private(&bytes).ok()
            }
            None => None,
        };

        self.run_cli_multi_turn(
            ProviderKind::ClaudeCli,
            "claude-subscription",
            messages,
            ctx,
            max_rounds,
            |prompt| {
                let mut cmd = Command::new(&bin);
                cmd.env("PATH", &path_env).args([
                    "-p",
                    prompt,
                    "--output-format",
                    "json",
                    "--no-session-persistence",
                    "--tools",
                    "",
                ]);
                if let Some(ref guard) = temp_mcp_guard {
                    cmd.arg("--strict-mcp-config")
                        .arg("--mcp-config")
                        .arg(guard.path());
                }
                let output =
                    run_command_with_timeout(cmd, None, CLI_SUBPROCESS_TIMEOUT, "claude_cli")?;
                if !output.status.success() {
                    return Err(AiError::Provider {
                        provider: "claude_cli".to_owned(),
                        message: format_cli_error(&output),
                    });
                }
                let stdout = String::from_utf8_lossy(&output.stdout);
                Ok(serde_json::from_str::<Value>(&stdout)
                    .ok()
                    .and_then(|v| {
                        v.get("result")
                            .or_else(|| v.get("text"))
                            .and_then(Value::as_str)
                            .map(ToOwned::to_owned)
                    })
                    .unwrap_or_else(|| stdout.trim().to_owned()))
            },
        )
    }

    fn chat_codex_cli(
        &self,
        settings: &AiSettings,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let bin_raw = settings.codex_cli_path.as_deref().unwrap_or("codex");
        let bin = find_executable(bin_raw).unwrap_or_else(|| PathBuf::from(bin_raw));
        let path_env = augmented_path_env();

        self.run_cli_multi_turn(
            ProviderKind::CodexCli,
            "codex-subscription",
            messages,
            ctx,
            max_rounds,
            |prompt| {
                let mut cmd = Command::new(&bin);
                cmd.env("PATH", &path_env).args([
                    "exec",
                    "--json",
                    "--skip-git-repo-check",
                    "--ephemeral",
                    "-s",
                    "read-only",
                    "-",
                ]);
                let output = run_command_with_timeout(
                    cmd,
                    Some(prompt.as_bytes()),
                    CLI_SUBPROCESS_TIMEOUT,
                    "codex_cli",
                )?;
                if !output.status.success() {
                    return Err(AiError::Provider {
                        provider: "codex_cli".to_owned(),
                        message: format_cli_error(&output),
                    });
                }
                let stdout = String::from_utf8_lossy(&output.stdout);
                Ok(extract_codex_jsonl_text(&stdout)
                    .unwrap_or_else(|| stdout.trim().to_owned()))
            },
        )
    }

    fn chat_gemini_cli(
        &self,
        settings: &AiSettings,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let bin_raw = settings.gemini_cli_path.as_deref().unwrap_or("gemini");
        let bin = find_executable(bin_raw).unwrap_or_else(|| PathBuf::from(bin_raw));
        let path_env = augmented_path_env();

        self.run_cli_multi_turn(
            ProviderKind::GeminiCli,
            "gemini-subscription",
            messages,
            ctx,
            max_rounds,
            |prompt| {
                let mut cmd = Command::new(&bin);
                cmd.env("PATH", &path_env)
                    .args(["--approval-mode", "plan", "-p", prompt]);
                let output =
                    run_command_with_timeout(cmd, None, CLI_SUBPROCESS_TIMEOUT, "gemini_cli")?;
                if !output.status.success() {
                    return Err(AiError::Provider {
                        provider: "gemini_cli".to_owned(),
                        message: format_cli_error(&output),
                    });
                }
                Ok(String::from_utf8_lossy(&output.stdout).trim().to_owned())
            },
        )
    }

    fn run_tool_and_record(
        &self,
        name: &str,
        args: Value,
        ctx: &mut ToolContext,
        traces: &mut Vec<ToolCallTrace>,
        last_scene: &mut Option<SceneGraph>,
    ) -> (String, bool) {
        match self.engine.execute(name, args.clone(), ctx) {
            Ok(out) => {
                if let Some(sc) = out.mutated_scene {
                    *last_scene = Some(sc);
                }
                traces.push(ToolCallTrace {
                    name: name.to_owned(),
                    arguments: args,
                    summary: out.summary,
                    ok: true,
                });
                (
                    serde_json::to_string(&out.result).unwrap_or_else(|_| "{}".to_owned()),
                    false,
                )
            }
            Err(err) => {
                let msg = err.to_string();
                traces.push(ToolCallTrace {
                    name: name.to_owned(),
                    arguments: args,
                    summary: msg.clone(),
                    ok: false,
                });
                (json!({ "error": msg }).to_string(), true)
            }
        }
    }
}

fn tool_to_anthropic(spec: ToolSpec) -> Value {
    json!({
        "name": spec.name,
        "description": spec.description,
        "input_schema": spec.input_schema,
    })
}

fn tool_to_openai(spec: ToolSpec) -> Value {
    json!({
        "type": "function",
        "function": {
            "name": spec.name,
            "description": spec.description,
            "parameters": spec.input_schema,
        }
    })
}

fn tool_to_gemini(spec: ToolSpec) -> Value {
    json!({
        "name": spec.name,
        "description": spec.description,
        "parametersJsonSchema": spec.input_schema,
    })
}

struct CliToolBlockOutcome {
    text: String,
    traces: Vec<ToolCallTrace>,
    outputs: Vec<(String, String, bool)>,
    mutated_scene: Option<SceneGraph>,
}

/// RAII temporary `--mcp-config` file created exclusively (`O_CREAT | O_EXCL`, `0600`) inside
/// BondSmith's private config dir so concurrent calls never collide or leave stray files.
struct TempMcpConfigFile {
    path: PathBuf,
}

impl TempMcpConfigFile {
    fn create_private(bytes: &[u8]) -> Result<Self, AiError> {
        let dir = default_config_dir();
        fs::create_dir_all(&dir)?;
        let seq = NEXT_MCP_CFG_SEQ.fetch_add(1, Ordering::Relaxed);
        let path = dir.join(format!("claude-mcp-{}-{seq}.json", std::process::id()));

        #[cfg(unix)]
        let mut f = {
            use std::os::unix::fs::OpenOptionsExt as _;
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .mode(0o600)
                .open(&path)?
        };
        #[cfg(not(unix))]
        let mut f = OpenOptions::new().write(true).create_new(true).open(&path)?;

        f.write_all(bytes)?;
        f.sync_all()?;
        Ok(Self { path })
    }

    fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for TempMcpConfigFile {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.path);
    }
}

fn is_read_or_analysis_tool(name: &str) -> bool {
    matches!(
        name,
        "analyze_molecule"
            | "inspect_study"
            | "process_bruker_1d_nmr"
            | "check_nmr_structure_consistency"
            | "draft_experimental_section"
    )
}

fn round_tool_signature(traces: &[ToolCallTrace]) -> String {
    traces
        .iter()
        .map(|t| format!("{}={}", t.name, t.arguments))
        .collect::<Vec<_>>()
        .join("|")
}

fn format_tool_results_followup(outputs: &[(String, String, bool)]) -> String {
    let mut parts = vec![
        "Here are the exact BondSmith tool execution results. Use these exact numbers/values to answer the user clearly without re-emitting the same read tool unless additional data is needed:".to_owned(),
    ];
    for (name, json_str, is_err) in outputs {
        let tag = if *is_err { "Tool Error" } else { "Tool Result" };
        parts.push(format!("[{tag}: {name}]\n{json_str}"));
    }
    parts.join("\n\n")
}

fn append_tool_outputs_to_text(cleaned: &str, outputs: &[(String, String, bool)]) -> String {
    let mut out = cleaned.to_owned();
    for (name, json_str, _) in outputs {
        if !is_read_or_analysis_tool(name) {
            continue;
        }
        if !out.is_empty() {
            out.push_str("\n\n");
        }
        let pretty = serde_json::from_str::<Value>(json_str)
            .ok()
            .and_then(|v| serde_json::to_string_pretty(&v).ok())
            .unwrap_or_else(|| json_str.clone());
        out.push_str(&format!("**{name} result:**\n```json\n{pretty}\n```"));
    }
    out
}

fn format_cli_error(output: &Output) -> String {
    let stderr = String::from_utf8_lossy(&output.stderr).trim().to_owned();
    if !stderr.is_empty() {
        return stderr;
    }
    let stdout = String::from_utf8_lossy(&output.stdout).trim().to_owned();
    if !stdout.is_empty() {
        return stdout;
    }
    format!("process exited with status {}", output.status)
}

/// Runs a CLI subprocess with a strict wall-clock timeout while draining stdout, stderr,
/// and optional stdin on background threads to prevent pipe-buffer deadlocks.
pub(crate) fn run_command_with_timeout(
    mut cmd: Command,
    stdin_bytes: Option<&[u8]>,
    timeout: Duration,
    provider: &str,
) -> Result<Output, AiError> {
    let program = cmd.get_program().to_string_lossy().into_owned();
    cmd.stdin(if stdin_bytes.is_some() {
        Stdio::piped()
    } else {
        Stdio::null()
    })
    .stdout(Stdio::piped())
    .stderr(Stdio::piped());

    let mut child = cmd.spawn().map_err(|e| AiError::Provider {
        provider: provider.to_owned(),
        message: format!("failed to launch `{program}`: {e}"),
    })?;

    let stdout_handle = child.stdout.take().map(|mut pipe| {
        thread::spawn(move || {
            let mut buf = Vec::new();
            let _ = pipe.read_to_end(&mut buf);
            buf
        })
    });
    let stderr_handle = child.stderr.take().map(|mut pipe| {
        thread::spawn(move || {
            let mut buf = Vec::new();
            let _ = pipe.read_to_end(&mut buf);
            buf
        })
    });
    let stdin_handle = match (stdin_bytes, child.stdin.take()) {
        (Some(bytes), Some(mut pipe)) => {
            let owned = bytes.to_vec();
            Some(thread::spawn(move || {
                // Ignore BrokenPipe if child exited early so we still read its error output.
                let _ = pipe.write_all(&owned);
            }))
        }
        _ => None,
    };

    let deadline = Instant::now() + timeout;
    let mut poll_interval = Duration::from_millis(5);
    let status = loop {
        match child.try_wait() {
            Ok(Some(status)) => break status,
            Ok(None) => {
                let now = Instant::now();
                if now >= deadline {
                    let _ = child.kill();
                    let _ = child.wait();
                    let timeout_label = if timeout.subsec_nanos() == 0 {
                        format!("{}s", timeout.as_secs())
                    } else {
                        format!("{}ms", timeout.as_millis())
                    };
                    return Err(AiError::Provider {
                        provider: provider.to_owned(),
                        message: format!("CLI timed out after {timeout_label}"),
                    });
                }
                let remaining = deadline.saturating_duration_since(now);
                thread::sleep(poll_interval.min(remaining));
                poll_interval = (poll_interval * 2).min(Duration::from_millis(50));
            }
            Err(e) => {
                let _ = child.kill();
                let _ = child.wait();
                return Err(AiError::Provider {
                    provider: provider.to_owned(),
                    message: format!("failed waiting for `{program}`: {e}"),
                });
            }
        }
    };

    if let Some(h) = stdin_handle {
        let _ = h.join();
    }
    let stdout = stdout_handle
        .and_then(|h| h.join().ok())
        .unwrap_or_default();
    let stderr = stderr_handle
        .and_then(|h| h.join().ok())
        .unwrap_or_default();

    Ok(Output {
        status,
        stdout,
        stderr,
    })
}

fn format_active_study_context(summary: &Value) -> String {
    let pretty =
        serde_json::to_string_pretty(summary).unwrap_or_else(|_| summary.to_string());
    format!("[Active Study Context]\n{pretty}")
}

/// Drops leading `Assistant` turns and merges consecutive same-role turns so Anthropic and Gemini
/// strict user/assistant alternation rules never fail with HTTP 400 after prior error turns.
fn sanitize_alternating_history(messages: &[ChatMessage]) -> (Vec<String>, Vec<(ChatRole, String)>) {
    let mut system_parts = Vec::new();
    let mut turns: Vec<(ChatRole, String)> = Vec::new();
    for m in messages {
        match m.role {
            ChatRole::System => {
                if !m.content.trim().is_empty() {
                    system_parts.push(m.content.clone());
                }
            }
            ChatRole::User | ChatRole::Assistant => {
                if turns.is_empty() && m.role == ChatRole::Assistant {
                    continue;
                }
                if let Some((last_role, last_text)) = turns.last_mut()
                    && *last_role == m.role
                {
                    if !last_text.is_empty() && !m.content.is_empty() {
                        last_text.push_str("\n\n");
                    }
                    last_text.push_str(&m.content);
                } else {
                    turns.push((m.role, m.content.clone()));
                }
            }
        }
    }
    (system_parts, turns)
}

/// Normalizes an OpenAI-compatible `base_url` using `reqwest::Url::parse`:
/// - Detects loopback hosts (`localhost`, `127.0.0.1`/127.x, `::1`), strictly rejecting spoofs
///   like `localhost.evil.com`.
/// - Strips a pasted trailing `/chat/completions`.
/// - Appends `/v1` when the URL path is empty or `/`.
pub(crate) fn normalize_openai_base_url(raw: &str) -> Result<(String, bool), AiError> {
    let mut url = reqwest::Url::parse(raw.trim()).map_err(|e| {
        AiError::Config(format!("invalid OpenAI-compatible base_url `{raw}`: {e}"))
    })?;
    let is_loopback = is_loopback_url(&url);

    let mut path = url.path().trim_end_matches('/').to_owned();
    if let Some(stripped) = path.strip_suffix("/chat/completions") {
        path = stripped.trim_end_matches('/').to_owned();
    }
    if path.is_empty() || path == "/" {
        url.set_path("/v1");
    } else {
        url.set_path(&path);
    }
    url.set_query(None);
    url.set_fragment(None);

    let normalized = url.as_str().trim_end_matches('/').to_owned();
    Ok((normalized, is_loopback))
}

fn is_loopback_url(url: &reqwest::Url) -> bool {
    let Some(host) = url.host_str() else {
        return false;
    };
    if host.eq_ignore_ascii_case("localhost") {
        return true;
    }
    let bare = host.trim_start_matches('[').trim_end_matches(']');
    bare.parse::<IpAddr>().is_ok_and(|ip| ip.is_loopback())
}

fn percent_encode_path_segment(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for b in input.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b'~') {
            out.push(char::from(b));
        } else {
            use std::fmt::Write as _;
            let _ = write!(out, "%{b:02X}");
        }
    }
    out
}

fn format_cli_tool_instructions(engine: &ToolEngine) -> String {
    let mut out = String::from(
        "[BondSmith Live Tool Protocol]\n\
To directly mutate the active BondSmith canvas or execute exact chemistry/NMR tools, emit one or more fenced blocks in this exact format:\n\
```bondsmith_tool\n\
{\"name\": \"<tool_name>\", \"arguments\": { ... }}\n\
```\n\
BondSmith will execute each block locally and update the canvas automatically. Available tools:\n",
    );
    for spec in engine.tool_specs() {
        let schema = serde_json::to_string(&spec.input_schema).unwrap_or_else(|_| "{}".to_owned());
        out.push_str(&format!(
            "- {}: {} | schema: {}\n",
            spec.name, spec.description, schema
        ));
    }
    out
}

fn flatten_messages_for_cli_with_ctx(
    engine: &ToolEngine,
    messages: &[ChatMessage],
    ctx: Option<&ToolContext>,
) -> String {
    let mut parts = vec![
        format!("[System]\n{SYSTEM_PROMPT}"),
        format_cli_tool_instructions(engine),
    ];
    if let Some(summary) = ctx.and_then(|c| c.active_study_summary.as_ref()) {
        parts.push(format_active_study_context(summary));
    }
    for m in messages {
        let tag = match m.role {
            ChatRole::System => "System",
            ChatRole::User => "User",
            ChatRole::Assistant => "Assistant",
        };
        parts.push(format!("[{tag}]\n{}", m.content));
    }
    parts.join("\n\n")
}

/// Parses Codex `--json` JSONL output, preferring `agent_message` items over `reasoning` / `error`.
pub(crate) fn extract_codex_jsonl_text(stdout: &str) -> Option<String> {
    let mut last_agent_msg: Option<String> = None;
    let mut last_fallback: Option<String> = None;

    for line in stdout.lines() {
        let Ok(v) = serde_json::from_str::<Value>(line.trim()) else {
            continue;
        };

        if let Some(item) = v.get("item") {
            let item_type = item.get("type").and_then(Value::as_str).unwrap_or("");
            if matches!(item_type, "reasoning" | "error") {
                continue;
            }
            if let Some(text) = extract_text_from_value(item) {
                if matches!(item_type, "agent_message" | "assistant_message" | "message") {
                    last_agent_msg = Some(text);
                } else {
                    last_fallback = Some(text);
                }
            }
            continue;
        }

        let top_type = v.get("type").and_then(Value::as_str).unwrap_or("");
        if matches!(top_type, "reasoning" | "error") {
            continue;
        }
        if let Some(text) = v
            .get("text")
            .and_then(Value::as_str)
            .or_else(|| v.get("message").and_then(Value::as_str))
        {
            if matches!(top_type, "agent_message" | "assistant_message" | "message") {
                last_agent_msg = Some(text.to_owned());
            } else {
                last_fallback = Some(text.to_owned());
            }
        }
    }

    last_agent_msg.or(last_fallback)
}

fn extract_text_from_value(item: &Value) -> Option<String> {
    if let Some(t) = item.get("text").and_then(Value::as_str) {
        return Some(t.to_owned());
    }
    if let Some(arr) = item.get("content").and_then(Value::as_array) {
        let joined: Vec<&str> = arr
            .iter()
            .filter_map(|part| part.get("text").and_then(Value::as_str))
            .collect();
        if !joined.is_empty() {
            return Some(joined.join("\n"));
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(unix)]
    #[test]
    fn run_command_with_timeout_kills_hung_child_promptly() {
        let mut cmd = Command::new("/bin/sleep");
        cmd.arg("5");

        let started = Instant::now();
        let err = run_command_with_timeout(cmd, None, Duration::from_millis(200), "test_cli")
            .expect_err("hung child must time out");
        let elapsed = started.elapsed();

        assert!(
            elapsed < Duration::from_secs(1),
            "timeout must kill hung child promptly (< 1s), took {elapsed:?}"
        );
        match err {
            AiError::Provider { provider, message } => {
                assert_eq!(provider, "test_cli");
                assert!(
                    message.contains("CLI timed out after"),
                    "unexpected timeout error message: {message}"
                );
            }
            other => panic!("expected AiError::Provider, got: {other:?}"),
        }
    }

    #[cfg(unix)]
    #[test]
    fn run_command_with_timeout_drains_stdin_and_stdout_without_deadlock() {
        let payload = "bondsmith-cli-line\n".repeat(4096);
        let cmd = Command::new("/bin/cat");
        let output = run_command_with_timeout(
            cmd,
            Some(payload.as_bytes()),
            Duration::from_secs(5),
            "test_cli",
        )
        .expect("cat should finish cleanly");
        assert!(output.status.success());
        assert_eq!(output.stdout.len(), payload.len());
    }
}
