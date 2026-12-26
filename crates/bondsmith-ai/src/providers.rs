//! BYO AI provider detection, local subscription CLI bridges (`claude`, `codex`, `gemini`),
//! and direct HTTPS/local multi-turn tool-calling clients (Anthropic, OpenAI-compatible,
//! Google Gemini, Ollama).
//!
//! Zero BondSmith cloud proxy — all traffic flows directly from the user's machine to their
//! chosen local CLI, local Ollama/LM Studio server, or personal API endpoint.

use std::collections::BTreeMap;
#[cfg(not(target_os = "ios"))]
use std::collections::BTreeSet;
#[cfg(not(target_os = "ios"))]
use std::ffi::OsString;
#[cfg(not(target_os = "ios"))]
use std::fs::{self, OpenOptions};
use std::io::{BufRead, BufReader, Read as _};
#[cfg(not(target_os = "ios"))]
use std::io::Write as _;
#[cfg(not(target_os = "ios"))]
use std::path::Path;
use std::path::PathBuf;
#[cfg(not(target_os = "ios"))]
use std::process::{Command, Output, Stdio};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
#[cfg(not(target_os = "ios"))]
use std::sync::atomic::AtomicU64;
#[cfg(not(target_os = "ios"))]
use std::sync::mpsc;
#[cfg(not(target_os = "ios"))]
use std::thread;
use std::time::{Duration, Instant};

use chem_model::SceneGraph;
use reqwest::redirect::Policy;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::async_stream::{
    MAX_TOTAL_STREAM_BYTES, is_loopback_url, validate_http_endpoint_url,
};
#[cfg(not(target_os = "ios"))]
use crate::config::default_config_dir;
use crate::config::{
    AiSettings, ProviderKind, is_cli_default_model_sentinel, non_empty_env, url_host_is,
    validate_model_name,
};
use crate::error::AiError;
use crate::tools::{ToolContext, ToolEngine, ToolSpec, format_structure_warnings_summary};

#[cfg(not(target_os = "ios"))]
static NEXT_MCP_CFG_SEQ: AtomicU64 = AtomicU64::new(0);

/// Hard execution deadline enforced on local subscription CLI subprocesses (`claude`, `codex`, `gemini`).
pub const CLI_SUBPROCESS_TIMEOUT: Duration = Duration::from_secs(120);

/// Chemistry/NMR assistant system prompt shared across all direct API providers.
pub const SYSTEM_PROMPT: &str = "You are BondSmith AI, a local-first chemistry and NMR spectroscopy assistant. \
Always call the provided BondSmith tools for molecular masses, formulas, InChIKeys, 2D structure layout, \
offline name/CAS resolution (`resolve_name_or_cas`), scientific structure validation (`validate_structure`), \
medicinal chemistry descriptors and ESI isotope simulation (`compute_medchem_descriptors`), reaction \
stoichiometry (`calculate_stoichiometry`), offline reagent/catalyst lookup (`lookup_reagent`), \
reaction scheme construction, Bruker 1D NMR processing, empirical 1H/13C NMR shift prediction \
(`predict_nmr_shifts`), optimal NMR multiplet auto-assignment (`auto_assign_nmr`), and Experimental Section \
HRMS calculations — NEVER fabricate masses, InChIKeys, or NMR peaks. Use `validate_structure` (or inspect \
active live canvas validation warnings when provided) to give crisp, chemist-grade explanations of valence \
and formal-charge violations, stereochemistry and wedge/hash orientation, tautomerism, aromaticity/kekulization, \
and 2D drawing geometry issues — and repair structures directly on canvas via `build_reaction_scheme` or \
`style_and_annotate_scene` when asked. When discussing NMR chemical shifts against a structure, clearly state \
that empirical shift predictions and shift-window checks are heuristic/increment-based, not DFT quantum-chemical \
shift predictions. When the user supplies a whiteboard photo or literature figure screenshot, transcribe every \
chemical structure to verified SMILES, look up reagents/catalysts with `lookup_reagent`, and emit an editable \
BondSmith SceneGraph via `build_reaction_scheme` or `add_molecule_to_canvas`.";

/// Additional vision guidance appended automatically when a request contains image attachments.
pub const VISION_SCENE_GUIDANCE: &str = "[Vision-to-SceneGraph Workflow]\n\
The user attached one or more image(s) (e.g. whiteboard sketch, paper reaction scheme, or spectrum screenshot). \
To turn chemical figures into editable BondSmith SceneGraph JSON:\n\
1. Identify each drawn molecule and convert it to a valid SMILES string (verify with `analyze_molecule` if uncertain).\n\
2. Look up catalysts, ligands, bases, and solvents with `lookup_reagent` to obtain canonical journal condition markup.\n\
3. Call `build_reaction_scheme` (for multi-step/arrow schemes) or `add_molecule_to_canvas` (for single structures) so the \
user receives a fully editable, auto-laid-out BondSmith SceneGraph.\n\
4. Preserve stereochemistry wedges/hashes, charges, arrow types (straight, equilibrium, retrosynthetic, resonance), and labels.";

/// Maximum allowed decoded payload size for a single vision image attachment (8 MiB).
pub const MAX_IMAGE_ATTACHMENT_BYTES: usize = 8 * 1024 * 1024;

/// Maximum raw (including whitespace) base64 string size accepted before scanning (~11.2 MiB).
pub const MAX_RAW_BASE64_BYTES: usize = (MAX_IMAGE_ATTACHMENT_BYTES * 4 / 3) + 64 * 1024;

/// Exact maximum non-whitespace base64 length for an 8 MiB decoded image (`ceil(8 MiB * 4 / 3)`).
const MAX_CLEANED_BASE64_BYTES: usize = 11_184_812;

/// Maximum number of vision image attachments allowed in a single chat request.
pub const MAX_IMAGES_PER_REQUEST: usize = 8;

/// Maximum combined decoded bytes across all vision image attachments in one request (24 MiB).
pub const MAX_TOTAL_IMAGE_DECODED_BYTES: usize = 24 * 1024 * 1024;

/// Maximum SSE / streaming CLI / NDJSON line size (4 MiB).
pub(crate) const MAX_SSE_LINE_BYTES: usize = 4 * 1024 * 1024;

/// Maximum HTTP error response body retained in diagnostics (4 KiB).
const MAX_HTTP_ERROR_BODY_BYTES: usize = 4 * 1024;

/// Strictly allowlisted MIME types for vision image attachments.
pub const ALLOWED_IMAGE_MIME_TYPES: &[&str] = &["image/png", "image/jpeg", "image/webp"];

/// Validated base64-encoded image attachment for multimodal vision requests.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct ImageAttachment {
    pub mime_type: String,
    pub base64_data: String,
}

impl ImageAttachment {
    /// Validates `mime_type` against [`ALLOWED_IMAGE_MIME_TYPES`] and verifies that
    /// `base64_data` is well-formed base64 whose raw length does not exceed
    /// [`MAX_RAW_BASE64_BYTES`] and whose decoded size does not exceed
    /// [`MAX_IMAGE_ATTACHMENT_BYTES`] (8 MiB). Returns `(normalized_mime, cleaned_b64, decoded_len)`.
    pub fn validate(&self) -> Result<(String, String, usize), AiError> {
        let mime = self.mime_type.trim().to_ascii_lowercase();
        if !ALLOWED_IMAGE_MIME_TYPES.contains(&mime.as_str()) {
            return Err(AiError::InvalidArgs {
                tool: "image_attachment".to_owned(),
                message: format!(
                    "unsupported image mime_type `{}` (allowed: {})",
                    self.mime_type,
                    ALLOWED_IMAGE_MIME_TYPES.join(", ")
                ),
            });
        }

        // Reject excessively padded or oversized raw inputs BEFORE allocating `cleaned`.
        if self.base64_data.len() > MAX_RAW_BASE64_BYTES {
            return Err(AiError::InvalidArgs {
                tool: "image_attachment".to_owned(),
                message: format!(
                    "image attachment raw base64 size ({} bytes) exceeds maximum raw size ({MAX_RAW_BASE64_BYTES} bytes)",
                    self.base64_data.len()
                ),
            });
        }

        let mut non_ws: usize = 0;
        for &b in self.base64_data.as_bytes() {
            if !b.is_ascii_whitespace() {
                non_ws += 1;
                if non_ws > MAX_CLEANED_BASE64_BYTES {
                    return Err(AiError::InvalidArgs {
                        tool: "image_attachment".to_owned(),
                        message: format!(
                            "image attachment base64 payload exceeds 8 MiB decoded limit ({MAX_IMAGE_ATTACHMENT_BYTES} bytes)"
                        ),
                    });
                }
            }
        }
        if non_ws == 0 {
            return Err(AiError::InvalidArgs {
                tool: "image_attachment".to_owned(),
                message: "image attachment `base64_data` is empty".to_owned(),
            });
        }
        if !non_ws.is_multiple_of(4) {
            return Err(AiError::InvalidArgs {
                tool: "image_attachment".to_owned(),
                message: "image attachment `base64_data` has invalid base64 length".to_owned(),
            });
        }

        let mut cleaned = Vec::with_capacity(non_ws);
        for &b in self.base64_data.as_bytes() {
            if !b.is_ascii_whitespace() {
                cleaned.push(b);
            }
        }
        let padding = if cleaned.ends_with(b"==") {
            2
        } else if cleaned.ends_with(b"=") {
            1
        } else {
            0
        };
        let payload_len = cleaned.len() - padding;
        if !cleaned[..payload_len]
            .iter()
            .all(|&b| b.is_ascii_alphanumeric() || b == b'+' || b == b'/')
        {
            return Err(AiError::InvalidArgs {
                tool: "image_attachment".to_owned(),
                message: "image attachment `base64_data` contains invalid base64 characters"
                    .to_owned(),
            });
        }
        let decoded_len = (cleaned.len() / 4) * 3 - padding;
        if decoded_len == 0 {
            return Err(AiError::InvalidArgs {
                tool: "image_attachment".to_owned(),
                message: "image attachment decodes to 0 bytes".to_owned(),
            });
        }
        if decoded_len > MAX_IMAGE_ATTACHMENT_BYTES {
            return Err(AiError::InvalidArgs {
                tool: "image_attachment".to_owned(),
                message: format!(
                    "image attachment decoded size ({decoded_len} bytes) exceeds 8 MiB limit ({MAX_IMAGE_ATTACHMENT_BYTES} bytes)"
                ),
            });
        }
        let cleaned = String::from_utf8(cleaned).map_err(|_| AiError::InvalidArgs {
            tool: "image_attachment".to_owned(),
            message: "image attachment `base64_data` contains invalid UTF-8".to_owned(),
        })?;
        Ok((mime, cleaned, decoded_len))
    }
}

/// Authentication / readiness state for a detected provider or subscription CLI.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProviderAuthStatus {
    /// Subscription CLI is installed and actively authenticated (zero-click ready).
    SignedIn,
    /// Subscription CLI is installed on PATH, but the user has not signed in yet.
    SignedOut,
    /// Subscription CLI binary was not found on PATH.
    #[default]
    NotInstalled,
    /// Direct HTTPS API provider has an API key saved or in the environment.
    ApiKeyConfigured,
    /// Direct HTTPS API provider has no API key configured yet.
    ApiKeyMissing,
    /// Local inference server (Ollama / LM Studio) is reachable and serving models.
    LocalRunning,
    /// Local inference server is not reachable or has 0 pulled models.
    LocalStopped,
    /// Subscription CLIs are unavailable on iOS mobile hosts.
    DesktopOnly,
}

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
    #[serde(default)]
    pub auth_status: ProviderAuthStatus,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub account_hint: Option<String>,
    #[serde(default)]
    pub cli_login_supported: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub install_hint: Option<String>,
}

/// Outcome of launching an official subscription CLI's browser sign-in flow.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CliLoginLaunchResult {
    pub provider: ProviderKind,
    pub launched: bool,
    pub already_signed_in: bool,
    pub auth_status: ProviderAuthStatus,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub account_hint: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub verification_url: Option<String>,
    pub command_hint: String,
    pub message: String,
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

/// Multimodal conversation turn with optional validated [`ImageAttachment`]s.
///
/// Kept as a companion type alongside [`ChatMessage`] so existing two-field `ChatMessage { role, content }`
/// struct literals remain 100% source-compatible across workspace crates while supporting full per-turn
/// vision attachments in [`AiClient::chat_multimodal`] and [`AiClient::chat_stream_multimodal`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct MultimodalChatMessage {
    pub role: ChatRole,
    pub content: String,
    #[serde(default)]
    pub images: Vec<ImageAttachment>,
}

impl MultimodalChatMessage {
    #[must_use]
    pub fn new(role: ChatRole, content: impl Into<String>) -> Self {
        Self {
            role,
            content: content.into(),
            images: Vec::new(),
        }
    }

    #[must_use]
    pub fn with_images(
        role: ChatRole,
        content: impl Into<String>,
        images: Vec<ImageAttachment>,
    ) -> Self {
        Self {
            role,
            content: content.into(),
            images,
        }
    }
}

impl From<ChatMessage> for MultimodalChatMessage {
    fn from(m: ChatMessage) -> Self {
        Self {
            role: m.role,
            content: m.content,
            images: Vec::new(),
        }
    }
}

impl From<&ChatMessage> for MultimodalChatMessage {
    fn from(m: &ChatMessage) -> Self {
        Self {
            role: m.role,
            content: m.content.clone(),
            images: Vec::new(),
        }
    }
}

/// Incremental event emitted during [`AiClient::chat_stream`] / [`chat_stream`].
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[allow(clippy::large_enum_variant)]
pub enum StreamEvent {
    Delta { text: String },
    ThinkingDelta { text: String },
    Status { phase: String },
    ToolStart { name: String },
    ToolFinish { name: String, summary: String },
    Done { response: ChatResponse },
    Error { message: String },
}

/// Metadata for a model discovered from a local server, direct API, or curated catalog.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ModelInfo {
    pub id: String,
    pub label: String,
    pub supports_vision: bool,
    pub local: bool,
}

/// Structured outcome of [`test_connection`] / [`AiClient::test_connection`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ConnectionTestResult {
    pub ok: bool,
    pub latency_ms: u64,
    pub summary: String,
    pub detected_version: Option<String>,
    pub models: Vec<ModelInfo>,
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

/// Probes installed subscription CLIs (`claude`, `codex`, `gemini`) including real local
/// auth state (`SignedIn` vs `SignedOut` vs `NotInstalled`), running local inference
/// servers (`Ollama` on `11434`, `LM Studio` on `1234` with strict 400ms timeout), and configured
/// environment API keys (`ANTHROPIC_API_KEY`, `OPENAI_API_KEY`, `GEMINI_API_KEY`, `OPENROUTER_API_KEY`).
#[must_use]
pub fn detect_available_providers(settings: Option<&AiSettings>) -> Vec<DetectedProvider> {
    let default_settings = AiSettings::default();
    let cfg = settings.unwrap_or(&default_settings);
    let mut out = Vec::with_capacity(7);

    // 1. Subscription CLIs (desktop-only) — probed concurrently so total wall-clock stays < 1.5s.
    #[cfg(not(target_os = "ios"))]
    let cli_results: Vec<DetectedProvider> = {
        let path_env = augmented_path_env();
        let specs = [
            (
                ProviderKind::ClaudeCli,
                "claude",
                cfg.claude_cli_path.as_deref(),
                "Claude Pro/Max/Teams subscription",
                "curl -fsSL https://claude.ai/install.sh | bash",
            ),
            (
                ProviderKind::CodexCli,
                "codex",
                cfg.codex_cli_path.as_deref(),
                "ChatGPT Plus/Pro/Teams subscription",
                "npm install -g @openai/codex",
            ),
            (
                ProviderKind::GeminiCli,
                "gemini",
                cfg.gemini_cli_path.as_deref(),
                "Google AI Pro/Ultra subscription",
                "npm install -g @google/gemini-cli",
            ),
        ];

        thread::scope(|scope| {
            let handles: Vec<_> = specs
                .iter()
                .map(|&(kind, bin_default, override_path, desc, install_cmd)| {
                    let path_env_ref = &path_env;
                    scope.spawn(move || {
                        let found = find_executable(override_path.unwrap_or(bin_default));
                        match found {
                            Some(bin_path) => {
                                let (auth_status, account_hint) =
                                    probe_cli_auth_status(kind, &bin_path, path_env_ref);
                                let detail = match (&auth_status, &account_hint) {
                                    (ProviderAuthStatus::SignedIn, Some(hint)) => {
                                        format!("Connected via {hint} ({})", bin_path.display())
                                    }
                                    (ProviderAuthStatus::SignedIn, None) => {
                                        format!("Connected · {desc} ({})", bin_path.display())
                                    }
                                    (ProviderAuthStatus::SignedOut, _) => {
                                        format!(
                                            "Installed ({}) — click Sign in to link your {desc}",
                                            bin_path.display()
                                        )
                                    }
                                    _ => format!("{desc} ({})", bin_path.display()),
                                };
                                DetectedProvider {
                                    kind,
                                    name: kind.display_name().to_owned(),
                                    available: true,
                                    mode: "subscription_cli".to_owned(),
                                    detail,
                                    models: Vec::new(),
                                    auth_status,
                                    account_hint,
                                    cli_login_supported: true,
                                    install_hint: Some(install_cmd.to_owned()),
                                }
                            }
                            None => DetectedProvider {
                                kind,
                                name: kind.display_name().to_owned(),
                                available: false,
                                mode: "subscription_cli".to_owned(),
                                detail: format!("`{bin_default}` not found on PATH"),
                                models: Vec::new(),
                                auth_status: ProviderAuthStatus::NotInstalled,
                                account_hint: None,
                                cli_login_supported: true,
                                install_hint: Some(install_cmd.to_owned()),
                            },
                        }
                    })
                })
                .collect();

            handles
                .into_iter()
                .filter_map(|h| h.join().ok())
                .collect()
        })
    };

    #[cfg(target_os = "ios")]
    let cli_results: Vec<DetectedProvider> = [
        ProviderKind::ClaudeCli,
        ProviderKind::CodexCli,
        ProviderKind::GeminiCli,
    ]
    .into_iter()
    .map(|kind| DetectedProvider {
        kind,
        name: kind.display_name().to_owned(),
        available: false,
        mode: "subscription_cli".to_owned(),
        detail: "Subscription CLI providers are desktop-only (unavailable on iOS); use a direct API key or LAN Ollama provider".to_owned(),
        models: Vec::new(),
        auth_status: ProviderAuthStatus::DesktopOnly,
        account_hint: None,
        cli_login_supported: false,
        install_hint: None,
    })
    .collect();

    out.extend(cli_results);

    // 2. Local offline servers (strict 400 ms probe timeout)
    match resolve_ollama_base_url(cfg) {
        Ok(ollama_url) => {
            let ollama_models = probe_ollama_models(&ollama_url, Duration::from_millis(400));
            let ollama_avail = ollama_models.as_ref().is_some_and(|m| !m.is_empty());
            let model_count = ollama_models.as_ref().map_or(0, Vec::len);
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
                auth_status: if ollama_avail {
                    ProviderAuthStatus::LocalRunning
                } else {
                    ProviderAuthStatus::LocalStopped
                },
                account_hint: if ollama_avail {
                    Some(format!("Local · {model_count} model(s)"))
                } else {
                    None
                },
                cli_login_supported: false,
                install_hint: Some("https://ollama.com/download".to_owned()),
            });
        }
        Err(err) => {
            out.push(DetectedProvider {
                kind: ProviderKind::OllamaLocal,
                name: ProviderKind::OllamaLocal.display_name().to_owned(),
                available: false,
                mode: "local_server".to_owned(),
                detail: err.to_string(),
                models: Vec::new(),
                auth_status: ProviderAuthStatus::LocalStopped,
                account_hint: None,
                cli_login_supported: false,
                install_hint: Some("https://ollama.com/download".to_owned()),
            });
        }
    }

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
        auth_status: if has_anthropic {
            ProviderAuthStatus::ApiKeyConfigured
        } else {
            ProviderAuthStatus::ApiKeyMissing
        },
        account_hint: if has_anthropic {
            Some("Anthropic API key".to_owned())
        } else {
            None
        },
        cli_login_supported: false,
        install_hint: None,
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
        models: lm_studio_models.clone().unwrap_or_else(|| vec![cfg.openai_model.clone()]),
        auth_status: if has_openai {
            ProviderAuthStatus::ApiKeyConfigured
        } else if lm_studio_models.is_some() {
            ProviderAuthStatus::LocalRunning
        } else {
            ProviderAuthStatus::ApiKeyMissing
        },
        account_hint: if has_openai {
            Some("API key".to_owned())
        } else if lm_studio_models.is_some() {
            Some("LM Studio local".to_owned())
        } else {
            None
        },
        cli_login_supported: false,
        install_hint: None,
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
        auth_status: if has_gemini {
            ProviderAuthStatus::ApiKeyConfigured
        } else {
            ProviderAuthStatus::ApiKeyMissing
        },
        account_hint: if has_gemini {
            Some("Gemini API key".to_owned())
        } else {
            None
        },
        cli_login_supported: false,
        install_hint: None,
    });

    out
}

/// Strictly-allowlisted official browser login launcher for local subscription CLIs
/// (`claude auth login --claudeai`, `codex login`, or `gemini` interactive sign-in).
///
/// Never reads or intercepts provider OAuth tokens; simply triggers the user's own
/// installed official CLI so their system browser handles sign-in cleanly.
pub fn launch_cli_login(
    kind: ProviderKind,
    settings: &AiSettings,
) -> Result<CliLoginLaunchResult, AiError> {
    if crate::tools::is_strict_offline(None) {
        return Err(AiError::Config(
            "Strict Offline / Air-Gapped mode is enabled (BONDSMITH_ZERO_EGRESS=1); browser OAuth login is disabled.".to_owned(),
        ));
    }
    #[cfg(target_os = "ios")]
    {
        let _ = settings;
        return Err(cli_desktop_only_error(kind.display_name()));
    }
    #[cfg(not(target_os = "ios"))]
    {
        let (bin_default, override_path, command_hint, install_hint) = match kind {
            ProviderKind::ClaudeCli => (
                "claude",
                settings.claude_cli_path.as_deref(),
                "claude auth login --claudeai",
                "curl -fsSL https://claude.ai/install.sh | bash",
            ),
            ProviderKind::CodexCli => (
                "codex",
                settings.codex_cli_path.as_deref(),
                "codex login",
                "npm install -g @openai/codex",
            ),
            ProviderKind::GeminiCli => (
                "gemini",
                settings.gemini_cli_path.as_deref(),
                "gemini",
                "npm install -g @google/gemini-cli",
            ),
            _ => {
                return Err(AiError::Config(format!(
                    "{} does not use a subscription CLI login flow.",
                    kind.display_name()
                )));
            }
        };

        let Some(bin_path) = find_executable(override_path.unwrap_or(bin_default)) else {
            return Ok(CliLoginLaunchResult {
                provider: kind,
                launched: false,
                already_signed_in: false,
                auth_status: ProviderAuthStatus::NotInstalled,
                account_hint: None,
                verification_url: None,
                command_hint: install_hint.to_owned(),
                message: format!(
                    "`{bin_default}` is not installed yet. Install it with `{install_hint}`, then click Sign in."
                ),
            });
        };

        let path_env = augmented_path_env();
        let (status_now, hint_now) = probe_cli_auth_status(kind, &bin_path, &path_env);
        if status_now == ProviderAuthStatus::SignedIn {
            return Ok(CliLoginLaunchResult {
                provider: kind,
                launched: false,
                already_signed_in: true,
                auth_status: ProviderAuthStatus::SignedIn,
                account_hint: hint_now.clone(),
                verification_url: None,
                command_hint: command_hint.to_owned(),
                message: format!(
                    "Already signed in to {}{}.",
                    kind.display_name(),
                    hint_now
                        .as_deref()
                        .map(|h| format!(" ({h})"))
                        .unwrap_or_default()
                ),
            });
        }

        let work_dir = ensure_cli_working_dir()?;
        match kind {
            ProviderKind::ClaudeCli | ProviderKind::CodexCli => {
                let mut cmd = Command::new(&bin_path);
                cmd.current_dir(&work_dir)
                    .env("PATH", &path_env)
                    .stdin(Stdio::null())
                    .stdout(Stdio::piped())
                    .stderr(Stdio::piped());
                if kind == ProviderKind::ClaudeCli {
                    cmd.args(["auth", "login", "--claudeai"]);
                } else {
                    cmd.arg("login");
                }
                let mut child = cmd.spawn().map_err(|e| AiError::Provider {
                    provider: kind.display_name().to_owned(),
                    message: format!("Failed to start `{command_hint}`: {e}"),
                })?;

                let verification_url = capture_login_url_briefly(&mut child);
                // Reap the child cleanly on a detached watcher thread so it never becomes a zombie.
                let _ = thread::Builder::new()
                    .name("bondsmith-cli-login-reap".to_owned())
                    .spawn(move || {
                        let _ = child.wait();
                    });

                Ok(CliLoginLaunchResult {
                    provider: kind,
                    launched: true,
                    already_signed_in: false,
                    auth_status: ProviderAuthStatus::SignedOut,
                    account_hint: None,
                    verification_url: verification_url.clone(),
                    command_hint: command_hint.to_owned(),
                    message: if verification_url.is_some() {
                        format!(
                            "Browser sign-in started for {}. Complete login in your browser — BondSmith will detect it automatically.",
                            kind.display_name()
                        )
                    } else {
                        format!(
                            "Opened official {} browser sign-in (`{command_hint}`). Complete login in your browser — BondSmith will turn green automatically.",
                            kind.display_name()
                        )
                    },
                })
            }
            ProviderKind::GeminiCli => {
                // Gemini CLI's OAuth flow runs interactively in a TTY. On macOS open Terminal
                // cleanly with zero untrusted interpolation (static `"gemini"` command only).
                #[cfg(target_os = "macos")]
                let launched = Command::new("osascript")
                    .args([
                        "-e",
                        "tell application \"Terminal\" to do script \"gemini\"",
                        "-e",
                        "tell application \"Terminal\" to activate",
                    ])
                    .stdin(Stdio::null())
                    .stdout(Stdio::null())
                    .stderr(Stdio::null())
                    .spawn()
                    .is_ok();
                #[cfg(not(target_os = "macos"))]
                let launched = false;

                Ok(CliLoginLaunchResult {
                    provider: kind,
                    launched,
                    already_signed_in: false,
                    auth_status: ProviderAuthStatus::SignedOut,
                    account_hint: None,
                    verification_url: None,
                    command_hint: command_hint.to_owned(),
                    message: if launched {
                        "Opened Terminal running `gemini` to complete Google sign-in. BondSmith will detect your account automatically once finished.".to_owned()
                    } else {
                        "Run `gemini` once in your terminal to complete Google sign-in, then click Refresh.".to_owned()
                    },
                })
            }
            _ => unreachable!(),
        }
    }
}

#[cfg(not(target_os = "ios"))]
fn capture_login_url_briefly(child: &mut std::process::Child) -> Option<String> {
    let (tx, rx) = mpsc::channel::<String>();
    if let Some(stdout) = child.stdout.take() {
        let tx_out = tx.clone();
        let _ = thread::spawn(move || {
            let reader = BufReader::new(stdout);
            for line in reader.lines().map_while(Result::ok) {
                if let Some(url) = extract_https_url(&line) {
                    let _ = tx_out.send(url);
                }
            }
        });
    }
    if let Some(stderr) = child.stderr.take() {
        let _ = thread::spawn(move || {
            let reader = BufReader::new(stderr);
            for line in reader.lines().map_while(Result::ok) {
                if let Some(url) = extract_https_url(&line) {
                    let _ = tx.send(url);
                }
            }
        });
    }
    rx.recv_timeout(Duration::from_millis(1200)).ok()
}

#[cfg(not(target_os = "ios"))]
pub(crate) fn extract_https_url(line: &str) -> Option<String> {
    let start = line.find("https://")?;
    let rest = &line[start..];
    let end = rest
        .find(|c: char| c.is_whitespace() || matches!(c, '"' | '\'' | '<' | '>' | ')' | ']'))
        .unwrap_or(rest.len());
    let candidate = rest[..end].trim_end_matches(['.', ',', ';']);
    if candidate.len() > "https://a.b".len() {
        Some(candidate.to_owned())
    } else {
        None
    }
}

#[cfg(not(target_os = "ios"))]
fn probe_cli_auth_status(
    kind: ProviderKind,
    bin_path: &Path,
    path_env: &OsString,
) -> (ProviderAuthStatus, Option<String>) {
    match kind {
        ProviderKind::ClaudeCli => {
            let mut cmd = Command::new(bin_path);
            cmd.env("PATH", path_env).args(["auth", "status"]);
            match run_command_with_timeout(cmd, None, Duration::from_millis(1200), "claude_auth") {
                Ok(out) => {
                    let stdout = String::from_utf8_lossy(&out.stdout);
                    let stderr = String::from_utf8_lossy(&out.stderr);
                    parse_claude_auth_status(out.status.success(), &stdout, &stderr)
                }
                Err(_) => (ProviderAuthStatus::SignedOut, None),
            }
        }
        ProviderKind::CodexCli => {
            let mut cmd = Command::new(bin_path);
            cmd.env("PATH", path_env).args(["login", "status"]);
            match run_command_with_timeout(cmd, None, Duration::from_millis(1200), "codex_auth") {
                Ok(out) => {
                    let stdout = String::from_utf8_lossy(&out.stdout);
                    let stderr = String::from_utf8_lossy(&out.stderr);
                    parse_codex_login_status(out.status.success(), &stdout, &stderr)
                }
                Err(_) => (ProviderAuthStatus::SignedOut, None),
            }
        }
        ProviderKind::GeminiCli => probe_gemini_cli_auth_local(),
        _ => (ProviderAuthStatus::NotInstalled, None),
    }
}

#[cfg(not(target_os = "ios"))]
pub(crate) fn parse_claude_auth_status(
    success: bool,
    stdout: &str,
    stderr: &str,
) -> (ProviderAuthStatus, Option<String>) {
    if let Ok(v) = serde_json::from_str::<Value>(stdout.trim())
        && let Some(logged_in) = v.get("loggedIn").and_then(Value::as_bool)
    {
        if logged_in {
            let hint = v
                .get("authMethod")
                .and_then(Value::as_str)
                .filter(|s| !s.trim().is_empty())
                .map(|s| s.trim().to_owned())
                .unwrap_or_else(|| "Claude subscription".to_owned());
            return (ProviderAuthStatus::SignedIn, Some(hint));
        }
        return (ProviderAuthStatus::SignedOut, None);
    }
    let combined = format!("{stdout}\n{stderr}").to_ascii_lowercase();
    if success && combined.contains("logged in") && !combined.contains("not logged in") {
        (
            ProviderAuthStatus::SignedIn,
            Some("Claude subscription".to_owned()),
        )
    } else {
        (ProviderAuthStatus::SignedOut, None)
    }
}

#[cfg(not(target_os = "ios"))]
pub(crate) fn parse_codex_login_status(
    success: bool,
    stdout: &str,
    stderr: &str,
) -> (ProviderAuthStatus, Option<String>) {
    let combined = format!("{stdout}\n{stderr}");
    let lower = combined.to_ascii_lowercase();
    if lower.contains("not logged in") || lower.contains("logged out") {
        return (ProviderAuthStatus::SignedOut, None);
    }
    if success && lower.contains("logged in") {
        let hint = if lower.contains("chatgpt") {
            "ChatGPT subscription"
        } else if lower.contains("api key") {
            "OpenAI API key"
        } else {
            "Codex account"
        };
        return (ProviderAuthStatus::SignedIn, Some(hint.to_owned()));
    }
    (ProviderAuthStatus::SignedOut, None)
}

#[cfg(not(target_os = "ios"))]
fn probe_gemini_cli_auth_local() -> (ProviderAuthStatus, Option<String>) {
    if non_empty_env("GEMINI_API_KEY").is_some() || non_empty_env("GOOGLE_API_KEY").is_some() {
        return (
            ProviderAuthStatus::SignedIn,
            Some("Google API key".to_owned()),
        );
    }
    if let Some(home) = std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .map(PathBuf::from)
    {
        let gemini_dir = home.join(".gemini");
        let oauth_path = gemini_dir.join("oauth_creds.json");
        if fs::metadata(&oauth_path).is_ok_and(|m| m.is_file() && m.len() > 2) {
            return (
                ProviderAuthStatus::SignedIn,
                Some("Google account".to_owned()),
            );
        }
        let accounts_path = gemini_dir.join("google_accounts.json");
        if let Ok(raw) = fs::read_to_string(&accounts_path)
            && let Ok(v) = serde_json::from_str::<Value>(&raw)
            && v.get("active")
                .and_then(Value::as_str)
                .is_some_and(|s| !s.trim().is_empty())
        {
            return (
                ProviderAuthStatus::SignedIn,
                Some("Google account".to_owned()),
            );
        }
    }
    (ProviderAuthStatus::SignedOut, None)
}

/// Returns `PATH` directories augmented with standard macOS/Linux/user CLI locations
/// so Finder-launched `.app` bundles (which inherit minimal `/usr/bin:/bin:/usr/sbin:/sbin`)
/// still discover Homebrew, Volta, Bun, Cargo, npm-global, `~/.local/bin`, and newest NVM Node.
#[must_use]
pub fn augmented_path_dirs() -> Vec<PathBuf> {
    #[cfg(target_os = "ios")]
    {
        Vec::new()
    }
    #[cfg(not(target_os = "ios"))]
    {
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
}

#[cfg(not(target_os = "ios"))]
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

#[cfg(not(target_os = "ios"))]
fn augmented_path_env() -> OsString {
    let dirs = augmented_path_dirs();
    std::env::join_paths(&dirs)
        .unwrap_or_else(|_| std::env::var_os("PATH").unwrap_or_default())
}

#[cfg(not(target_os = "ios"))]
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

#[cfg(not(target_os = "ios"))]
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
/// execute permissions (`mode & 0o111 != 0`). Always returns `None` on iOS.
#[must_use]
pub fn find_executable(name_or_path: &str) -> Option<PathBuf> {
    #[cfg(target_os = "ios")]
    {
        let _ = name_or_path;
        None
    }
    #[cfg(not(target_os = "ios"))]
    {
        find_executable_in_dirs(name_or_path, &augmented_path_dirs())
    }
}

fn build_blocking_http_client(
    timeout: Duration,
    no_proxy: bool,
) -> Result<reqwest::blocking::Client, AiError> {
    let mut builder = reqwest::blocking::Client::builder()
        .timeout(timeout)
        .redirect(Policy::none())
        .dns_resolver(Arc::new(crate::async_stream::SsrfSafeDnsResolver::new(
            no_proxy,
        )));
    if no_proxy {
        builder = builder.no_proxy();
    }
    builder
        .build()
        .map_err(|e| AiError::Http(format!("failed to build HTTP client: {e}")))
}

fn read_bounded_json(
    resp: reqwest::blocking::Response,
    max_bytes: usize,
    context: &str,
) -> Result<Value, AiError> {
    let mut buf = Vec::new();
    let limit = (max_bytes as u64).saturating_add(1);
    resp.take(limit)
        .read_to_end(&mut buf)
        .map_err(|e| AiError::Http(format!("{context} read failed: {e}")))?;
    if buf.len() > max_bytes {
        return Err(AiError::Http(format!(
            "{context} exceeded maximum response size of {max_bytes} bytes"
        )));
    }
    serde_json::from_slice::<Value>(&buf)
        .map_err(|e| AiError::Http(format!("{context} parse failed: {e}")))
}

fn probe_ollama_models(base_url: &str, timeout: Duration) -> Option<Vec<String>> {
    let is_loopback = reqwest::Url::parse(base_url)
        .ok()
        .is_some_and(|u| is_loopback_url(&u));
    let client = build_blocking_http_client(timeout, is_loopback).ok()?;
    let resp = client.get(format!("{base_url}/api/tags")).send().ok()?;
    if !resp.status().is_success() {
        return None;
    }
    let json = read_bounded_json(resp, MAX_TOTAL_STREAM_BYTES, "Ollama /api/tags response").ok()?;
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
    let is_loopback = reqwest::Url::parse(base_url)
        .ok()
        .is_some_and(|u| is_loopback_url(&u));
    let client = build_blocking_http_client(timeout, is_loopback).ok()?;
    let resp = client
        .get(format!("{}/models", base_url.trim_end_matches('/')))
        .send()
        .ok()?;
    if !resp.status().is_success() {
        return None;
    }
    let json = read_bounded_json(resp, MAX_TOTAL_STREAM_BYTES, "OpenAI /models response").ok()?;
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
            .dns_resolver(Arc::new(crate::async_stream::SsrfSafeDnsResolver::new(false)))
            .build()
            .expect("blocking reqwest client");
        let http_local = reqwest::blocking::Client::builder()
            .timeout(Duration::from_secs(300))
            .redirect(Policy::none())
            .no_proxy()
            .dns_resolver(Arc::new(crate::async_stream::SsrfSafeDnsResolver::new(true)))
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
    ///
    /// If `ctx.attached_images` is non-empty, those validated vision attachments are attached to
    /// the last user message turn.
    pub fn chat(
        &self,
        settings: &AiSettings,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
    ) -> Result<ChatResponse, AiError> {
        let mm = messages_with_ctx_images(messages, &ctx.attached_images);
        self.chat_multimodal(settings, &mm, ctx)
    }

    /// Runs a multimodal chat turn supporting per-message [`ImageAttachment`]s across all
    /// vision-capable providers (Anthropic, OpenAI/OpenRouter, Gemini, Ollama).
    pub fn chat_multimodal(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
    ) -> Result<ChatResponse, AiError> {
        let endpoint = match settings.active_provider {
            ProviderKind::OllamaLocal => Some(settings.ollama_base_url.as_str()),
            _ => None,
        };
        crate::tools::enforce_privacy_egress(
            settings.active_provider,
            endpoint,
            Some(ctx.privacy_tier),
        )?;
        let normalized = validate_all_message_images(messages)?;
        let messages = normalized.as_slice();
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

    /// Runs a streaming chat turn emitting incremental [`StreamEvent`]s (`Delta`, `ToolStart`,
    /// `ToolFinish`, `Done`, `Error`) and honoring immediate cancellation via `cancel`.
    pub fn chat_stream<F>(
        &self,
        settings: &AiSettings,
        messages: &[ChatMessage],
        ctx: &mut ToolContext,
        cancel: Arc<AtomicBool>,
        on_event: F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(StreamEvent) + Send,
    {
        let mm = messages_with_ctx_images(messages, &ctx.attached_images);
        self.chat_stream_multimodal(settings, &mm, ctx, cancel, on_event)
    }

    /// Multimodal streaming chat turn with incremental [`StreamEvent`]s and cancellation.
    pub fn chat_stream_multimodal<F>(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        cancel: Arc<AtomicBool>,
        mut on_event: F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(StreamEvent) + Send,
    {
        if cancel.load(Ordering::Relaxed) {
            let err = AiError::Cancelled;
            on_event(StreamEvent::Error {
                message: err.to_string(),
            });
            return Err(err);
        }
        let endpoint = match settings.active_provider {
            ProviderKind::OllamaLocal => Some(settings.ollama_base_url.as_str()),
            _ => None,
        };
        if let Err(err) = crate::tools::enforce_privacy_egress(
            settings.active_provider,
            endpoint,
            Some(ctx.privacy_tier),
        ) {
            on_event(StreamEvent::Error {
                message: err.to_string(),
            });
            return Err(err);
        }
        let normalized = match validate_all_message_images(messages) {
            Ok(norm) => norm,
            Err(err) => {
                on_event(StreamEvent::Error {
                    message: err.to_string(),
                });
                return Err(err);
            }
        };
        let messages = normalized.as_slice();

        let max_rounds = settings.max_tool_rounds.clamp(1, 16);
        let res = match settings.active_provider {
            ProviderKind::AnthropicApi => self.chat_anthropic_stream(
                settings,
                messages,
                ctx,
                max_rounds,
                &cancel,
                &mut on_event,
            ),
            ProviderKind::OpenAiCompatibleApi => self.chat_openai_compatible_stream(
                settings,
                messages,
                ctx,
                max_rounds,
                &cancel,
                &mut on_event,
            ),
            ProviderKind::GeminiApi => self.chat_gemini_stream(
                settings,
                messages,
                ctx,
                max_rounds,
                &cancel,
                &mut on_event,
            ),
            ProviderKind::OllamaLocal => self.chat_ollama_stream(
                settings,
                messages,
                ctx,
                max_rounds,
                &cancel,
                &mut on_event,
            ),
            ProviderKind::ClaudeCli => self.chat_claude_cli_stream(
                settings,
                messages,
                ctx,
                max_rounds,
                &cancel,
                &mut on_event,
            ),
            ProviderKind::CodexCli => self.chat_codex_cli_stream(
                settings,
                messages,
                ctx,
                max_rounds,
                &cancel,
                &mut on_event,
            ),
            ProviderKind::GeminiCli => self.chat_gemini_cli_stream(
                settings,
                messages,
                ctx,
                max_rounds,
                &cancel,
                &mut on_event,
            ),
        };

        match res {
            Ok(resp) => {
                on_event(StreamEvent::Done {
                    response: resp.clone(),
                });
                Ok(resp)
            }
            Err(err) => {
                on_event(StreamEvent::Error {
                    message: err.to_string(),
                });
                Err(err)
            }
        }
    }

    /// Discovers live or curated models available for the active provider in `settings`.
    pub fn list_models(&self, settings: &AiSettings) -> Result<Vec<ModelInfo>, AiError> {
        list_models(settings)
    }

    /// Tests connectivity, authentication, or local CLI availability for the active provider.
    #[must_use]
    pub fn test_connection(&self, settings: &AiSettings) -> ConnectionTestResult {
        test_connection(settings)
    }

    // ------------------------------------------------------------------------
    // 1. Anthropic Messages API (`x-api-key`, `anthropic-version: 2023-06-01`)
    // ------------------------------------------------------------------------
    fn chat_anthropic(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let (base, is_loopback) = resolve_anthropic_base_url_with_loopback(settings)?;
        let api_key = settings.resolve_anthropic_key().ok_or_else(|| {
            AiError::Config("Anthropic API key not configured (set in settings or ANTHROPIC_API_KEY)".to_owned())
        })?;
        let url = format!("{base}/v1/messages");
        let http_client = if is_loopback {
            &self.http_local
        } else {
            &self.http
        };

        let tools: Vec<Value> = self
            .engine
            .tool_specs()
            .into_iter()
            .map(tool_to_anthropic)
            .collect();

        let (extra_sys, turns) = sanitize_alternating_history_mm(messages);
        let has_images = turns.iter().any(|(_, _, imgs)| !imgs.is_empty());
        let mut system_parts = vec![SYSTEM_PROMPT.to_owned()];
        system_parts.extend(extra_sys);
        append_live_context_prompts(&mut system_parts, ctx, has_images);

        let mut convo: Vec<Value> = turns
            .into_iter()
            .map(|(role, content, images)| {
                let role_str = match role {
                    ChatRole::User => "user",
                    ChatRole::Assistant => "assistant",
                    ChatRole::System => "user",
                };
                json!({ "role": role_str, "content": format_anthropic_content(&content, &images) })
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
            let resp = http_client
                .post(&url)
                .header("x-api-key", &api_key)
                .header("anthropic-version", "2023-06-01")
                .json(&body)
                .send()
                .map_err(format_http_transport_error)?;
            let status = resp.status();
            if !status.is_success() {
                let err_body = read_bounded_error_body(resp, Some(&api_key));
                return Err(AiError::Provider {
                    provider: "anthropic".to_owned(),
                    message: format_http_status_error(status, &err_body),
                });
            }
            let payload = read_bounded_json(resp, MAX_TOTAL_STREAM_BYTES, "Anthropic response")?;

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
        messages: &[MultimodalChatMessage],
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

        let has_images = messages.iter().any(|m| !m.images.is_empty());
        let mut sys_parts = vec![SYSTEM_PROMPT.to_owned()];
        append_live_context_prompts(&mut sys_parts, ctx, has_images);
        let mut convo = vec![json!({ "role": "system", "content": sys_parts.join("\n\n") })];
        for m in messages {
            let role = match m.role {
                ChatRole::System => "system",
                ChatRole::User => "user",
                ChatRole::Assistant => "assistant",
            };
            convo.push(json!({ "role": role, "content": format_openai_content(&m.content, &m.images) }));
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
                .map_err(format_http_transport_error)?;
            let status = resp.status();
            if !status.is_success() {
                let err_body = read_bounded_error_body(resp, api_key.as_deref());
                return Err(AiError::Provider {
                    provider: "openai_compatible".to_owned(),
                    message: format_http_status_error(status, &err_body),
                });
            }
            let payload = read_bounded_json(resp, MAX_TOTAL_STREAM_BYTES, "OpenAI response")?;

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
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let (base, is_loopback) = resolve_gemini_base_url_with_loopback(settings)?;
        let api_key = settings.resolve_gemini_key().ok_or_else(|| {
            AiError::Config(
                "Gemini API key not configured (set in settings or GEMINI_API_KEY)".to_owned(),
            )
        })?;
        let raw_model = settings.gemini_model.trim();
        let stripped_model = raw_model.strip_prefix("models/").unwrap_or(raw_model);
        let encoded_model = percent_encode_path_segment(stripped_model);
        let url = format!("{base}/v1beta/models/{encoded_model}:generateContent");
        let http_client = if is_loopback {
            &self.http_local
        } else {
            &self.http
        };

        let declarations: Vec<Value> = self
            .engine
            .tool_specs()
            .into_iter()
            .map(tool_to_gemini)
            .collect();

        let (extra_sys, turns) = sanitize_alternating_history_mm(messages);
        let has_images = turns.iter().any(|(_, _, imgs)| !imgs.is_empty());
        let mut system_parts = vec![SYSTEM_PROMPT.to_owned()];
        system_parts.extend(extra_sys);
        append_live_context_prompts(&mut system_parts, ctx, has_images);

        let mut contents: Vec<Value> = turns
            .into_iter()
            .map(|(role, content, images)| {
                let role_str = match role {
                    ChatRole::User => "user",
                    ChatRole::Assistant => "model",
                    ChatRole::System => "user",
                };
                json!({
                    "role": role_str,
                    "parts": format_gemini_parts(&content, &images)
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
            let resp = http_client
                .post(&url)
                .header("x-goog-api-key", &api_key)
                .json(&body)
                .send()
                .map_err(format_http_transport_error)?;
            let status = resp.status();
            if !status.is_success() {
                let err_body = read_bounded_error_body(resp, Some(&api_key));
                return Err(AiError::Provider {
                    provider: "gemini".to_owned(),
                    message: format_http_status_error(status, &err_body),
                });
            }
            let payload = read_bounded_json(resp, MAX_TOTAL_STREAM_BYTES, "Gemini response")?;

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
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let base = resolve_ollama_base_url(settings)?;
        let url = format!("{base}/api/chat");
        let tools: Vec<Value> = self
            .engine
            .tool_specs()
            .into_iter()
            .map(tool_to_openai)
            .collect();

        let has_images = messages.iter().any(|m| !m.images.is_empty());
        let mut sys_parts = vec![SYSTEM_PROMPT.to_owned()];
        append_live_context_prompts(&mut sys_parts, ctx, has_images);
        let mut convo = vec![json!({ "role": "system", "content": sys_parts.join("\n\n") })];
        for m in messages {
            convo.push(format_ollama_message(m));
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
                .map_err(format_http_transport_error)?;
            let status = resp.status();
            if !status.is_success() {
                let err_text = read_bounded_error_body(resp, None);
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
                    message: format_http_status_error(status, &err_text),
                });
            }
            let payload = read_bounded_json(resp, MAX_TOTAL_STREAM_BYTES, "Ollama response")?;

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
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        let has_images = messages.iter().any(|m| !m.images.is_empty());
        let mut sys_parts = vec![
            SYSTEM_PROMPT.to_owned(),
            format_cli_tool_instructions(&self.engine),
        ];
        append_live_context_prompts(&mut sys_parts, ctx, has_images);

        let mut convo = vec![json!({ "role": "system", "content": sys_parts.join("\n\n") })];
        for m in messages {
            convo.push(format_ollama_message(m));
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
                .map_err(format_http_transport_error)?;
            let status = resp.status();
            if !status.is_success() {
                let err_body = read_bounded_error_body(resp, None);
                return Err(AiError::Provider {
                    provider: "ollama".to_owned(),
                    message: format_http_status_error(status, &err_body),
                });
            }
            let payload = read_bounded_json(resp, MAX_TOTAL_STREAM_BYTES, "Ollama response")?;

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
        self.execute_cli_tool_blocks_with_events(raw_text, ctx, |_| {})
    }

    fn execute_cli_tool_blocks_with_events<E>(
        &self,
        raw_text: &str,
        ctx: &mut ToolContext,
        mut on_event: E,
    ) -> CliToolBlockOutcome
    where
        E: FnMut(StreamEvent),
    {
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
                    &mut on_event,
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
                &mut on_event,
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

    fn dispatch_cli_tool_payload<E>(
        &self,
        payload_str: &str,
        ctx: &mut ToolContext,
        traces: &mut Vec<ToolCallTrace>,
        outputs: &mut Vec<(String, String, bool)>,
        last_scene: &mut Option<SceneGraph>,
        on_event: &mut E,
    ) where
        E: FnMut(StreamEvent),
    {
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
            on_event(StreamEvent::ToolStart {
                name: name.to_owned(),
            });
            let before_len = traces.len();
            let (result_json, is_error) =
                self.run_tool_and_record(name, args, ctx, traces, last_scene);
            let summary = traces
                .get(before_len)
                .map(|t| t.summary.clone())
                .unwrap_or_default();
            on_event(StreamEvent::ToolFinish {
                name: name.to_owned(),
                summary,
            });
            outputs.push((name.to_owned(), result_json, is_error));
        }
    }

    #[cfg(not(target_os = "ios"))]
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
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        #[cfg(target_os = "ios")]
        {
            let _ = (settings, messages, ctx, max_rounds);
            return Err(cli_desktop_only_error("claude_cli"));
        }
        #[cfg(not(target_os = "ios"))]
        {
            reject_cli_vision_images("claude_cli", messages)?;
            let plain: Vec<ChatMessage> = messages
                .iter()
                .map(|m| ChatMessage {
                    role: m.role,
                    content: m.content.clone(),
                })
                .collect();
            let messages = plain.as_slice();
            let bin_raw = settings.claude_cli_path.as_deref().unwrap_or("claude");
            let bin = find_executable(bin_raw).unwrap_or_else(|| PathBuf::from(bin_raw));
            let path_env = augmented_path_env();
            let work_dir = ensure_cli_working_dir()?;

            // ALWAYS wire `--strict-mcp-config --mcp-config <temp_file>` (`0600` RAII file) even
            // when `mcp_binary_path` is `None` (`{"mcpServers":{}}`) so ambient `.mcp.json` or
            // `~/.claude.json` MCP servers can never be triggered.
            let temp_mcp_guard = create_claude_mcp_config_file(settings)?;

            let configured_model = normalize_cli_model(settings.claude_cli_model.as_deref())?;
            let reported_model = configured_model
                .as_deref()
                .unwrap_or("claude-subscription")
                .to_owned();
            let mut effective_model: Option<String> = configured_model;

            self.run_cli_multi_turn(
                ProviderKind::ClaudeCli,
                &reported_model,
                messages,
                ctx,
                max_rounds,
                |prompt| {
                    let cmd = build_claude_cli_command(
                        &bin,
                        &path_env,
                        &work_dir,
                        prompt,
                        effective_model.as_deref(),
                        &temp_mcp_guard,
                        false,
                    );
                    let mut output =
                        run_command_with_timeout(cmd, None, CLI_SUBPROCESS_TIMEOUT, "claude_cli")?;
                    if let Some((err_msg, is_model_404)) = parse_claude_cli_error(&output) {
                        // If the user's `~/.claude` default model is unavailable (e.g. stale preview
                        // model returning 404 not_found_error) and no explicit override was set,
                        // retry once with the stable `sonnet` alias and remember it for subsequent
                        // multi-turn rounds.
                        if is_model_404 && effective_model.is_none() {
                            let retry_cmd = build_claude_cli_command(
                                &bin,
                                &path_env,
                                &work_dir,
                                prompt,
                                Some("sonnet"),
                                &temp_mcp_guard,
                                false,
                            );
                            output = run_command_with_timeout(
                                retry_cmd,
                                None,
                                CLI_SUBPROCESS_TIMEOUT,
                                "claude_cli",
                            )?;
                            if let Some((retry_err, _)) = parse_claude_cli_error(&output) {
                                return Err(AiError::Provider {
                                    provider: "claude_cli".to_owned(),
                                    message: retry_err,
                                });
                            }
                            effective_model = Some("sonnet".to_owned());
                        } else {
                            return Err(AiError::Provider {
                                provider: "claude_cli".to_owned(),
                                message: err_msg,
                            });
                        }
                    }
                    Ok(extract_claude_cli_result(&output.stdout))
                },
            )
        }
    }

    fn chat_codex_cli(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        #[cfg(target_os = "ios")]
        {
            let _ = (settings, messages, ctx, max_rounds);
            return Err(cli_desktop_only_error("codex_cli"));
        }
        #[cfg(not(target_os = "ios"))]
        {
            reject_cli_vision_images("codex_cli", messages)?;
            let plain: Vec<ChatMessage> = messages
                .iter()
                .map(|m| ChatMessage {
                    role: m.role,
                    content: m.content.clone(),
                })
                .collect();
            let messages = plain.as_slice();
            let bin_raw = settings.codex_cli_path.as_deref().unwrap_or("codex");
            let bin = find_executable(bin_raw).unwrap_or_else(|| PathBuf::from(bin_raw));
            let path_env = augmented_path_env();
            let work_dir = ensure_cli_working_dir()?;

            let configured_model = normalize_cli_model(settings.codex_cli_model.as_deref())?;
            let reported_model = configured_model
                .as_deref()
                .unwrap_or("codex-subscription")
                .to_owned();

            self.run_cli_multi_turn(
                ProviderKind::CodexCli,
                &reported_model,
                messages,
                ctx,
                max_rounds,
                |prompt| {
                    let mut cmd = Command::new(&bin);
                    cmd.current_dir(&work_dir).env("PATH", &path_env).args([
                        "exec",
                        "--json",
                        "--skip-git-repo-check",
                        "--ephemeral",
                        "-s",
                        "read-only",
                    ]);
                    if let Some(ref model) = configured_model {
                        cmd.arg("--model").arg(model);
                    }
                    cmd.arg("-");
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
    }

    fn chat_gemini_cli(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
    ) -> Result<ChatResponse, AiError> {
        #[cfg(target_os = "ios")]
        {
            let _ = (settings, messages, ctx, max_rounds);
            return Err(cli_desktop_only_error("gemini_cli"));
        }
        #[cfg(not(target_os = "ios"))]
        {
            reject_cli_vision_images("gemini_cli", messages)?;
            let plain: Vec<ChatMessage> = messages
                .iter()
                .map(|m| ChatMessage {
                    role: m.role,
                    content: m.content.clone(),
                })
                .collect();
            let messages = plain.as_slice();
            let bin_raw = settings.gemini_cli_path.as_deref().unwrap_or("gemini");
            let bin = find_executable(bin_raw).unwrap_or_else(|| PathBuf::from(bin_raw));
            let path_env = augmented_path_env();
            let work_dir = ensure_cli_working_dir()?;

            let configured_model = normalize_cli_model(settings.gemini_cli_model.as_deref())?;
            let reported_model = configured_model
                .as_deref()
                .unwrap_or("gemini-subscription")
                .to_owned();

            self.run_cli_multi_turn(
                ProviderKind::GeminiCli,
                &reported_model,
                messages,
                ctx,
                max_rounds,
                |prompt| {
                    let mut cmd = Command::new(&bin);
                    cmd.current_dir(&work_dir)
                        .env("PATH", &path_env)
                        .args(["--approval-mode", "plan"]);
                    if let Some(ref model) = configured_model {
                        cmd.arg("--model").arg(model);
                    }
                    cmd.args(["-p", prompt]);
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
    }

    // ------------------------------------------------------------------------
    // 6. Streaming Chat Implementations + Cancellation (All 7 Providers)
    // ------------------------------------------------------------------------

    fn chat_anthropic_stream<F>(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
        cancel: &Arc<AtomicBool>,
        on_event: &mut F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(StreamEvent) + Send,
    {
        let base = resolve_anthropic_base_url(settings)?;
        let api_key = settings.resolve_anthropic_key().ok_or_else(|| {
            AiError::Config(
                "Anthropic API key not configured (set in settings or ANTHROPIC_API_KEY)".to_owned(),
            )
        })?;
        let url = format!("{base}/v1/messages");

        let tools: Vec<Value> = self
            .engine
            .tool_specs()
            .into_iter()
            .map(tool_to_anthropic)
            .collect();

        let (extra_sys, turns) = sanitize_alternating_history_mm(messages);
        let has_images = turns.iter().any(|(_, _, imgs)| !imgs.is_empty());
        let mut system_parts = vec![SYSTEM_PROMPT.to_owned()];
        system_parts.extend(extra_sys);
        append_live_context_prompts(&mut system_parts, ctx, has_images);

        let mut convo: Vec<Value> = turns
            .into_iter()
            .map(|(role, content, images)| {
                let role_str = match role {
                    ChatRole::User => "user",
                    ChatRole::Assistant => "assistant",
                    ChatRole::System => "user",
                };
                json!({ "role": role_str, "content": format_anthropic_content(&content, &images) })
            })
            .collect();
        let system_prompt = system_parts.join("\n\n");

        let mut traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;

        for round in 1..=max_rounds {
            if cancel.load(Ordering::Relaxed) {
                return Err(AiError::Cancelled);
            }
            let body = json!({
                "model": settings.anthropic_model,
                "max_tokens": 4096,
                "stream": true,
                "system": system_prompt,
                "tools": tools,
                "messages": convo,
            });
            let headers = vec![
                ("x-api-key".to_owned(), api_key.clone()),
                ("anthropic-version".to_owned(), "2023-06-01".to_owned()),
            ];

            #[derive(Default)]
            struct BlockAccum {
                kind: String,
                text: String,
                id: String,
                name: String,
                input_json: String,
                initial_input: Option<Value>,
            }
            let mut text_out = String::new();
            let mut content_blocks: Vec<Value> = Vec::new();
            let mut tool_uses: Vec<(String, String, Value)> = Vec::new();
            let mut blocks: BTreeMap<usize, BlockAccum> = BTreeMap::new();
            let mut collector = SseOrJsonCollector::new();
            let mut finished_early = false;

            let mut handle_sse_event = |raw_data: &str| -> Result<(), AiError> {
                let data = raw_data.trim();
                if data.is_empty() || data == "[DONE]" {
                    return Ok(());
                }
                let Ok(ev) = serde_json::from_str::<Value>(data) else {
                    return Ok(());
                };
                match ev.get("type").and_then(Value::as_str) {
                    Some("content_block_start") => {
                        let idx = ev.get("index").and_then(Value::as_u64).unwrap_or(0) as usize;
                        if let Some(cb) = ev.get("content_block") {
                            let kind = cb
                                .get("type")
                                .and_then(Value::as_str)
                                .unwrap_or("")
                                .to_owned();
                            let mut acc = BlockAccum {
                                kind: kind.clone(),
                                ..Default::default()
                            };
                            if kind == "text" {
                                if let Some(t) = cb.get("text").and_then(Value::as_str)
                                    && !t.is_empty()
                                {
                                    acc.text.push_str(t);
                                    text_out.push_str(t);
                                    on_event(StreamEvent::Delta {
                                        text: t.to_owned(),
                                    });
                                }
                            } else if kind == "thinking" {
                                on_event(StreamEvent::Status {
                                    phase: "Reasoning…".to_owned(),
                                });
                                if let Some(t) = cb.get("thinking").and_then(Value::as_str)
                                    && !t.is_empty()
                                {
                                    on_event(StreamEvent::ThinkingDelta {
                                        text: t.to_owned(),
                                    });
                                }
                            } else if kind == "tool_use" {
                                acc.id = cb
                                    .get("id")
                                    .and_then(Value::as_str)
                                    .unwrap_or("tool_call")
                                    .to_owned();
                                acc.name = cb
                                    .get("name")
                                    .and_then(Value::as_str)
                                    .unwrap_or("")
                                    .to_owned();
                                if let Some(inp) = cb.get("input")
                                    && inp.as_object().is_some_and(|m| !m.is_empty())
                                {
                                    acc.initial_input = Some(inp.clone());
                                }
                            }
                            blocks.insert(idx, acc);
                        }
                    }
                    Some("content_block_delta") => {
                        let idx = ev.get("index").and_then(Value::as_u64).unwrap_or(0) as usize;
                        let entry = blocks.entry(idx).or_default();
                        if let Some(delta) = ev.get("delta") {
                            match delta.get("type").and_then(Value::as_str) {
                                Some("text_delta") => {
                                    if let Some(t) = delta.get("text").and_then(Value::as_str)
                                        && !t.is_empty()
                                    {
                                        entry.kind = "text".to_owned();
                                        entry.text.push_str(t);
                                        text_out.push_str(t);
                                        on_event(StreamEvent::Delta {
                                            text: t.to_owned(),
                                        });
                                    }
                                }
                                Some("thinking_delta") => {
                                    if let Some(t) = delta.get("thinking").and_then(Value::as_str)
                                        && !t.is_empty()
                                    {
                                        on_event(StreamEvent::ThinkingDelta {
                                            text: t.to_owned(),
                                        });
                                    }
                                }
                                Some("input_json_delta") => {
                                    if let Some(pj) =
                                        delta.get("partial_json").and_then(Value::as_str)
                                    {
                                        entry.input_json.push_str(pj);
                                    }
                                }
                                _ => {}
                            }
                        }
                    }
                    Some("message_stop") => {
                        finished_early = true;
                        return Err(AiError::Cancelled);
                    }
                    _ => {}
                }
                Ok(())
            };

            let stream_res = crate::async_stream::post_json_stream_cancellable(
                &url,
                &headers,
                &body,
                Duration::from_secs(120),
                Arc::clone(cancel),
                |line| collector.feed_line(line, &mut handle_sse_event),
            );
            match stream_res {
                Ok(_) => match collector.flush_trailing_sse(&mut handle_sse_event) {
                    Ok(()) => {}
                    Err(AiError::Cancelled) if finished_early && !cancel.load(Ordering::Acquire) => {}
                    Err(err) => return Err(map_async_stream_error("anthropic", err)),
                },
                Err(AiError::Cancelled) if finished_early && !cancel.load(Ordering::Acquire) => {}
                Err(err) => return Err(map_async_stream_error("anthropic", err)),
            }

            if collector.is_plain_json() {
                // Plain JSON fallback for proxies that ignore `stream: true`.
                let raw_json = collector.take_plain_json();
                let payload: Value = serde_json::from_str(&raw_json).map_err(|e| {
                    AiError::Http(format!("Anthropic response parse failed: {e}"))
                })?;
                content_blocks = payload
                    .get("content")
                    .and_then(Value::as_array)
                    .cloned()
                    .unwrap_or_default();
                for block in &content_blocks {
                    match block.get("type").and_then(Value::as_str) {
                        Some("text") => {
                            if let Some(t) = block.get("text").and_then(Value::as_str) {
                                if !text_out.is_empty() {
                                    text_out.push('\n');
                                }
                                text_out.push_str(t);
                                on_event(StreamEvent::Delta {
                                    text: t.to_owned(),
                                });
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
            } else {
                for (_, acc) in blocks {
                    if acc.kind == "text" {
                        content_blocks.push(json!({ "type": "text", "text": acc.text }));
                    } else if acc.kind == "tool_use" {
                        let input = if !acc.input_json.trim().is_empty() {
                            serde_json::from_str::<Value>(&acc.input_json)
                                .unwrap_or_else(|_| json!({}))
                        } else {
                            acc.initial_input.unwrap_or_else(|| json!({}))
                        };
                        content_blocks.push(json!({
                            "type": "tool_use",
                            "id": acc.id,
                            "name": acc.name,
                            "input": input,
                        }));
                        tool_uses.push((acc.id, acc.name, input));
                    }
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
                if cancel.load(Ordering::Relaxed) {
                    return Err(AiError::Cancelled);
                }
                on_event(StreamEvent::ToolStart { name: name.clone() });
                let (content_str, is_error) =
                    self.run_tool_and_record(&name, input, ctx, &mut traces, &mut last_scene);
                let summary = traces
                    .last()
                    .map(|t| t.summary.clone())
                    .unwrap_or_default();
                on_event(StreamEvent::ToolFinish {
                    name: name.clone(),
                    summary,
                });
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

    fn chat_openai_compatible_stream<F>(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
        cancel: &Arc<AtomicBool>,
        on_event: &mut F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(StreamEvent) + Send,
    {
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
        let stream_timeout = if is_loopback {
            Duration::from_secs(300)
        } else {
            Duration::from_secs(120)
        };

        let tools: Vec<Value> = self
            .engine
            .tool_specs()
            .into_iter()
            .map(tool_to_openai)
            .collect();

        let has_images = messages.iter().any(|m| !m.images.is_empty());
        let mut sys_parts = vec![SYSTEM_PROMPT.to_owned()];
        append_live_context_prompts(&mut sys_parts, ctx, has_images);
        let mut convo = vec![json!({ "role": "system", "content": sys_parts.join("\n\n") })];
        for m in messages {
            let role = match m.role {
                ChatRole::System => "system",
                ChatRole::User => "user",
                ChatRole::Assistant => "assistant",
            };
            convo.push(json!({ "role": role, "content": format_openai_content(&m.content, &m.images) }));
        }

        let mut traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;

        for round in 1..=max_rounds {
            if cancel.load(Ordering::Relaxed) {
                return Err(AiError::Cancelled);
            }
            let body = json!({
                "model": settings.openai_model,
                "stream": true,
                "messages": convo,
                "tools": tools,
            });
            let mut headers = Vec::new();
            if let Some(ref key) = api_key {
                headers.push(("authorization".to_owned(), format!("Bearer {key}")));
            }

            #[derive(Default)]
            struct AccToolCall {
                id: String,
                name: String,
                arguments: String,
            }

            let mut text_out = String::new();
            let mut tool_map: BTreeMap<usize, AccToolCall> = BTreeMap::new();
            let mut collector = SseOrJsonCollector::new();
            let mut finished_early = false;

            let mut handle_sse_event = |raw_data: &str| -> Result<(), AiError> {
                let data = raw_data.trim();
                if data.is_empty() {
                    return Ok(());
                }
                if data == "[DONE]" {
                    finished_early = true;
                    return Err(AiError::Cancelled);
                }
                let Ok(chunk) = serde_json::from_str::<Value>(data) else {
                    return Ok(());
                };
                let Some(delta) = chunk
                    .get("choices")
                    .and_then(Value::as_array)
                    .and_then(|c| c.first())
                    .and_then(|c| c.get("delta"))
                else {
                    return Ok(());
                };

                if let Some(r) = delta
                    .get("reasoning_content")
                    .or_else(|| delta.get("reasoning"))
                    .and_then(Value::as_str)
                    && !r.is_empty()
                {
                    on_event(StreamEvent::ThinkingDelta {
                        text: r.to_owned(),
                    });
                }

                if let Some(t) = delta.get("content").and_then(Value::as_str)
                    && !t.is_empty()
                {
                    text_out.push_str(t);
                    on_event(StreamEvent::Delta {
                        text: t.to_owned(),
                    });
                }

                if let Some(tc_arr) = delta.get("tool_calls").and_then(Value::as_array) {
                    for tc in tc_arr {
                        let idx = tc.get("index").and_then(Value::as_u64).unwrap_or(0) as usize;
                        let acc = tool_map.entry(idx).or_default();
                        if let Some(id) = tc.get("id").and_then(Value::as_str)
                            && !id.is_empty()
                        {
                            acc.id = id.to_owned();
                        }
                        if let Some(func) = tc.get("function") {
                            if let Some(name) = func.get("name").and_then(Value::as_str)
                                && !name.is_empty()
                                && name != acc.name
                            {
                                acc.name.push_str(name);
                            }
                            if let Some(args) = func.get("arguments").and_then(Value::as_str) {
                                acc.arguments.push_str(args);
                            }
                        }
                    }
                }
                Ok(())
            };

            let stream_res = crate::async_stream::post_json_stream_cancellable(
                &url,
                &headers,
                &body,
                stream_timeout,
                Arc::clone(cancel),
                |line| collector.feed_line(line, &mut handle_sse_event),
            );
            match stream_res {
                Ok(_) => match collector.flush_trailing_sse(&mut handle_sse_event) {
                    Ok(()) => {}
                    Err(AiError::Cancelled) if finished_early && !cancel.load(Ordering::Acquire) => {}
                    Err(err) => return Err(map_async_stream_error("openai_compatible", err)),
                },
                Err(AiError::Cancelled) if finished_early && !cancel.load(Ordering::Acquire) => {}
                Err(err) => return Err(map_async_stream_error("openai_compatible", err)),
            }

            if collector.is_plain_json() {
                // Plain JSON fallback for OpenAI-compatible proxies that ignore `stream: true`.
                let raw_json = collector.take_plain_json();
                let payload: Value = serde_json::from_str(&raw_json).map_err(|e| {
                    AiError::Http(format!("OpenAI response parse failed: {e}"))
                })?;
                if let Some(msg) = payload
                    .get("choices")
                    .and_then(Value::as_array)
                    .and_then(|c| c.first())
                    .and_then(|c| c.get("message"))
                {
                    if let Some(r) = msg
                        .get("reasoning_content")
                        .or_else(|| msg.get("reasoning"))
                        .and_then(Value::as_str)
                        && !r.is_empty()
                    {
                        on_event(StreamEvent::ThinkingDelta {
                            text: r.to_owned(),
                        });
                    }
                    if let Some(t) = msg.get("content").and_then(Value::as_str)
                        && !t.is_empty()
                    {
                        text_out.push_str(t);
                        on_event(StreamEvent::Delta {
                            text: t.to_owned(),
                        });
                    }
                    if let Some(tc_arr) = msg.get("tool_calls").and_then(Value::as_array) {
                        for (idx, tc) in tc_arr.iter().enumerate() {
                            let id = tc
                                .get("id")
                                .and_then(Value::as_str)
                                .unwrap_or("")
                                .to_owned();
                            let name = tc
                                .get("function")
                                .and_then(|f| f.get("name"))
                                .and_then(Value::as_str)
                                .unwrap_or("")
                                .to_owned();
                            let arguments = match tc.get("function").and_then(|f| f.get("arguments")) {
                                Some(Value::String(s)) => s.clone(),
                                Some(other) => other.to_string(),
                                None => "{}".to_owned(),
                            };
                            tool_map.insert(idx, AccToolCall { id, name, arguments });
                        }
                    }
                }
            }

            if tool_map.is_empty() {
                return Ok(ChatResponse {
                    text: text_out,
                    provider: ProviderKind::OpenAiCompatibleApi,
                    model: settings.openai_model.clone(),
                    rounds: round,
                    tool_calls_made: traces,
                    mutated_scene: last_scene,
                });
            }

            let assembled_calls: Vec<Value> = tool_map
                .iter()
                .map(|(idx, acc)| {
                    let id = if acc.id.is_empty() {
                        format!("call_{idx}")
                    } else {
                        acc.id.clone()
                    };
                    json!({
                        "id": id,
                        "type": "function",
                        "function": {
                            "name": acc.name,
                            "arguments": acc.arguments,
                        }
                    })
                })
                .collect();
            convo.push(json!({
                "role": "assistant",
                "content": if text_out.is_empty() { Value::Null } else { Value::String(text_out) },
                "tool_calls": assembled_calls,
            }));

            for (idx, acc) in tool_map {
                if cancel.load(Ordering::Relaxed) {
                    return Err(AiError::Cancelled);
                }
                let id = if acc.id.is_empty() {
                    format!("call_{idx}")
                } else {
                    acc.id
                };
                let args: Value =
                    serde_json::from_str(&acc.arguments).unwrap_or_else(|_| json!({}));
                on_event(StreamEvent::ToolStart {
                    name: acc.name.clone(),
                });
                let (content_str, _) =
                    self.run_tool_and_record(&acc.name, args, ctx, &mut traces, &mut last_scene);
                let summary = traces
                    .last()
                    .map(|t| t.summary.clone())
                    .unwrap_or_default();
                on_event(StreamEvent::ToolFinish {
                    name: acc.name,
                    summary,
                });
                convo.push(json!({
                    "role": "tool",
                    "tool_call_id": id,
                    "content": content_str,
                }));
            }
        }

        Err(AiError::MaxToolRoundsExceeded(max_rounds))
    }

    fn chat_gemini_stream<F>(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
        cancel: &Arc<AtomicBool>,
        on_event: &mut F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(StreamEvent) + Send,
    {
        let base = resolve_gemini_base_url(settings)?;
        let api_key = settings.resolve_gemini_key().ok_or_else(|| {
            AiError::Config(
                "Gemini API key not configured (set in settings or GEMINI_API_KEY)".to_owned(),
            )
        })?;
        let raw_model = settings.gemini_model.trim();
        let stripped_model = raw_model.strip_prefix("models/").unwrap_or(raw_model);
        let encoded_model = percent_encode_path_segment(stripped_model);
        let url = format!("{base}/v1beta/models/{encoded_model}:streamGenerateContent?alt=sse");

        let declarations: Vec<Value> = self
            .engine
            .tool_specs()
            .into_iter()
            .map(tool_to_gemini)
            .collect();

        let (extra_sys, turns) = sanitize_alternating_history_mm(messages);
        let has_images = turns.iter().any(|(_, _, imgs)| !imgs.is_empty());
        let mut system_parts = vec![SYSTEM_PROMPT.to_owned()];
        system_parts.extend(extra_sys);
        append_live_context_prompts(&mut system_parts, ctx, has_images);

        let mut contents: Vec<Value> = turns
            .into_iter()
            .map(|(role, content, images)| {
                let role_str = match role {
                    ChatRole::User => "user",
                    ChatRole::Assistant => "model",
                    ChatRole::System => "user",
                };
                json!({
                    "role": role_str,
                    "parts": format_gemini_parts(&content, &images)
                })
            })
            .collect();

        let mut traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;

        for round in 1..=max_rounds {
            if cancel.load(Ordering::Relaxed) {
                return Err(AiError::Cancelled);
            }
            let body = json!({
                "systemInstruction": {
                    "parts": [{ "text": system_parts.join("\n\n") }]
                },
                "tools": [{ "functionDeclarations": declarations }],
                "contents": contents,
            });
            let headers = vec![("x-goog-api-key".to_owned(), api_key.clone())];

            let mut text_out = String::new();
            let mut model_parts: Vec<Value> = Vec::new();
            let mut fn_calls: Vec<(String, Value)> = Vec::new();
            let mut collector = SseOrJsonCollector::new();

            let mut consume_gemini_chunk = |chunk: &Value| {
                let parts = chunk
                    .get("candidates")
                    .and_then(Value::as_array)
                    .and_then(|c| c.first())
                    .and_then(|c| c.get("content"))
                    .and_then(|c| c.get("parts"))
                    .and_then(Value::as_array)
                    .cloned()
                    .unwrap_or_default();
                for p in parts {
                    let is_thought = p.get("thought").and_then(Value::as_bool) == Some(true);
                    if let Some(t) = p.get("text").and_then(Value::as_str)
                        && !t.is_empty()
                    {
                        if is_thought {
                            on_event(StreamEvent::ThinkingDelta {
                                text: t.to_owned(),
                            });
                        } else {
                            text_out.push_str(t);
                            on_event(StreamEvent::Delta {
                                text: t.to_owned(),
                            });
                        }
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
                    model_parts.push(p);
                }
            };

            let mut handle_sse_event = |raw_data: &str| -> Result<(), AiError> {
                let data = raw_data.trim();
                if data.is_empty() || data == "[DONE]" {
                    return Ok(());
                }
                let Ok(chunk) = serde_json::from_str::<Value>(data) else {
                    return Ok(());
                };
                consume_gemini_chunk(&chunk);
                Ok(())
            };

            let stream_res = crate::async_stream::post_json_stream_cancellable(
                &url,
                &headers,
                &body,
                Duration::from_secs(120),
                Arc::clone(cancel),
                |line| collector.feed_line(line, &mut handle_sse_event),
            );
            match stream_res {
                Ok(_) => {
                    if let Err(err) = collector.flush_trailing_sse(&mut handle_sse_event) {
                        return Err(map_async_stream_error("gemini", err));
                    }
                }
                Err(err) => return Err(map_async_stream_error("gemini", err)),
            }

            if collector.is_plain_json() {
                // Plain JSON fallback for proxies returning application/json (object or array).
                let raw_json = collector.take_plain_json();
                let payload: Value = serde_json::from_str(&raw_json).map_err(|e| {
                    AiError::Http(format!("Gemini response parse failed: {e}"))
                })?;
                if let Some(arr) = payload.as_array() {
                    for chunk in arr {
                        consume_gemini_chunk(chunk);
                    }
                } else {
                    consume_gemini_chunk(&payload);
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

            contents.push(json!({ "role": "model", "parts": model_parts }));
            let mut response_parts = Vec::with_capacity(fn_calls.len());
            for (name, args) in fn_calls {
                if cancel.load(Ordering::Relaxed) {
                    return Err(AiError::Cancelled);
                }
                on_event(StreamEvent::ToolStart { name: name.clone() });
                let (content_str, _) =
                    self.run_tool_and_record(&name, args, ctx, &mut traces, &mut last_scene);
                let summary = traces
                    .last()
                    .map(|t| t.summary.clone())
                    .unwrap_or_default();
                on_event(StreamEvent::ToolFinish {
                    name: name.clone(),
                    summary,
                });
                let result_val: Value = serde_json::from_str(&content_str)
                    .unwrap_or_else(|_| json!({ "output": content_str }));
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

    fn chat_ollama_stream<F>(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
        cancel: &Arc<AtomicBool>,
        on_event: &mut F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(StreamEvent) + Send,
    {
        let base = resolve_ollama_base_url(settings)?;
        let url = format!("{base}/api/chat");
        let tools: Vec<Value> = self
            .engine
            .tool_specs()
            .into_iter()
            .map(tool_to_openai)
            .collect();

        let has_images = messages.iter().any(|m| !m.images.is_empty());
        let mut sys_parts = vec![SYSTEM_PROMPT.to_owned()];
        append_live_context_prompts(&mut sys_parts, ctx, has_images);
        let mut convo = vec![json!({ "role": "system", "content": sys_parts.join("\n\n") })];
        for m in messages {
            convo.push(format_ollama_message(m));
        }

        let mut traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;

        for round in 1..=max_rounds {
            if cancel.load(Ordering::Relaxed) {
                return Err(AiError::Cancelled);
            }
            let body = json!({
                "model": settings.ollama_model,
                "stream": true,
                "messages": convo,
                "tools": tools,
            });
            let mut text_out = String::new();
            let mut tool_calls: Vec<Value> = Vec::new();
            let mut finished_early = false;

            let stream_res = crate::async_stream::post_json_stream_cancellable(
                &url,
                &[],
                &body,
                Duration::from_secs(300),
                Arc::clone(cancel),
                |line| {
                    let trimmed = line.trim();
                    if trimmed.is_empty() {
                        return Ok(());
                    }
                    let Ok(chunk) = serde_json::from_str::<Value>(trimmed) else {
                        return Ok(());
                    };
                    if let Some(msg) = chunk.get("message") {
                        if let Some(th) = msg.get("thinking").and_then(Value::as_str)
                            && !th.is_empty()
                        {
                            on_event(StreamEvent::ThinkingDelta {
                                text: th.to_owned(),
                            });
                        }
                        if let Some(t) = msg.get("content").and_then(Value::as_str)
                            && !t.is_empty()
                        {
                            text_out.push_str(t);
                            on_event(StreamEvent::Delta {
                                text: t.to_owned(),
                            });
                        }
                        if let Some(tcs) = msg.get("tool_calls").and_then(Value::as_array) {
                            tool_calls.extend(tcs.iter().cloned());
                        }
                    }
                    if chunk.get("done").and_then(Value::as_bool) == Some(true) {
                        finished_early = true;
                        return Err(AiError::Cancelled);
                    }
                    Ok(())
                },
            );
            match stream_res {
                Ok(_) => {}
                Err(AiError::Cancelled) if finished_early && !cancel.load(Ordering::Acquire) => {}
                Err(AiError::Http(ref msg))
                    if msg.starts_with("HTTP 400")
                        && msg.to_ascii_lowercase().contains("does not support tools") =>
                {
                    return self.chat_ollama_fenced_fallback_stream(
                        &url, settings, messages, ctx, max_rounds, cancel, on_event,
                    );
                }
                Err(err) => return Err(map_async_stream_error("ollama", err)),
            }

            if tool_calls.is_empty() {
                return Ok(ChatResponse {
                    text: text_out,
                    provider: ProviderKind::OllamaLocal,
                    model: settings.ollama_model.clone(),
                    rounds: round,
                    tool_calls_made: traces,
                    mutated_scene: last_scene,
                });
            }

            convo.push(json!({
                "role": "assistant",
                "content": text_out,
                "tool_calls": tool_calls,
            }));
            for tc in tool_calls {
                if cancel.load(Ordering::Relaxed) {
                    return Err(AiError::Cancelled);
                }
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
                on_event(StreamEvent::ToolStart { name: name.clone() });
                let (content_str, _) =
                    self.run_tool_and_record(&name, args, ctx, &mut traces, &mut last_scene);
                let summary = traces
                    .last()
                    .map(|t| t.summary.clone())
                    .unwrap_or_default();
                on_event(StreamEvent::ToolFinish {
                    name: name.clone(),
                    summary,
                });
                convo.push(json!({
                    "role": "tool",
                    "tool_name": name,
                    "content": content_str,
                }));
            }
        }

        Err(AiError::MaxToolRoundsExceeded(max_rounds))
    }

    #[allow(clippy::too_many_arguments)]
    fn chat_ollama_fenced_fallback_stream<F>(
        &self,
        url: &str,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
        cancel: &Arc<AtomicBool>,
        on_event: &mut F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(StreamEvent) + Send,
    {
        let has_images = messages.iter().any(|m| !m.images.is_empty());
        let mut sys_parts = vec![
            SYSTEM_PROMPT.to_owned(),
            format_cli_tool_instructions(&self.engine),
        ];
        append_live_context_prompts(&mut sys_parts, ctx, has_images);
        let mut convo = vec![json!({ "role": "system", "content": sys_parts.join("\n\n") })];
        for m in messages {
            convo.push(format_ollama_message(m));
        }

        let mut all_traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;
        let mut prev_call_sig: Option<String> = None;

        for round in 1..=max_rounds {
            if cancel.load(Ordering::Relaxed) {
                return Err(AiError::Cancelled);
            }
            let body = json!({
                "model": settings.ollama_model,
                "stream": true,
                "messages": convo,
            });
            let mut raw_text = String::new();
            let mut finished_early = false;
            let stream_res = crate::async_stream::post_json_stream_cancellable(
                url,
                &[],
                &body,
                Duration::from_secs(300),
                Arc::clone(cancel),
                |line| {
                    let trimmed = line.trim();
                    if trimmed.is_empty() {
                        return Ok(());
                    }
                    if let Ok(chunk) = serde_json::from_str::<Value>(trimmed) {
                        if let Some(th) = chunk
                            .get("message")
                            .and_then(|m| m.get("thinking"))
                            .and_then(Value::as_str)
                            && !th.is_empty()
                        {
                            on_event(StreamEvent::ThinkingDelta {
                                text: th.to_owned(),
                            });
                        }
                        if let Some(t) = chunk
                            .get("message")
                            .and_then(|m| m.get("content"))
                            .and_then(Value::as_str)
                            && !t.is_empty()
                        {
                            raw_text.push_str(t);
                            on_event(StreamEvent::Delta {
                                text: t.to_owned(),
                            });
                        }
                        if chunk.get("done").and_then(Value::as_bool) == Some(true) {
                            finished_early = true;
                            return Err(AiError::Cancelled);
                        }
                    }
                    Ok(())
                },
            );
            match stream_res {
                Ok(_) => {}
                Err(AiError::Cancelled) if finished_early && !cancel.load(Ordering::Acquire) => {}
                Err(err) => return Err(map_async_stream_error("ollama", err)),
            }

            let outcome =
                self.execute_cli_tool_blocks_with_events(&raw_text, ctx, &mut *on_event);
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

    #[cfg(not(target_os = "ios"))]
    #[allow(clippy::too_many_arguments)]
    fn run_cli_multi_turn_stream<F, E>(
        &self,
        provider: ProviderKind,
        model_label: &str,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
        cancel: &Arc<AtomicBool>,
        on_event: &mut E,
        mut invoke_once: F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(&str, &mut E) -> Result<String, AiError>,
        E: FnMut(StreamEvent) + Send,
    {
        let mut convo: Vec<ChatMessage> = messages
            .iter()
            .map(|m| ChatMessage {
                role: m.role,
                content: m.content.clone(),
            })
            .collect();
        let mut all_traces = Vec::new();
        let mut last_scene: Option<SceneGraph> = None;
        let mut prev_call_sig: Option<String> = None;

        for round in 1..=max_rounds {
            if cancel.load(Ordering::Relaxed) {
                return Err(AiError::Cancelled);
            }
            on_event(StreamEvent::Status {
                phase: if round == 1 {
                    format!("Thinking ({model_label})…")
                } else {
                    format!("Working with tool results (step {round})…")
                },
            });
            let prompt = self.build_cli_prompt_with_context(&convo, ctx);
            let raw_text = invoke_once(&prompt, on_event)?;

            let outcome =
                self.execute_cli_tool_blocks_with_events(&raw_text, ctx, &mut *on_event);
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

    fn chat_claude_cli_stream<F>(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
        cancel: &Arc<AtomicBool>,
        on_event: &mut F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(StreamEvent) + Send,
    {
        #[cfg(target_os = "ios")]
        {
            let _ = (settings, messages, ctx, max_rounds, cancel, on_event);
            return Err(cli_desktop_only_error("claude_cli"));
        }
        #[cfg(not(target_os = "ios"))]
        {
            reject_cli_vision_images("claude_cli", messages)?;
            let bin_raw = settings.claude_cli_path.as_deref().unwrap_or("claude");
            let bin = find_executable(bin_raw).unwrap_or_else(|| PathBuf::from(bin_raw));
            let path_env = augmented_path_env();
            let work_dir = ensure_cli_working_dir()?;

            let temp_mcp_guard = create_claude_mcp_config_file(settings)?;

            let configured_model = normalize_cli_model(settings.claude_cli_model.as_deref())?;
            let reported_model = configured_model
                .as_deref()
                .unwrap_or("claude-subscription")
                .to_owned();
            let mut effective_model: Option<String> = configured_model;

            self.run_cli_multi_turn_stream(
                ProviderKind::ClaudeCli,
                &reported_model,
                messages,
                ctx,
                max_rounds,
                cancel,
                on_event,
                |prompt, emit| {
                    // Stream NDJSON chunks via `--output-format stream-json --verbose
                    // --include-partial-messages` while suppressing ```bondsmith_tool blocks so
                    // prose streams live without leaking tool JSON. Also stays 100% compatible
                    // with single-JSON `--output-format json` responses (e.g. mock CLIs).
                    let run_once = |model_arg: Option<&str>,
                                    emit: &mut F|
                     -> Result<(Output, Option<Value>, String, bool), AiError> {
                        let cmd = build_claude_cli_command(
                            &bin,
                            &path_env,
                            &work_dir,
                            prompt,
                            model_arg,
                            &temp_mcp_guard,
                            true,
                        );
                        let mut filter = ToolFenceStreamFilter::new();
                        let mut streamed_raw = String::new();
                        let mut streamed_any_delta = false;
                        let mut result_event: Option<Value> = None;
                        let mut announced_thinking = false;

                        let output = run_command_streaming_with_cancel(
                            cmd,
                            None,
                            CLI_SUBPROCESS_TIMEOUT,
                            "claude_cli",
                            cancel,
                            |line| {
                                let trimmed = line.trim();
                                if !trimmed.starts_with('{') {
                                    return;
                                }
                                let Ok(v) = serde_json::from_str::<Value>(trimmed) else {
                                    return;
                                };
                                match v.get("type").and_then(Value::as_str) {
                                    Some("stream_event") => {
                                        if let Some(ev) = v.get("event") {
                                            match ev.get("type").and_then(Value::as_str) {
                                                Some("content_block_start") => {
                                                    if let Some(cb) = ev.get("content_block")
                                                        && cb.get("type").and_then(Value::as_str)
                                                            == Some("thinking")
                                                    {
                                                        if !announced_thinking {
                                                            announced_thinking = true;
                                                            emit(StreamEvent::Status {
                                                                phase: "Reasoning…".to_owned(),
                                                            });
                                                        }
                                                        if let Some(th) = cb
                                                            .get("thinking")
                                                            .and_then(Value::as_str)
                                                            && !th.is_empty()
                                                        {
                                                            emit(StreamEvent::ThinkingDelta {
                                                                text: th.to_owned(),
                                                            });
                                                        }
                                                    }
                                                }
                                                Some("content_block_delta") => {
                                                    if let Some(delta) = ev.get("delta") {
                                                        match delta
                                                            .get("type")
                                                            .and_then(Value::as_str)
                                                        {
                                                            Some("text_delta") => {
                                                                if let Some(t) = delta
                                                                    .get("text")
                                                                    .and_then(Value::as_str)
                                                                    && !t.is_empty()
                                                                {
                                                                    streamed_raw.push_str(t);
                                                                    for clean in filter.push(t) {
                                                                        if !clean.is_empty() {
                                                                            streamed_any_delta =
                                                                                true;
                                                                            emit(
                                                                                StreamEvent::Delta {
                                                                                    text: clean,
                                                                                },
                                                                            );
                                                                        }
                                                                    }
                                                                }
                                                            }
                                                            Some("thinking_delta") => {
                                                                if !announced_thinking {
                                                                    announced_thinking = true;
                                                                    emit(StreamEvent::Status {
                                                                        phase: "Reasoning…"
                                                                            .to_owned(),
                                                                    });
                                                                }
                                                                if let Some(th) = delta
                                                                    .get("thinking")
                                                                    .and_then(Value::as_str)
                                                                    && !th.is_empty()
                                                                {
                                                                    emit(
                                                                        StreamEvent::ThinkingDelta {
                                                                            text: th.to_owned(),
                                                                        },
                                                                    );
                                                                }
                                                            }
                                                            _ => {}
                                                        }
                                                    }
                                                }
                                                _ => {}
                                            }
                                        }
                                    }
                                    Some("result") => {
                                        result_event = Some(v);
                                    }
                                    _ => {}
                                }
                            },
                        )?;
                        if let Some(tail) = filter.finish()
                            && !tail.is_empty()
                        {
                            streamed_any_delta = true;
                            emit(StreamEvent::Delta { text: tail });
                        }
                        Ok((output, result_event, streamed_raw, streamed_any_delta))
                    };

                    let (mut output, mut result_event, mut streamed_raw, mut streamed_any_delta) =
                        run_once(effective_model.as_deref(), emit)?;

                    if let Some((err_msg, is_model_404)) =
                        parse_claude_cli_error_with_result(&output, result_event.as_ref())
                    {
                        if is_model_404 && effective_model.is_none() {
                            emit(StreamEvent::Status {
                                phase: "Retrying with Claude Sonnet…".to_owned(),
                            });
                            let retry = run_once(Some("sonnet"), emit)?;
                            output = retry.0;
                            result_event = retry.1;
                            streamed_raw = retry.2;
                            streamed_any_delta = retry.3;
                            if let Some((retry_err, _)) =
                                parse_claude_cli_error_with_result(&output, result_event.as_ref())
                            {
                                return Err(AiError::Provider {
                                    provider: "claude_cli".to_owned(),
                                    message: retry_err,
                                });
                            }
                            effective_model = Some("sonnet".to_owned());
                        } else {
                            return Err(AiError::Provider {
                                provider: "claude_cli".to_owned(),
                                message: err_msg,
                            });
                        }
                    }

                    let raw_text = result_event
                        .as_ref()
                        .and_then(|v| {
                            v.get("result")
                                .or_else(|| v.get("text"))
                                .and_then(Value::as_str)
                                .map(ToOwned::to_owned)
                        })
                        .filter(|s| !s.is_empty())
                        .or_else(|| (!streamed_raw.is_empty()).then_some(streamed_raw))
                        .unwrap_or_else(|| extract_claude_cli_result(&output.stdout));

                    if !streamed_any_delta {
                        let visible = strip_bondsmith_tool_blocks(&raw_text);
                        if !visible.is_empty() {
                            emit(StreamEvent::Delta { text: visible });
                        }
                    }
                    Ok(raw_text)
                },
            )
        }
    }

    fn chat_codex_cli_stream<F>(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
        cancel: &Arc<AtomicBool>,
        on_event: &mut F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(StreamEvent) + Send,
    {
        #[cfg(target_os = "ios")]
        {
            let _ = (settings, messages, ctx, max_rounds, cancel, on_event);
            return Err(cli_desktop_only_error("codex_cli"));
        }
        #[cfg(not(target_os = "ios"))]
        {
            reject_cli_vision_images("codex_cli", messages)?;
            let bin_raw = settings.codex_cli_path.as_deref().unwrap_or("codex");
            let bin = find_executable(bin_raw).unwrap_or_else(|| PathBuf::from(bin_raw));
            let path_env = augmented_path_env();
            let work_dir = ensure_cli_working_dir()?;

            let configured_model = normalize_cli_model(settings.codex_cli_model.as_deref())?;
            let reported_model = configured_model
                .as_deref()
                .unwrap_or("codex-subscription")
                .to_owned();

            self.run_cli_multi_turn_stream(
                ProviderKind::CodexCli,
                &reported_model,
                messages,
                ctx,
                max_rounds,
                cancel,
                on_event,
                |prompt, emit| {
                    let mut cmd = Command::new(&bin);
                    cmd.current_dir(&work_dir).env("PATH", &path_env).args([
                        "exec",
                        "--json",
                        "--skip-git-repo-check",
                        "--ephemeral",
                        "-s",
                        "read-only",
                    ]);
                    if let Some(ref model) = configured_model {
                        cmd.arg("--model").arg(model);
                    }
                    cmd.arg("-");
                    let mut last_emitted = String::new();
                    let mut last_reasoning_emitted = String::new();
                    let mut announced_reasoning = false;
                    let output = run_command_streaming_with_cancel(
                        cmd,
                        Some(prompt.as_bytes()),
                        CLI_SUBPROCESS_TIMEOUT,
                        "codex_cli",
                        cancel,
                        |line| {
                            if let Some(r) = extract_codex_jsonl_reasoning(line)
                                && !r.is_empty()
                            {
                                if !announced_reasoning {
                                    announced_reasoning = true;
                                    emit(StreamEvent::Status {
                                        phase: "Reasoning…".to_owned(),
                                    });
                                }
                                if let Some(suffix) = r.strip_prefix(last_reasoning_emitted.as_str())
                                {
                                    if !suffix.is_empty() {
                                        emit(StreamEvent::ThinkingDelta {
                                            text: suffix.to_owned(),
                                        });
                                        last_reasoning_emitted = r;
                                    }
                                } else if !last_reasoning_emitted.starts_with(r.as_str()) {
                                    if !last_reasoning_emitted.is_empty() {
                                        emit(StreamEvent::ThinkingDelta {
                                            text: "\n".to_owned(),
                                        });
                                    }
                                    emit(StreamEvent::ThinkingDelta { text: r.clone() });
                                    last_reasoning_emitted = r;
                                }
                            }
                            if let Some(t) = extract_codex_jsonl_text(line)
                                && !t.is_empty()
                            {
                                if let Some(suffix) = t.strip_prefix(last_emitted.as_str()) {
                                    if !suffix.is_empty() {
                                        emit(StreamEvent::Delta {
                                            text: suffix.to_owned(),
                                        });
                                        last_emitted = t;
                                    }
                                } else if !last_emitted.starts_with(t.as_str()) {
                                    emit(StreamEvent::Delta { text: t.clone() });
                                    last_emitted = t;
                                }
                            }
                        },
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
    }

    fn chat_gemini_cli_stream<F>(
        &self,
        settings: &AiSettings,
        messages: &[MultimodalChatMessage],
        ctx: &mut ToolContext,
        max_rounds: usize,
        cancel: &Arc<AtomicBool>,
        on_event: &mut F,
    ) -> Result<ChatResponse, AiError>
    where
        F: FnMut(StreamEvent) + Send,
    {
        #[cfg(target_os = "ios")]
        {
            let _ = (settings, messages, ctx, max_rounds, cancel, on_event);
            return Err(cli_desktop_only_error("gemini_cli"));
        }
        #[cfg(not(target_os = "ios"))]
        {
            reject_cli_vision_images("gemini_cli", messages)?;
            let bin_raw = settings.gemini_cli_path.as_deref().unwrap_or("gemini");
            let bin = find_executable(bin_raw).unwrap_or_else(|| PathBuf::from(bin_raw));
            let path_env = augmented_path_env();
            let work_dir = ensure_cli_working_dir()?;

            let configured_model = normalize_cli_model(settings.gemini_cli_model.as_deref())?;
            let reported_model = configured_model
                .as_deref()
                .unwrap_or("gemini-subscription")
                .to_owned();

            self.run_cli_multi_turn_stream(
                ProviderKind::GeminiCli,
                &reported_model,
                messages,
                ctx,
                max_rounds,
                cancel,
                on_event,
                |prompt, emit| {
                    let run_gemini = |use_stream_json: bool,
                                      emit: &mut dyn FnMut(StreamEvent)|
                     -> Result<(Output, String, bool), AiError> {
                        let mut cmd = Command::new(&bin);
                        cmd.current_dir(&work_dir)
                            .env("PATH", &path_env)
                            .args(["--approval-mode", "plan"]);
                        if use_stream_json {
                            cmd.args(["--output-format", "stream-json"]);
                        }
                        if let Some(ref model) = configured_model {
                            cmd.arg("--model").arg(model);
                        }
                        cmd.args(["-p", prompt]);
                        let mut assembled = String::new();
                        let mut saw_json = false;
                        let mut announced_thinking = false;
                        let output = run_command_streaming_with_cancel(
                            cmd,
                            None,
                            CLI_SUBPROCESS_TIMEOUT,
                            "gemini_cli",
                            cancel,
                            |line| match parse_gemini_stream_line(line) {
                                GeminiStreamChunk::Thinking(th) => {
                                    saw_json = true;
                                    if !announced_thinking {
                                        announced_thinking = true;
                                        emit(StreamEvent::Status {
                                            phase: "Reasoning…".to_owned(),
                                        });
                                    }
                                    emit(StreamEvent::ThinkingDelta { text: th });
                                }
                                GeminiStreamChunk::Text(t) => {
                                    saw_json = true;
                                    assembled.push_str(&t);
                                    emit(StreamEvent::Delta { text: t });
                                }
                                GeminiStreamChunk::Plain(p) => {
                                    assembled.push_str(&p);
                                    emit(StreamEvent::Delta { text: p });
                                }
                                GeminiStreamChunk::Ignore => {
                                    saw_json = true;
                                }
                            },
                        )?;
                        Ok((output, assembled, saw_json))
                    };

                    let (mut output, mut assembled, mut saw_json) = run_gemini(true, emit)?;
                    if !output.status.success() {
                        let stderr_l =
                            String::from_utf8_lossy(&output.stderr).to_ascii_lowercase();
                        if stderr_l.contains("output-format")
                            || stderr_l.contains("unknown argument")
                            || stderr_l.contains("unknown option")
                        {
                            let retry = run_gemini(false, emit)?;
                            output = retry.0;
                            assembled = retry.1;
                            saw_json = retry.2;
                        }
                    }
                    if !output.status.success() {
                        return Err(AiError::Provider {
                            provider: "gemini_cli".to_owned(),
                            message: format_cli_error(&output),
                        });
                    }
                    if saw_json && !assembled.trim().is_empty() {
                        Ok(assembled.trim().to_owned())
                    } else {
                        Ok(String::from_utf8_lossy(&output.stdout).trim().to_owned())
                    }
                },
            )
        }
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

#[cfg(target_os = "ios")]
fn cli_desktop_only_error(provider: &str) -> AiError {
    AiError::Provider {
        provider: provider.to_owned(),
        message: "Subscription CLI providers are desktop-only and unavailable on iOS; configure a direct API key (Anthropic, OpenAI, Gemini) or Ollama provider instead.".to_owned(),
    }
}

/// RAII temporary `--mcp-config` file created exclusively (`O_CREAT | O_EXCL`, `0600`) inside
/// BondSmith's private config dir so concurrent calls never collide or leave stray files.
#[cfg(not(target_os = "ios"))]
struct TempMcpConfigFile {
    path: PathBuf,
}

#[cfg(not(target_os = "ios"))]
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

#[cfg(not(target_os = "ios"))]
impl Drop for TempMcpConfigFile {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.path);
    }
}

fn is_read_or_analysis_tool(name: &str) -> bool {
    matches!(
        name,
        "analyze_molecule"
            | "lookup_reagent"
            | "inspect_study"
            | "validate_structure"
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

#[cfg(not(target_os = "ios"))]
fn format_cli_error(output: &Output) -> String {
    let stderr = String::from_utf8_lossy(&output.stderr).trim().to_owned();
    if !stderr.is_empty() {
        return crate::async_stream::scrub_common_credential_patterns(&stderr);
    }
    let stdout = String::from_utf8_lossy(&output.stdout).trim().to_owned();
    if !stdout.is_empty() {
        return crate::async_stream::scrub_common_credential_patterns(&stdout);
    }
    format!("process exited with status {}", output.status)
}

#[cfg(not(target_os = "ios"))]
fn normalize_cli_model(raw: Option<&str>) -> Result<Option<String>, AiError> {
    let Some(trimmed) = raw.map(str::trim).filter(|s| !s.is_empty()) else {
        return Ok(None);
    };
    if is_cli_default_model_sentinel(trimmed) {
        return Ok(None);
    }
    validate_model_name(trimmed).map(Some)
}

#[cfg(not(target_os = "ios"))]
fn ensure_cli_working_dir() -> Result<PathBuf, AiError> {
    let dir = default_config_dir();
    fs::create_dir_all(&dir)?;
    Ok(dir)
}

#[cfg(not(target_os = "ios"))]
fn create_claude_mcp_config_file(settings: &AiSettings) -> Result<TempMcpConfigFile, AiError> {
    let cfg_json = match settings
        .mcp_binary_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(mcp_bin) => json!({
            "mcpServers": {
                "bondsmith": {
                    "command": mcp_bin,
                    "args": []
                }
            }
        }),
        None => json!({ "mcpServers": {} }),
    };
    let bytes = serde_json::to_vec(&cfg_json)?;
    TempMcpConfigFile::create_private(&bytes)
}

#[cfg(not(target_os = "ios"))]
fn strip_bondsmith_tool_blocks(raw_text: &str) -> String {
    let mut kept_lines: Vec<&str> = Vec::new();
    let mut in_tool_block = false;

    for line in raw_text.lines() {
        let trimmed = line.trim();
        if !in_tool_block {
            if let Some(rest) = trimmed.strip_prefix("```")
                && rest.trim().eq_ignore_ascii_case("bondsmith_tool")
            {
                in_tool_block = true;
                continue;
            }
            kept_lines.push(line);
        } else if trimmed == "```" {
            in_tool_block = false;
        }
    }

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
    cleaned.trim().to_owned()
}

/// Incremental filter that streams prose deltas in real time while suppressing fenced
/// ```` ```bondsmith_tool ```` blocks (even when fence markers span chunk boundaries).
#[cfg(not(target_os = "ios"))]
struct ToolFenceStreamFilter {
    in_tool_block: bool,
    pending_line: String,
    at_line_start: bool,
}

#[cfg(not(target_os = "ios"))]
impl ToolFenceStreamFilter {
    fn new() -> Self {
        Self {
            in_tool_block: false,
            pending_line: String::new(),
            at_line_start: true,
        }
    }

    fn is_tool_fence_open(line: &str) -> bool {
        let trimmed = line.trim();
        trimmed
            .strip_prefix("```")
            .is_some_and(|rest| rest.trim().eq_ignore_ascii_case("bondsmith_tool"))
    }

    fn could_still_be_tool_fence_open(line: &str) -> bool {
        let trimmed = line.trim_start();
        if trimmed.is_empty() {
            return true;
        }
        let lower = trimmed.to_ascii_lowercase();
        if "```bondsmith_tool".starts_with(&lower) {
            return true;
        }
        if let Some(rest) = lower.strip_prefix("```") {
            let after_ws = rest.trim_start();
            return after_ws.is_empty() || "bondsmith_tool".starts_with(after_ws);
        }
        false
    }

    fn push(&mut self, chunk: &str) -> Vec<String> {
        let mut out = Vec::new();
        for ch in chunk.chars() {
            if ch == '\n' {
                if self.in_tool_block {
                    if self.pending_line.trim() == "```" {
                        self.in_tool_block = false;
                    }
                    self.pending_line.clear();
                } else if self.at_line_start && Self::is_tool_fence_open(&self.pending_line) {
                    self.in_tool_block = true;
                    self.pending_line.clear();
                } else {
                    self.pending_line.push('\n');
                    out.push(std::mem::take(&mut self.pending_line));
                }
                self.at_line_start = true;
            } else {
                self.pending_line.push(ch);
                if !self.in_tool_block
                    && (!self.at_line_start || !Self::could_still_be_tool_fence_open(&self.pending_line))
                {
                    out.push(std::mem::take(&mut self.pending_line));
                    self.at_line_start = false;
                }
            }
        }
        out
    }

    fn finish(&mut self) -> Option<String> {
        if self.in_tool_block {
            self.pending_line.clear();
            return None;
        }
        if self.pending_line.is_empty()
            || (self.at_line_start && Self::is_tool_fence_open(&self.pending_line))
        {
            self.pending_line.clear();
            return None;
        }
        Some(std::mem::take(&mut self.pending_line))
    }
}

#[cfg(not(target_os = "ios"))]
fn build_claude_cli_command(
    bin: &Path,
    path_env: &std::ffi::OsStr,
    work_dir: &Path,
    prompt: &str,
    model_override: Option<&str>,
    temp_mcp_guard: &TempMcpConfigFile,
    stream_json: bool,
) -> Command {
    let mut cmd = Command::new(bin);
    cmd.current_dir(work_dir).env("PATH", path_env).args([
        "-p",
        prompt,
        "--output-format",
        if stream_json { "stream-json" } else { "json" },
        "--no-session-persistence",
        "--tools",
        "",
    ]);
    if stream_json {
        cmd.args(["--verbose", "--include-partial-messages"]);
    }
    if let Some(model) = model_override {
        cmd.arg("--model").arg(model);
    }
    cmd.arg("--strict-mcp-config")
        .arg("--mcp-config")
        .arg(temp_mcp_guard.path());
    cmd
}

/// Parses a `claude --output-format json` or `stream-json` result and detects both non-zero exit
/// codes and JSON-level `"is_error": true` responses (returning `(clean_message, is_model_404)`).
#[cfg(not(target_os = "ios"))]
fn parse_claude_cli_error(output: &Output) -> Option<(String, bool)> {
    parse_claude_cli_error_with_result(output, None)
}

#[cfg(not(target_os = "ios"))]
fn parse_claude_cli_error_with_result(
    output: &Output,
    result_event: Option<&Value>,
) -> Option<(String, bool)> {
    let parsed_stdout;
    let json_val = match result_event {
        Some(v) => Some(v),
        None => {
            let stdout = String::from_utf8_lossy(&output.stdout);
            parsed_stdout = serde_json::from_str::<Value>(stdout.trim()).ok();
            parsed_stdout.as_ref()
        }
    };
    if let Some(v) = json_val {
        let is_err = v.get("is_error").and_then(Value::as_bool).unwrap_or(false);
        if is_err || !output.status.success() {
            let api_status = v.get("api_error_status").and_then(Value::as_u64);
            let api_type = v.get("api_error_type").and_then(Value::as_str).unwrap_or("");
            let raw_msg = v
                .get("result")
                .or_else(|| v.get("error").and_then(|e| e.get("message")))
                .or_else(|| v.get("error"))
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned)
                .unwrap_or_else(|| format_cli_error(output));
            let lower = raw_msg.to_ascii_lowercase();
            let is_model_404 = api_status == Some(404)
                || api_type == "not_found_error"
                || (lower.contains("selected model")
                    && (lower.contains("not exist") || lower.contains("not have access")));
            let msg = if is_model_404 {
                format!(
                    "{raw_msg} Tip: pick 'sonnet', 'opus', or 'haiku' in AI & MCP → Providers."
                )
            } else {
                raw_msg
            };
            return Some((msg, is_model_404));
        }
        return None;
    }
    if !output.status.success() {
        let msg = format_cli_error(output);
        let lower = msg.to_ascii_lowercase();
        let is_model_404 = lower.contains("not_found_error")
            || (lower.contains("selected model") && lower.contains("not exist"));
        return Some((msg, is_model_404));
    }
    None
}

#[cfg(not(target_os = "ios"))]
fn extract_claude_cli_result(stdout_bytes: &[u8]) -> String {
    let stdout = String::from_utf8_lossy(stdout_bytes);
    serde_json::from_str::<Value>(stdout.trim())
        .ok()
        .and_then(|v| {
            v.get("result")
                .or_else(|| v.get("text"))
                .and_then(Value::as_str)
                .map(ToOwned::to_owned)
        })
        .unwrap_or_else(|| stdout.trim().to_owned())
}

/// Runs a CLI subprocess with a strict wall-clock timeout while draining stdout, stderr,
/// and optional stdin on background threads to prevent pipe-buffer deadlocks.
#[cfg(not(target_os = "ios"))]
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
    configure_child_process_group(&mut cmd);

    let mut child = cmd.spawn().map_err(|e| AiError::Provider {
        provider: provider.to_owned(),
        message: format!("failed to launch `{program}`: {e}"),
    })?;

    let stdout_handle = child.stdout.take().map(|mut pipe| {
        thread::spawn(move || {
            const MAX_CLI_STDOUT_BYTES: u64 = 16 * 1024 * 1024;
            let mut buf = Vec::new();
            let _ = (&mut pipe)
                .take(MAX_CLI_STDOUT_BYTES + 1)
                .read_to_end(&mut buf);
            let truncated = buf.len() as u64 > MAX_CLI_STDOUT_BYTES;
            if truncated {
                buf.truncate(MAX_CLI_STDOUT_BYTES as usize);
                let _ = std::io::copy(&mut pipe, &mut std::io::sink());
            }
            (buf, truncated)
        })
    });
    let stderr_handle = child.stderr.take().map(|mut pipe| {
        thread::spawn(move || {
            const MAX_CLI_STDERR_BYTES: u64 = 256 * 1024;
            let mut buf = Vec::new();
            let _ = (&mut pipe).take(MAX_CLI_STDERR_BYTES).read_to_end(&mut buf);
            // Drain any excess stderr to sink so the child process never blocks on a full pipe.
            let _ = std::io::copy(&mut pipe, &mut std::io::sink());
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
                    kill_child_process_group(&mut child);
                    return Err(cli_timeout_error(provider, timeout));
                }
                let remaining = deadline.saturating_duration_since(now);
                thread::sleep(poll_interval.min(remaining));
                poll_interval = (poll_interval * 2).min(Duration::from_millis(50));
            }
            Err(e) => {
                kill_child_process_group(&mut child);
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
    let (stdout, stdout_truncated) = stdout_handle
        .and_then(|h| h.join().ok())
        .unwrap_or_default();
    let stderr = stderr_handle
        .and_then(|h| h.join().ok())
        .unwrap_or_default();
    if stdout_truncated {
        return Err(AiError::Provider {
            provider: provider.to_owned(),
            message: format!("`{program}` stdout exceeded 16 MiB safety limit"),
        });
    }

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

fn append_live_context_prompts(
    parts: &mut Vec<String>,
    ctx: &ToolContext,
    has_images: bool,
) {
    if has_images {
        parts.push(VISION_SCENE_GUIDANCE.to_owned());
    }
    if let Some(ref summary) = ctx.active_study_summary {
        parts.push(format_active_study_context(summary));
    }
    if let Some(topo) = ctx.resolved_atom_topology() {
        parts.push(format!("[Live Canvas Atom Topology]\n{topo}"));
    }
    if !ctx.live_selection_ids.is_empty() {
        parts.push(format!(
            "[Live Canvas Selection IDs]\n{}",
            ctx.live_selection_ids.join(", ")
        ));
    }
    if !ctx.live_warnings.is_empty() {
        parts.push(format!(
            "[Live Canvas Structure Validation Warnings]\n{}\nGive crisp, chemist-grade explanations of flagged valence, formal-charge, stereochemistry/wedge orientation, tautomerism, aromaticity, or 2D geometry issues; call `validate_structure` to re-check, and repair on canvas via `build_reaction_scheme` or `style_and_annotate_scene` when asked.",
            format_structure_warnings_summary(&ctx.live_warnings)
        ));
    }
    if let Some(ref nmr) = ctx.live_nmr_snapshot {
        parts.push(format!(
            "[Live On-Screen 1D NMR Spectrum]\nNucleus: {} | {:.1} MHz | Solvent: {} | Points: {} | PH0: {:.1}° | PH1: {:.1}° | Manual Shift Delta: {:.4} ppm | Baseline Applied: {}{}\nCall `process_bruker_1d_nmr` (with no `bruker_path`), `check_nmr_structure_consistency`, or `draft_experimental_section` to analyze this exact user-phased spectrum.",
            nmr.nucleus,
            nmr.spectrometer_mhz,
            nmr.solvent,
            nmr.intensity.len(),
            nmr.ph0_deg,
            nmr.ph1_deg,
            nmr.manual_shift_delta_ppm,
            nmr.baseline_applied,
            nmr.experiment_title
                .as_deref()
                .map(|t| format!(" | Title: {t}"))
                .unwrap_or_default()
        ));
    }
}

fn messages_with_ctx_images(
    messages: &[ChatMessage],
    ctx_images: &[ImageAttachment],
) -> Vec<MultimodalChatMessage> {
    let mut out: Vec<MultimodalChatMessage> = messages.iter().map(Into::into).collect();
    if !ctx_images.is_empty() {
        if let Some(last_user) = out.iter_mut().rev().find(|m| m.role == ChatRole::User) {
            last_user.images.extend(ctx_images.iter().cloned());
        } else {
            out.push(MultimodalChatMessage {
                role: ChatRole::User,
                content: String::new(),
                images: ctx_images.to_vec(),
            });
        }
    }
    out
}

fn validate_all_message_images(
    messages: &[MultimodalChatMessage],
) -> Result<Vec<MultimodalChatMessage>, AiError> {
    let mut total_images: usize = 0;
    let mut total_decoded_bytes: usize = 0;
    let mut normalized = Vec::with_capacity(messages.len());

    for m in messages {
        let mut clean_images = Vec::with_capacity(m.images.len());
        for img in &m.images {
            total_images += 1;
            if total_images > MAX_IMAGES_PER_REQUEST {
                return Err(AiError::InvalidArgs {
                    tool: "image_attachment".to_owned(),
                    message: format!(
                        "too many image attachments in one request (max {MAX_IMAGES_PER_REQUEST})"
                    ),
                });
            }
            let (mime, cleaned, decoded_len) = img.validate()?;
            total_decoded_bytes = total_decoded_bytes.saturating_add(decoded_len);
            if total_decoded_bytes > MAX_TOTAL_IMAGE_DECODED_BYTES {
                return Err(AiError::InvalidArgs {
                    tool: "image_attachment".to_owned(),
                    message: format!(
                        "combined decoded image attachments ({total_decoded_bytes} bytes) exceed 24 MiB request limit ({MAX_TOTAL_IMAGE_DECODED_BYTES} bytes)"
                    ),
                });
            }
            clean_images.push(ImageAttachment {
                mime_type: mime,
                base64_data: cleaned,
            });
        }
        normalized.push(MultimodalChatMessage {
            role: m.role,
            content: m.content.clone(),
            images: clean_images,
        });
    }
    Ok(normalized)
}

fn format_anthropic_content(text: &str, images: &[ImageAttachment]) -> Value {
    if images.is_empty() {
        return Value::String(text.to_owned());
    }
    let mut blocks = Vec::with_capacity(images.len() + 1);
    for img in images {
        blocks.push(json!({
            "type": "image",
            "source": {
                "type": "base64",
                "media_type": img.mime_type,
                "data": img.base64_data,
            }
        }));
    }
    if !text.is_empty() {
        blocks.push(json!({ "type": "text", "text": text }));
    }
    Value::Array(blocks)
}

fn format_openai_content(text: &str, images: &[ImageAttachment]) -> Value {
    if images.is_empty() {
        return Value::String(text.to_owned());
    }
    let mut parts = Vec::with_capacity(images.len() + 1);
    if !text.is_empty() {
        parts.push(json!({ "type": "text", "text": text }));
    }
    for img in images {
        parts.push(json!({
            "type": "image_url",
            "image_url": {
                "url": format!("data:{};base64,{}", img.mime_type, img.base64_data)
            }
        }));
    }
    Value::Array(parts)
}

fn format_gemini_parts(text: &str, images: &[ImageAttachment]) -> Value {
    let mut parts = Vec::with_capacity(images.len() + 1);
    if !text.is_empty() || images.is_empty() {
        parts.push(json!({ "text": text }));
    }
    for img in images {
        parts.push(json!({
            "inlineData": {
                "mimeType": img.mime_type,
                "data": img.base64_data,
            }
        }));
    }
    Value::Array(parts)
}

fn format_ollama_message(m: &MultimodalChatMessage) -> Value {
    let role = match m.role {
        ChatRole::System => "system",
        ChatRole::User => "user",
        ChatRole::Assistant => "assistant",
    };
    if m.images.is_empty() {
        json!({ "role": role, "content": m.content })
    } else {
        let imgs: Vec<&str> = m.images.iter().map(|img| img.base64_data.as_str()).collect();
        json!({
            "role": role,
            "content": m.content,
            "images": imgs,
        })
    }
}

type AlternatingTurn = (ChatRole, String, Vec<ImageAttachment>);

/// Drops leading `Assistant` turns and merges consecutive same-role turns so Anthropic and Gemini
/// strict user/assistant alternation rules never fail with HTTP 400 after prior error turns.
fn sanitize_alternating_history_mm(
    messages: &[MultimodalChatMessage],
) -> (Vec<String>, Vec<AlternatingTurn>) {
    let mut system_parts = Vec::new();
    let mut turns: Vec<(ChatRole, String, Vec<ImageAttachment>)> = Vec::new();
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
                if let Some((last_role, last_text, last_imgs)) = turns.last_mut()
                    && *last_role == m.role
                {
                    if !last_text.is_empty() && !m.content.is_empty() {
                        last_text.push_str("\n\n");
                    }
                    last_text.push_str(&m.content);
                    last_imgs.extend(m.images.iter().cloned());
                } else {
                    turns.push((m.role, m.content.clone(), m.images.clone()));
                }
            }
        }
    }
    (system_parts, turns)
}

/// Convenience free function running [`AiClient::chat_stream`] with a fresh client.
pub fn chat_stream<F>(
    settings: &AiSettings,
    messages: &[ChatMessage],
    ctx: &mut ToolContext,
    cancel: Arc<AtomicBool>,
    on_event: F,
) -> Result<ChatResponse, AiError>
where
    F: FnMut(StreamEvent) + Send,
{
    AiClient::new().chat_stream(settings, messages, ctx, cancel, on_event)
}

/// Discovers live or curated models for the active provider configured in `settings`.
///
/// - `OllamaLocal`: queries `GET /api/tags`
/// - `OpenAiCompatibleApi`: queries `GET /v1/models` (or normalized base + `/models`)
/// - `AnthropicApi`: queries `GET /v1/models` when authenticated, falling back to curated Anthropic models
/// - `GeminiApi`: queries `GET /v1beta/models` (using `x-goog-api-key` header) when authenticated, falling back to curated Gemini models
/// - Subscription CLIs: returns curated subscription CLI model entries
pub fn list_models(settings: &AiSettings) -> Result<Vec<ModelInfo>, AiError> {
    let endpoint = match settings.active_provider {
        ProviderKind::OllamaLocal => Some(settings.ollama_base_url.as_str()),
        _ => None,
    };
    crate::tools::enforce_privacy_egress(settings.active_provider, endpoint, None)?;
    let timeout = Duration::from_secs(5);

    match settings.active_provider {
        ProviderKind::OllamaLocal => {
            let (base, is_loopback) = resolve_ollama_base_url_with_loopback(settings)?;
            let client = build_blocking_http_client(timeout, is_loopback)?;
            let url = format!("{base}/api/tags");
            let resp = client
                .get(&url)
                .send()
                .map_err(format_http_transport_error)?;
            let status = resp.status();
            if !status.is_success() {
                return Err(AiError::Provider {
                    provider: "ollama".to_owned(),
                    message: format_http_status_error(status, "from /api/tags"),
                });
            }
            let payload =
                read_bounded_json(resp, MAX_TOTAL_STREAM_BYTES, "Ollama /api/tags response")?;
            let models = payload
                .get("models")
                .and_then(Value::as_array)
                .map(|arr| {
                    arr.iter()
                        .filter_map(|m| m.get("name").and_then(Value::as_str))
                        .map(|id| ModelInfo {
                            id: id.to_owned(),
                            label: id.to_owned(),
                            supports_vision: infer_vision_support(id),
                            local: true,
                        })
                        .collect()
                })
                .unwrap_or_default();
            Ok(models)
        }
        ProviderKind::OpenAiCompatibleApi => {
            let (normalized_base, is_loopback) =
                normalize_openai_base_url(&settings.openai_base_url)?;
            let api_key = settings.resolve_openai_key();
            if api_key.is_none() && !is_loopback {
                return Err(AiError::Config(
                    "OpenAI-compatible API key not configured (set in settings or OPENAI_API_KEY)"
                        .to_owned(),
                ));
            }
            let client = build_blocking_http_client(timeout, is_loopback)?;
            let url = format!("{normalized_base}/models");
            let mut req = client.get(&url);
            if let Some(ref key) = api_key {
                req = req.bearer_auth(key);
            }
            let resp = req
                .send()
                .map_err(format_http_transport_error)?;
            let status = resp.status();
            if !status.is_success() {
                return Err(AiError::Provider {
                    provider: "openai_compatible".to_owned(),
                    message: format_http_status_error(status, "from /models"),
                });
            }
            let payload =
                read_bounded_json(resp, MAX_TOTAL_STREAM_BYTES, "OpenAI /models response")?;
            let mut models: Vec<ModelInfo> = payload
                .get("data")
                .and_then(Value::as_array)
                .map(|arr| {
                    arr.iter()
                        .filter_map(|m| m.get("id").and_then(Value::as_str))
                        .map(|id| ModelInfo {
                            id: id.to_owned(),
                            label: id.to_owned(),
                            supports_vision: infer_vision_support(id),
                            local: is_loopback,
                        })
                        .collect()
                })
                .unwrap_or_default();
            models.sort_by(|a, b| a.id.cmp(&b.id));
            Ok(models)
        }
        ProviderKind::AnthropicApi => {
            let (base, is_loopback) = resolve_anthropic_base_url_with_loopback(settings)?;
            if let Some(api_key) = settings.resolve_anthropic_key() {
                let client = build_blocking_http_client(timeout, is_loopback)?;
                let url = format!("{base}/v1/models");
                if let Ok(resp) = client
                    .get(&url)
                    .header("x-api-key", &api_key)
                    .header("anthropic-version", "2023-06-01")
                    .send()
                    && resp.status().is_success()
                    && let Ok(payload) = read_bounded_json(
                        resp,
                        MAX_TOTAL_STREAM_BYTES,
                        "Anthropic /v1/models response",
                    )
                    && let Some(arr) = payload.get("data").and_then(Value::as_array)
                {
                    let live: Vec<ModelInfo> = arr
                        .iter()
                        .filter_map(|m| {
                            let id = m.get("id").and_then(Value::as_str)?;
                            let label = m
                                .get("display_name")
                                .and_then(Value::as_str)
                                .unwrap_or(id);
                            Some(ModelInfo {
                                id: id.to_owned(),
                                label: label.to_owned(),
                                supports_vision: true,
                                local: false,
                            })
                        })
                        .collect();
                    if !live.is_empty() {
                        return Ok(live);
                    }
                }
            }
            Ok(curated_anthropic_models())
        }
        ProviderKind::GeminiApi => {
            let (base, is_loopback) = resolve_gemini_base_url_with_loopback(settings)?;
            if let Some(api_key) = settings.resolve_gemini_key() {
                let client = build_blocking_http_client(timeout, is_loopback)?;
                let url = format!("{base}/v1beta/models");
                if let Ok(resp) = client
                    .get(&url)
                    .header("x-goog-api-key", &api_key)
                    .send()
                    && resp.status().is_success()
                    && let Ok(payload) = read_bounded_json(
                        resp,
                        MAX_TOTAL_STREAM_BYTES,
                        "Gemini /v1beta/models response",
                    )
                {
                    let live = parse_gemini_models_response(&payload);
                    if !live.is_empty() {
                        return Ok(live);
                    }
                }
            }
            Ok(curated_gemini_models())
        }
        ProviderKind::ClaudeCli => Ok(curated_claude_cli_models()),
        ProviderKind::CodexCli => Ok(curated_codex_cli_models()),
        ProviderKind::GeminiCli => Ok(curated_gemini_cli_models()),
    }
}

/// Tests connectivity and authentication for the active provider in `settings`.
///
/// - Subscription CLIs: runs `<cli> --version` with a 5s timeout
/// - Ollama: probes `/api/tags` (and `/api/version` for detected version)
/// - OpenAI-compatible / Anthropic / Gemini: lightweight authenticated models probe
#[must_use]
pub fn test_connection(settings: &AiSettings) -> ConnectionTestResult {
    let started = Instant::now();
    let elapsed_ms = |t: Instant| t.elapsed().as_millis() as u64;
    let endpoint = match settings.active_provider {
        ProviderKind::OllamaLocal => Some(settings.ollama_base_url.as_str()),
        _ => None,
    };
    if let Err(err) =
        crate::tools::enforce_privacy_egress(settings.active_provider, endpoint, None)
    {
        return ConnectionTestResult {
            ok: false,
            latency_ms: elapsed_ms(started),
            summary: err.to_string(),
            detected_version: None,
            models: Vec::new(),
        };
    }

    match settings.active_provider {
        ProviderKind::ClaudeCli | ProviderKind::CodexCli | ProviderKind::GeminiCli => {
            #[cfg(target_os = "ios")]
            {
                ConnectionTestResult {
                    ok: false,
                    latency_ms: elapsed_ms(started),
                    summary: format!(
                        "{} is desktop-only and unavailable on iOS; use a direct API key or Ollama provider instead.",
                        settings.active_provider.display_name()
                    ),
                    detected_version: None,
                    models: Vec::new(),
                }
            }
            #[cfg(not(target_os = "ios"))]
            {
                let (default_bin, override_bin, provider_tag) = match settings.active_provider {
                    ProviderKind::ClaudeCli => ("claude", settings.claude_cli_path.as_deref(), "claude_cli"),
                    ProviderKind::CodexCli => ("codex", settings.codex_cli_path.as_deref(), "codex_cli"),
                    ProviderKind::GeminiCli => ("gemini", settings.gemini_cli_path.as_deref(), "gemini_cli"),
                    _ => unreachable!(),
                };
                let bin_query = override_bin.unwrap_or(default_bin);
                let Some(bin) = find_executable(bin_query) else {
                    return ConnectionTestResult {
                        ok: false,
                        latency_ms: elapsed_ms(started),
                        summary: format!("CLI executable `{bin_query}` not found on PATH"),
                        detected_version: None,
                        models: Vec::new(),
                    };
                };
                let mut cmd = Command::new(&bin);
                if let Ok(work_dir) = ensure_cli_working_dir() {
                    cmd.current_dir(work_dir);
                }
                cmd.env("PATH", augmented_path_env()).arg("--version");
                match run_command_with_timeout(cmd, None, Duration::from_secs(5), provider_tag) {
                    Ok(out) if out.status.success() => {
                        let combined = format!(
                            "{}\n{}",
                            String::from_utf8_lossy(&out.stdout),
                            String::from_utf8_lossy(&out.stderr)
                        );
                        let ver = combined
                            .lines()
                            .map(str::trim)
                            .find(|l| !l.is_empty())
                            .map(ToOwned::to_owned);
                        let models = list_models(settings).unwrap_or_default();
                        ConnectionTestResult {
                            ok: true,
                            latency_ms: elapsed_ms(started),
                            summary: format!(
                                "{} reachable ({})",
                                settings.active_provider.display_name(),
                                ver.as_deref().unwrap_or("version unknown")
                            ),
                            detected_version: ver,
                            models,
                        }
                    }
                    Ok(out) => ConnectionTestResult {
                        ok: false,
                        latency_ms: elapsed_ms(started),
                        summary: format!(
                            "`{}` --version failed: {}",
                            bin.display(),
                            format_cli_error(&out)
                        ),
                        detected_version: None,
                        models: Vec::new(),
                    },
                    Err(e) => ConnectionTestResult {
                        ok: false,
                        latency_ms: elapsed_ms(started),
                        summary: e.to_string(),
                        detected_version: None,
                        models: Vec::new(),
                    },
                }
            }
        }
        ProviderKind::OllamaLocal => {
            let (base, is_loopback) = match resolve_ollama_base_url_with_loopback(settings) {
                Ok(pair) => pair,
                Err(e) => {
                    return ConnectionTestResult {
                        ok: false,
                        latency_ms: elapsed_ms(started),
                        summary: e.to_string(),
                        detected_version: None,
                        models: Vec::new(),
                    };
                }
            };
            let client = match build_blocking_http_client(Duration::from_secs(4), is_loopback) {
                Ok(c) => c,
                Err(e) => {
                    return ConnectionTestResult {
                        ok: false,
                        latency_ms: elapsed_ms(started),
                        summary: e.to_string(),
                        detected_version: None,
                        models: Vec::new(),
                    };
                }
            };
            let version = client
                .get(format!("{base}/api/version"))
                .send()
                .ok()
                .filter(|r| r.status().is_success())
                .and_then(|r| {
                    read_bounded_json(r, MAX_TOTAL_STREAM_BYTES, "Ollama /api/version response").ok()
                })
                .and_then(|v| v.get("version").and_then(Value::as_str).map(ToOwned::to_owned));

            match list_models(settings) {
                Ok(models) => ConnectionTestResult {
                    ok: true,
                    latency_ms: elapsed_ms(started),
                    summary: format!(
                        "Ollama reachable at {base} ({} model(s))",
                        models.len()
                    ),
                    detected_version: version,
                    models,
                },
                Err(e) => ConnectionTestResult {
                    ok: false,
                    latency_ms: elapsed_ms(started),
                    summary: format!("Ollama unreachable at {base}: {e}"),
                    detected_version: version,
                    models: Vec::new(),
                },
            }
        }
        ProviderKind::OpenAiCompatibleApi => {
            let display_base = normalize_openai_base_url(&settings.openai_base_url)
                .map(|(b, _)| b)
                .unwrap_or_else(|_| "OpenAI-compatible endpoint".to_owned());
            match list_models(settings) {
                Ok(models) => ConnectionTestResult {
                    ok: true,
                    latency_ms: elapsed_ms(started),
                    summary: format!("Connected to {display_base} ({} model(s))", models.len()),
                    detected_version: None,
                    models,
                },
                Err(e) => ConnectionTestResult {
                    ok: false,
                    latency_ms: elapsed_ms(started),
                    summary: e.to_string(),
                    detected_version: None,
                    models: Vec::new(),
                },
            }
        }
        ProviderKind::AnthropicApi => {
            let (base, is_loopback) = match resolve_anthropic_base_url_with_loopback(settings) {
                Ok(pair) => pair,
                Err(e) => {
                    return ConnectionTestResult {
                        ok: false,
                        latency_ms: elapsed_ms(started),
                        summary: e.to_string(),
                        detected_version: None,
                        models: curated_anthropic_models(),
                    };
                }
            };
            let Some(api_key) = settings.resolve_anthropic_key() else {
                return ConnectionTestResult {
                    ok: false,
                    latency_ms: elapsed_ms(started),
                    summary: "Anthropic API key not configured".to_owned(),
                    detected_version: None,
                    models: curated_anthropic_models(),
                };
            };
            let client = match build_blocking_http_client(Duration::from_secs(5), is_loopback) {
                Ok(c) => c,
                Err(e) => {
                    return ConnectionTestResult {
                        ok: false,
                        latency_ms: elapsed_ms(started),
                        summary: e.to_string(),
                        detected_version: None,
                        models: curated_anthropic_models(),
                    };
                }
            };
            match client
                .get(format!("{base}/v1/models"))
                .header("x-api-key", &api_key)
                .header("anthropic-version", "2023-06-01")
                .send()
            {
                Ok(resp) if resp.status().is_success() => {
                    let models = read_bounded_json(
                        resp,
                        MAX_TOTAL_STREAM_BYTES,
                        "Anthropic /v1/models response",
                    )
                    .ok()
                    .and_then(|v| v.get("data").and_then(Value::as_array).cloned())
                    .map(|arr| {
                        arr.iter()
                            .filter_map(|m| {
                                let id = m.get("id").and_then(Value::as_str)?;
                                let label = m
                                    .get("display_name")
                                    .and_then(Value::as_str)
                                    .unwrap_or(id);
                                Some(ModelInfo {
                                    id: id.to_owned(),
                                    label: label.to_owned(),
                                    supports_vision: true,
                                    local: false,
                                })
                            })
                            .collect::<Vec<_>>()
                    })
                    .filter(|v| !v.is_empty())
                    .unwrap_or_else(curated_anthropic_models);
                    ConnectionTestResult {
                        ok: true,
                        latency_ms: elapsed_ms(started),
                        summary: format!("Anthropic API authenticated ({} model(s))", models.len()),
                        detected_version: None,
                        models,
                    }
                }
                Ok(resp) => ConnectionTestResult {
                    ok: false,
                    latency_ms: elapsed_ms(started),
                    summary: format!(
                        "Anthropic API probe failed: {}",
                        format_http_status_error(resp.status(), "")
                    ),
                    detected_version: None,
                    models: curated_anthropic_models(),
                },
                Err(e) => ConnectionTestResult {
                    ok: false,
                    latency_ms: elapsed_ms(started),
                    summary: format!(
                        "Anthropic API probe error: {}",
                        format_http_transport_message(&e)
                    ),
                    detected_version: None,
                    models: curated_anthropic_models(),
                },
            }
        }
        ProviderKind::GeminiApi => {
            let (base, is_loopback) = match resolve_gemini_base_url_with_loopback(settings) {
                Ok(pair) => pair,
                Err(e) => {
                    return ConnectionTestResult {
                        ok: false,
                        latency_ms: elapsed_ms(started),
                        summary: e.to_string(),
                        detected_version: None,
                        models: curated_gemini_models(),
                    };
                }
            };
            let Some(api_key) = settings.resolve_gemini_key() else {
                return ConnectionTestResult {
                    ok: false,
                    latency_ms: elapsed_ms(started),
                    summary: "Gemini API key not configured".to_owned(),
                    detected_version: None,
                    models: curated_gemini_models(),
                };
            };
            let client = match build_blocking_http_client(Duration::from_secs(5), is_loopback) {
                Ok(c) => c,
                Err(e) => {
                    return ConnectionTestResult {
                        ok: false,
                        latency_ms: elapsed_ms(started),
                        summary: e.to_string(),
                        detected_version: None,
                        models: curated_gemini_models(),
                    };
                }
            };
            match client
                .get(format!("{base}/v1beta/models"))
                .header("x-goog-api-key", &api_key)
                .send()
            {
                Ok(resp) if resp.status().is_success() => {
                    let models = read_bounded_json(
                        resp,
                        MAX_TOTAL_STREAM_BYTES,
                        "Gemini /v1beta/models response",
                    )
                    .ok()
                    .map(|payload| parse_gemini_models_response(&payload))
                    .filter(|v| !v.is_empty())
                    .unwrap_or_else(curated_gemini_models);
                    ConnectionTestResult {
                        ok: true,
                        latency_ms: elapsed_ms(started),
                        summary: format!("Gemini API authenticated ({} model(s))", models.len()),
                        detected_version: None,
                        models,
                    }
                }
                Ok(resp) => ConnectionTestResult {
                    ok: false,
                    latency_ms: elapsed_ms(started),
                    summary: format!(
                        "Gemini API probe failed: {}",
                        format_http_status_error(resp.status(), "")
                    ),
                    detected_version: None,
                    models: curated_gemini_models(),
                },
                Err(e) => ConnectionTestResult {
                    ok: false,
                    latency_ms: elapsed_ms(started),
                    summary: format!(
                        "Gemini API probe error: {}",
                        format_http_transport_message(&e)
                    ),
                    detected_version: None,
                    models: curated_gemini_models(),
                },
            }
        }
    }
}

fn curated_claude_cli_models() -> Vec<ModelInfo> {
    [
        ("claude-sonnet-5-5", "Claude Sonnet 5.5 (Recommended)"),
        ("claude-opus-5-5", "Claude Opus 5.5 (5.5 Flagship)"),
        ("claude-haiku-5-5", "Claude Haiku 5.5 (5.5 Fast)"),
        ("claude-fable-5-2", "Claude Fable 5.2"),
        ("claude-mythos-5-2[1m]", "Claude Mythos 5.2 (1M)"),
        ("claude-opus-5-6", "Claude Opus 5.6"),
        ("claude-sonnet-5-6", "Claude Sonnet 5.6"),
        ("claude-opus-4-6", "Claude Opus 4.6"),
        ("claude-sonnet-4-6", "Claude Sonnet 4.6"),
        ("sonnet", "Claude Sonnet (latest alias)"),
        ("opus", "Claude Opus (latest alias)"),
        ("haiku", "Claude Haiku (latest alias)"),
        ("claude-subscription", "CLI default (~/.claude/settings.json)"),
    ]
    .into_iter()
    .map(|(id, label)| ModelInfo {
        id: id.to_owned(),
        label: label.to_owned(),
        supports_vision: false,
        local: false,
    })
    .collect()
}

fn curated_codex_cli_models() -> Vec<ModelInfo> {
    [
        ("gpt-6.3-astra", "GPT-6.3 Astra (Flagship)"),
        ("gpt-6.2-astra", "GPT-6.2 Astra"),
        ("gpt-6.2-sol", "GPT-6.2 Sol"),
        ("gpt-6.1-terra", "GPT-6.1 Terra"),
        ("gpt-6.1-sol", "GPT-6.1 Sol"),
        ("gpt-6-astra", "GPT-6 Astra"),
        ("gpt-6-sol", "GPT-6 Sol"),
        ("gpt-6-luna", "GPT-6 Luna"),
        ("gpt-5.4", "GPT-5.4"),
        ("gpt-5.4-mini", "GPT-5.4 Mini"),
        ("gpt-5.3-codex", "GPT-5.3 Codex"),
        ("codex-subscription", "CLI default (~/.codex/config.toml)"),
    ]
    .into_iter()
    .map(|(id, label)| ModelInfo {
        id: id.to_owned(),
        label: label.to_owned(),
        supports_vision: false,
        local: false,
    })
    .collect()
}

fn curated_gemini_cli_models() -> Vec<ModelInfo> {
    [
        ("gemini-4-neon", "Gemini 4 Neon"),
        ("gemini-4-carbon", "Gemini 4 Carbon"),
        ("gemini-3.8-flash", "Gemini 3.8 Flash"),
        ("gemini-3.1-pro-preview", "Gemini 3.1 Pro Preview"),
        ("gemini-3.5-flash-lite", "Gemini 3.5 Flash-Lite"),
        ("gemini-2.5-pro", "Gemini 2.5 Pro"),
        ("gemini-2.5-flash", "Gemini 2.5 Flash"),
        ("gemini-subscription", "CLI default (~/.gemini/settings.json)"),
    ]
    .into_iter()
    .map(|(id, label)| ModelInfo {
        id: id.to_owned(),
        label: label.to_owned(),
        supports_vision: false,
        local: false,
    })
    .collect()
}

fn curated_anthropic_models() -> Vec<ModelInfo> {
    [
        ("claude-sonnet-5-5", "Claude Sonnet 5.5 (Recommended)"),
        ("claude-opus-5-5", "Claude Opus 5.5 (5.5 Flagship)"),
        ("claude-haiku-5-5", "Claude Haiku 5.5 (5.5 Fast)"),
        ("claude-fable-5-2", "Claude Fable 5.2"),
        ("claude-mythos-5-2[1m]", "Claude Mythos 5.2 (1M)"),
        ("claude-opus-5-6", "Claude Opus 5.6"),
        ("claude-sonnet-5-6", "Claude Sonnet 5.6"),
        ("claude-opus-4-6", "Claude Opus 4.6"),
        ("claude-sonnet-4-6", "Claude Sonnet 4.6"),
    ]
    .into_iter()
    .map(|(id, label)| ModelInfo {
        id: id.to_owned(),
        label: label.to_owned(),
        supports_vision: true,
        local: false,
    })
    .collect()
}

fn parse_gemini_models_response(payload: &Value) -> Vec<ModelInfo> {
    let Some(arr) = payload.get("models").and_then(Value::as_array) else {
        return Vec::new();
    };
    arr.iter()
        .filter(|m| {
            m.get("supportedGenerationMethods")
                .and_then(Value::as_array)
                .is_some_and(|methods| {
                    methods
                        .iter()
                        .any(|v| v.as_str() == Some("generateContent"))
                })
        })
        .filter_map(|m| {
            let raw_name = m.get("name").and_then(Value::as_str)?;
            let id = raw_name.strip_prefix("models/").unwrap_or(raw_name);
            let label = m
                .get("displayName")
                .and_then(Value::as_str)
                .unwrap_or(id);
            Some(ModelInfo {
                id: id.to_owned(),
                label: label.to_owned(),
                supports_vision: true,
                local: false,
            })
        })
        .collect()
}

fn curated_gemini_models() -> Vec<ModelInfo> {
    [
        ("gemini-4-neon", "Gemini 4 Neon"),
        ("gemini-4-carbon", "Gemini 4 Carbon"),
        ("gemini-3.8-flash", "Gemini 3.8 Flash"),
        ("gemini-3.1-pro-preview", "Gemini 3.1 Pro Preview"),
        ("gemini-3.5-flash-lite", "Gemini 3.5 Flash-Lite"),
        ("gemini-2.5-pro", "Gemini 2.5 Pro"),
        ("gemini-2.5-flash", "Gemini 2.5 Flash"),
        ("gemini-2.5-flash-lite", "Gemini 2.5 Flash-Lite"),
    ]
    .into_iter()
    .map(|(id, label)| ModelInfo {
        id: id.to_owned(),
        label: label.to_owned(),
        supports_vision: true,
        local: false,
    })
    .collect()
}

/// Infers whether a model identifier supports multimodal image input.
#[must_use]
pub fn infer_vision_support(model_id: &str) -> bool {
    let lower = model_id.to_ascii_lowercase();
    [
        "gpt-4o",
        "gpt-4.1",
        "gpt-5",
        "gpt-6",
        "o3",
        "o4",
        "claude-3",
        "claude-4",
        "claude-5",
        "claude-sonnet",
        "claude-opus",
        "claude-haiku",
        "claude-fable",
        "claude-mythos",
        "gemini",
        "vision",
        "llava",
        "qwen2.5vl",
        "qwen2-vl",
        "qwen-vl",
        "-vl",
        "pixtral",
        "gemma3",
        "gemma-3",
        "minicpm-v",
        "moondream",
        "bakllava",
        "llama-4",
    ]
    .iter()
    .any(|kw| lower.contains(kw))
}

#[cfg(all(unix, not(target_os = "ios")))]
mod unix_pgid {
    use std::os::unix::process::CommandExt as _;
    use std::path::Path;
    use std::process::{Child, Command, Stdio};

    pub(super) fn configure_process_group(cmd: &mut Command) {
        // Safe stdlib process-group isolation (Rust 1.64+): places the spawned CLI
        // and any Node/MCP grandchildren in their own process group without `unsafe`.
        cmd.process_group(0);
    }

    pub(super) fn kill_process_group(child: &mut Child) {
        let pid = child.id();
        if pid > 1 && pid <= i32::MAX as u32 {
            let kill_bin = if Path::new("/bin/kill").is_file() {
                "/bin/kill"
            } else {
                "kill"
            };
            let pgid_arg = format!("-{pid}");
            // Use POSIX `-s KILL -- -<pgid>` with NO fallback to `-9 -<pgid>`:
            // - Ubuntu 22.04 procps 3.3.17 rejects `-9 -- -<pgid>`, whereas `-s KILL -- -<pgid>`
            //   succeeds cleanly on macOS/BSD, Ubuntu 22.04 procps, and util-linux.
            // - Omitting any `-9 -<pgid>` fallback avoids procps issue #354 (`kill(0)`/`kill(-1)`).
            let _ = Command::new(kill_bin)
                .args(["-s", "KILL", "--", &pgid_arg])
                .stdin(Stdio::null())
                .stdout(Stdio::null())
                .stderr(Stdio::null())
                .status();
        }
        let _ = child.kill();
        let _ = child.wait();
    }
}

#[cfg(not(target_os = "ios"))]
fn configure_child_process_group(cmd: &mut Command) {
    #[cfg(unix)]
    unix_pgid::configure_process_group(cmd);
    #[cfg(not(unix))]
    let _ = cmd;
}

#[cfg(not(target_os = "ios"))]
fn kill_child_process_group(child: &mut std::process::Child) {
    #[cfg(unix)]
    unix_pgid::kill_process_group(child);
    #[cfg(not(unix))]
    {
        let _ = child.kill();
        let _ = child.wait();
    }
}

#[cfg(not(target_os = "ios"))]
fn cli_timeout_error(provider: &str, timeout: Duration) -> AiError {
    let timeout_label = if timeout.subsec_nanos() == 0 {
        format!("{}s", timeout.as_secs())
    } else {
        format!("{}ms", timeout.as_millis())
    };
    AiError::Provider {
        provider: provider.to_owned(),
        message: format!("CLI timed out after {timeout_label}"),
    }
}

#[cfg(not(target_os = "ios"))]
fn reject_cli_vision_images(
    provider_label: &str,
    messages: &[MultimodalChatMessage],
) -> Result<(), AiError> {
    if messages.iter().any(|m| !m.images.is_empty()) {
        return Err(AiError::InvalidArgs {
            tool: provider_label.to_owned(),
            message: format!(
                "{provider_label} does not support vision image attachments; use a vision-capable API or Ollama provider instead"
            ),
        });
    }
    Ok(())
}

fn read_bounded_bytes_line<R: BufRead>(
    reader: &mut R,
    buf: &mut Vec<u8>,
    max_bytes: usize,
) -> std::io::Result<(usize, bool)> {
    buf.clear();
    let mut limited = reader.by_ref().take((max_bytes as u64).saturating_add(1));
    let n = limited.read_until(b'\n', buf)?;
    if n > max_bytes {
        // Drain the rest of the oversized line until '\n' or EOF without allocating.
        if buf.last() != Some(&b'\n') {
            loop {
                let avail = reader.fill_buf()?;
                if avail.is_empty() {
                    break;
                }
                if let Some(pos) = avail.iter().position(|&b| b == b'\n') {
                    reader.consume(pos + 1);
                    break;
                }
                let len = avail.len();
                reader.consume(len);
            }
        }
        buf.truncate(max_bytes);
        return Ok((max_bytes, true));
    }
    Ok((n, false))
}

enum SseOrJsonMode {
    Unknown,
    Sse,
    PlainJson,
}

/// Line-oriented SSE event accumulator with transparent plain-JSON fallback for proxies
/// that ignore `stream: true`, driven by [`crate::async_stream::post_json_stream_cancellable`].
struct SseOrJsonCollector {
    mode: SseOrJsonMode,
    sse_data_buf: String,
    has_sse_data: bool,
    json_buf: String,
}

impl SseOrJsonCollector {
    fn new() -> Self {
        Self {
            mode: SseOrJsonMode::Unknown,
            sse_data_buf: String::new(),
            has_sse_data: false,
            json_buf: String::new(),
        }
    }

    fn feed_line<F>(&mut self, line: &str, on_sse_event: &mut F) -> Result<(), AiError>
    where
        F: FnMut(&str) -> Result<(), AiError>,
    {
        let line = line.trim_end_matches(['\r', '\n']);
        if matches!(self.mode, SseOrJsonMode::Unknown) {
            let trimmed = line.trim();
            if trimmed.is_empty() {
                return Ok(());
            }
            if line.starts_with("data:")
                || line.starts_with("event:")
                || line.starts_with("id:")
                || line.starts_with("retry:")
                || line.starts_with(':')
            {
                self.mode = SseOrJsonMode::Sse;
            } else {
                self.mode = SseOrJsonMode::PlainJson;
            }
        }

        match self.mode {
            SseOrJsonMode::Unknown => Ok(()),
            SseOrJsonMode::Sse => {
                if line.is_empty() {
                    if self.has_sse_data {
                        let payload = std::mem::take(&mut self.sse_data_buf);
                        self.has_sse_data = false;
                        on_sse_event(&payload)?;
                    }
                    return Ok(());
                }
                if line.starts_with(':') {
                    return Ok(());
                }
                if let Some(value) = crate::async_stream::parse_sse_data_line(line) {
                    if self.has_sse_data {
                        if self.sse_data_buf.len() + 1 + value.len() > MAX_SSE_LINE_BYTES {
                            return Err(AiError::Http(format!(
                                "SSE event payload exceeded maximum size of {MAX_SSE_LINE_BYTES} bytes"
                            )));
                        }
                        self.sse_data_buf.push('\n');
                    } else if value.len() > MAX_SSE_LINE_BYTES {
                        return Err(AiError::Http(format!(
                            "SSE event payload exceeded maximum size of {MAX_SSE_LINE_BYTES} bytes"
                        )));
                    }
                    self.sse_data_buf.push_str(value);
                    self.has_sse_data = true;
                }
                Ok(())
            }
            SseOrJsonMode::PlainJson => {
                if !self.json_buf.is_empty() {
                    if self.json_buf.len() + 1 + line.len() > MAX_SSE_LINE_BYTES {
                        return Err(AiError::Http(format!(
                            "JSON response exceeded maximum size of {MAX_SSE_LINE_BYTES} bytes"
                        )));
                    }
                    self.json_buf.push('\n');
                } else if line.len() > MAX_SSE_LINE_BYTES {
                    return Err(AiError::Http(format!(
                        "JSON response exceeded maximum size of {MAX_SSE_LINE_BYTES} bytes"
                    )));
                }
                self.json_buf.push_str(line);
                Ok(())
            }
        }
    }

    fn flush_trailing_sse<F>(&mut self, on_sse_event: &mut F) -> Result<(), AiError>
    where
        F: FnMut(&str) -> Result<(), AiError>,
    {
        if matches!(self.mode, SseOrJsonMode::Sse) && self.has_sse_data {
            let payload = std::mem::take(&mut self.sse_data_buf);
            self.has_sse_data = false;
            on_sse_event(&payload)?;
        }
        Ok(())
    }

    fn is_plain_json(&self) -> bool {
        matches!(self.mode, SseOrJsonMode::PlainJson)
    }

    fn take_plain_json(&mut self) -> String {
        std::mem::take(&mut self.json_buf)
    }
}

fn map_async_stream_error(provider: &str, err: AiError) -> AiError {
    match err {
        AiError::Http(msg)
            if msg.starts_with("HTTP ")
                || msg.starts_with("Invalid or unauthorized API key")
                || msg.starts_with("Rate limited by provider") =>
        {
            AiError::Provider {
                provider: provider.to_owned(),
                message: msg,
            }
        }
        other => other,
    }
}

/// Reads the next Server-Sent Event payload, buffering multi-line `data:` fields (joined by
/// `'\n'`) until a blank line or EOF, while enforcing a 4 MiB line/event cap and cancellation.
#[allow(dead_code)]
pub(crate) fn read_next_sse_event<R: BufRead>(
    reader: &mut R,
    cancel: &AtomicBool,
) -> Result<Option<String>, AiError> {
    let mut line_bytes = Vec::new();
    let mut data_buf = String::new();
    let mut has_data = false;

    loop {
        if cancel.load(Ordering::Relaxed) {
            return Err(AiError::Cancelled);
        }
        let (n, oversized) = read_bounded_bytes_line(reader, &mut line_bytes, MAX_SSE_LINE_BYTES)
            .map_err(|e| AiError::Http(format!("SSE stream read failed: {e}")))?;
        if oversized {
            return Err(AiError::Http(format!(
                "SSE stream line exceeded maximum size of {MAX_SSE_LINE_BYTES} bytes"
            )));
        }
        if n == 0 {
            if has_data {
                return Ok(Some(data_buf));
            }
            return Ok(None);
        }
        let line = String::from_utf8_lossy(&line_bytes);
        let line = line.trim_end_matches(['\r', '\n']);
        if line.is_empty() {
            if has_data {
                return Ok(Some(data_buf));
            }
            continue;
        }
        if line.starts_with(':') {
            continue;
        }
        if let Some(rest) = line.strip_prefix("data:") {
            let value = rest.strip_prefix(' ').unwrap_or(rest);
            if has_data {
                if data_buf.len() + 1 + value.len() > MAX_SSE_LINE_BYTES {
                    return Err(AiError::Http(format!(
                        "SSE event payload exceeded maximum size of {MAX_SSE_LINE_BYTES} bytes"
                    )));
                }
                data_buf.push('\n');
            } else if value.len() > MAX_SSE_LINE_BYTES {
                return Err(AiError::Http(format!(
                    "SSE event payload exceeded maximum size of {MAX_SSE_LINE_BYTES} bytes"
                )));
            }
            data_buf.push_str(value);
            has_data = true;
        }
    }
}

fn format_http_status_error(status: reqwest::StatusCode, err_body: &str) -> String {
    let trimmed = err_body.trim();
    let detail = if trimmed.is_empty() {
        format!("HTTP {status}")
    } else {
        format!("HTTP {status}: {trimmed}")
    };
    match status.as_u16() {
        401 | 403 => {
            format!("Invalid or unauthorized API key — check AI & MCP -> Providers ({detail})")
        }
        429 => {
            format!("Rate limited by provider — wait a moment and retry ({detail})")
        }
        _ => detail,
    }
}

fn format_http_transport_message(err: &reqwest::Error) -> String {
    let raw = err.to_string();
    let clean = if let Some(url) = err.url() {
        raw.replace(&format!(" for url ({url})"), "")
            .replace(url.as_str(), "<redacted-url>")
    } else {
        raw
    };
    let lower = clean.to_ascii_lowercase();
    let is_reachability = err.is_connect()
        || err.is_timeout()
        || lower.contains("dns")
        || lower.contains("failed to lookup")
        || lower.contains("connection refused")
        || lower.contains("connect error");
    if is_reachability {
        format!("Cannot reach provider — check internet connection or local server ({clean})")
    } else {
        clean
    }
}

fn format_http_transport_error(err: reqwest::Error) -> AiError {
    AiError::Http(format_http_transport_message(&err))
}

fn read_bounded_error_body(
    resp: reqwest::blocking::Response,
    secret_key: Option<&str>,
) -> String {
    let mut buf = Vec::new();
    let _ = resp
        .take((MAX_HTTP_ERROR_BODY_BYTES as u64) + 1)
        .read_to_end(&mut buf);
    let truncated = buf.len() > MAX_HTTP_ERROR_BODY_BYTES;
    if truncated {
        buf.truncate(MAX_HTTP_ERROR_BODY_BYTES);
    }
    let raw = String::from_utf8_lossy(&buf);
    let secrets: Vec<String> = secret_key
        .map(str::trim)
        .filter(|k| !k.is_empty())
        .map(|k| vec![k.to_owned()])
        .unwrap_or_default();
    let mut text = crate::async_stream::redact_secrets_in_text(&raw, &secrets);
    if truncated {
        text.push_str("… [truncated]");
    }
    text
}

/// Runs a CLI subprocess streaming stdout lines incrementally to `on_line` while polling
/// `cancel` every ~5 ms and enforcing `timeout`; kills the child process group immediately
/// on cancel or timeout so Node/MCP grandchildren never leak.
#[cfg(not(target_os = "ios"))]
pub(crate) fn run_command_streaming_with_cancel<F>(
    mut cmd: Command,
    stdin_bytes: Option<&[u8]>,
    timeout: Duration,
    provider: &str,
    cancel: &Arc<AtomicBool>,
    mut on_line: F,
) -> Result<Output, AiError>
where
    F: FnMut(&str),
{
    let program = cmd.get_program().to_string_lossy().into_owned();
    cmd.stdin(if stdin_bytes.is_some() {
        Stdio::piped()
    } else {
        Stdio::null()
    })
    .stdout(Stdio::piped())
    .stderr(Stdio::piped());
    configure_child_process_group(&mut cmd);

    let mut child = cmd.spawn().map_err(|e| AiError::Provider {
        provider: provider.to_owned(),
        message: format!("failed to launch `{program}`: {e}"),
    })?;

    let (tx, rx) = mpsc::channel::<String>();
    let stdout_handle = child.stdout.take().map(|pipe| {
        thread::spawn(move || {
            const MAX_CLI_STDOUT_BYTES: usize = 16 * 1024 * 1024;
            let mut reader = BufReader::new(pipe);
            let mut full = Vec::new();
            let mut line_bytes = Vec::new();
            let mut truncated = false;
            loop {
                match read_bounded_bytes_line(&mut reader, &mut line_bytes, MAX_SSE_LINE_BYTES) {
                    Ok((0, false)) | Err(_) => break,
                    Ok(_) => {
                        if full.len().saturating_add(line_bytes.len()) > MAX_CLI_STDOUT_BYTES {
                            truncated = true;
                            let _ = std::io::copy(&mut reader, &mut std::io::sink());
                            break;
                        }
                        full.extend_from_slice(&line_bytes);
                        let line_str = String::from_utf8_lossy(&line_bytes).into_owned();
                        let _ = tx.send(line_str);
                    }
                }
            }
            (full, truncated)
        })
    });
    let stderr_handle = child.stderr.take().map(|mut pipe| {
        thread::spawn(move || {
            const MAX_CLI_STDERR_BYTES: u64 = 256 * 1024;
            let mut buf = Vec::new();
            let _ = (&mut pipe).take(MAX_CLI_STDERR_BYTES).read_to_end(&mut buf);
            // Drain any excess stderr to sink so the child process never blocks on a full pipe.
            let _ = std::io::copy(&mut pipe, &mut std::io::sink());
            buf
        })
    });
    let stdin_handle = match (stdin_bytes, child.stdin.take()) {
        (Some(bytes), Some(mut pipe)) => {
            let owned = bytes.to_vec();
            Some(thread::spawn(move || {
                let _ = pipe.write_all(&owned);
            }))
        }
        _ => None,
    };

    let deadline = Instant::now() + timeout;
    let poll_step = Duration::from_millis(5);

    let status = loop {
        while let Ok(line) = rx.try_recv() {
            if cancel.load(Ordering::Acquire) {
                kill_child_process_group(&mut child);
                return Err(AiError::Cancelled);
            }
            if Instant::now() >= deadline {
                kill_child_process_group(&mut child);
                return Err(cli_timeout_error(provider, timeout));
            }
            on_line(&line);
        }
        if cancel.load(Ordering::Acquire) {
            kill_child_process_group(&mut child);
            return Err(AiError::Cancelled);
        }
        match child.try_wait() {
            Ok(Some(status)) => break status,
            Ok(None) => {
                let now = Instant::now();
                if now >= deadline {
                    kill_child_process_group(&mut child);
                    return Err(cli_timeout_error(provider, timeout));
                }
                let wait_dur = poll_step.min(deadline.saturating_duration_since(now));
                match rx.recv_timeout(wait_dur) {
                    Ok(line) => {
                        if cancel.load(Ordering::Acquire) {
                            kill_child_process_group(&mut child);
                            return Err(AiError::Cancelled);
                        }
                        if Instant::now() >= deadline {
                            kill_child_process_group(&mut child);
                            return Err(cli_timeout_error(provider, timeout));
                        }
                        on_line(&line);
                    }
                    Err(mpsc::RecvTimeoutError::Timeout) => {}
                    Err(mpsc::RecvTimeoutError::Disconnected) => {
                        // Stdout closed before child exited; sleep to avoid 100% CPU busy-spin.
                        thread::sleep(wait_dur);
                    }
                }
            }
            Err(e) => {
                kill_child_process_group(&mut child);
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
    let (stdout, stdout_truncated) = stdout_handle
        .and_then(|h| h.join().ok())
        .unwrap_or_default();
    let stderr = stderr_handle
        .and_then(|h| h.join().ok())
        .unwrap_or_default();
    if stdout_truncated {
        return Err(AiError::Provider {
            provider: provider.to_owned(),
            message: format!("`{program}` stdout exceeded 16 MiB safety limit"),
        });
    }
    while let Ok(line) = rx.try_recv() {
        on_line(&line);
    }

    Ok(Output {
        status,
        stdout,
        stderr,
    })
}

fn validate_provider_base_url(
    raw: &str,
    provider_label: &str,
) -> Result<(reqwest::Url, bool), AiError> {
    let label = format!("{provider_label} base_url");
    let (mut url, is_loopback) = validate_http_endpoint_url(raw, &label)?;
    url.set_query(None);
    url.set_fragment(None);
    Ok((url, is_loopback))
}

fn resolve_anthropic_base_url_with_loopback(settings: &AiSettings) -> Result<(String, bool), AiError> {
    let raw = settings
        .anthropic_base_url
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("https://api.anthropic.com");
    let (url, is_loopback) = validate_provider_base_url(raw, "Anthropic")?;
    Ok((url.as_str().trim_end_matches('/').to_owned(), is_loopback))
}

fn resolve_anthropic_base_url(settings: &AiSettings) -> Result<String, AiError> {
    resolve_anthropic_base_url_with_loopback(settings).map(|(url, _)| url)
}

fn resolve_gemini_base_url_with_loopback(settings: &AiSettings) -> Result<(String, bool), AiError> {
    let raw = settings
        .gemini_base_url
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("https://generativelanguage.googleapis.com");
    let (url, is_loopback) = validate_provider_base_url(raw, "Gemini")?;
    Ok((url.as_str().trim_end_matches('/').to_owned(), is_loopback))
}

fn resolve_gemini_base_url(settings: &AiSettings) -> Result<String, AiError> {
    resolve_gemini_base_url_with_loopback(settings).map(|(url, _)| url)
}

fn resolve_ollama_base_url_with_loopback(settings: &AiSettings) -> Result<(String, bool), AiError> {
    let (url, is_loopback) = validate_provider_base_url(&settings.ollama_base_url, "Ollama")?;
    Ok((url.as_str().trim_end_matches('/').to_owned(), is_loopback))
}

fn resolve_ollama_base_url(settings: &AiSettings) -> Result<String, AiError> {
    resolve_ollama_base_url_with_loopback(settings).map(|(url, _)| url)
}

/// Normalizes an OpenAI-compatible `base_url` using `reqwest::Url::parse`:
/// - Rejects non-loopback `http://`, embedded credentials, SSRF link-local/unspecified IPs,
///   and non-HTTP(S) schemes.
/// - Detects loopback hosts (`localhost`, `localhost.`, `127.0.0.0/8`, `::1`, `::ffff:127.0.0.0/104`),
///   strictly rejecting spoofs like `localhost.evil.com`.
/// - Strips query strings, fragments, and a pasted trailing `/chat/completions`.
/// - Maps bare `https://openrouter.ai` (empty or `/` path) to `https://openrouter.ai/api/v1`.
/// - Appends `/v1` when the URL path is empty or `/` for other hosts.
pub(crate) fn normalize_openai_base_url(raw: &str) -> Result<(String, bool), AiError> {
    let (mut url, is_loopback) = validate_provider_base_url(raw, "OpenAI-compatible")?;

    let mut path = url.path().trim_end_matches('/').to_owned();
    if let Some(stripped) = path.strip_suffix("/chat/completions") {
        path = stripped.trim_end_matches('/').to_owned();
    }
    if path.is_empty() || path == "/" {
        let is_openrouter = url
            .host_str()
            .is_some_and(|h| h.eq_ignore_ascii_case("openrouter.ai"));
        if is_openrouter {
            url.set_path("/api/v1");
        } else {
            url.set_path("/v1");
        }
    } else {
        url.set_path(&path);
    }
    url.set_query(None);
    url.set_fragment(None);

    let normalized = url.as_str().trim_end_matches('/').to_owned();
    Ok((normalized, is_loopback))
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
    if let Some(c) = ctx {
        // CLI providers do not transmit images, so never inject VISION_SCENE_GUIDANCE here.
        append_live_context_prompts(&mut parts, c, false);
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

/// Extracts reasoning / thinking text from a single Codex `--json` JSONL event line.
#[cfg(not(target_os = "ios"))]
pub(crate) fn extract_codex_jsonl_reasoning(line: &str) -> Option<String> {
    let v = serde_json::from_str::<Value>(line.trim()).ok()?;
    if let Some(item) = v.get("item") {
        let item_type = item.get("type").and_then(Value::as_str).unwrap_or("");
        if item_type == "reasoning" {
            return extract_text_from_value(item);
        }
    }
    let top_type = v.get("type").and_then(Value::as_str).unwrap_or("");
    if matches!(
        top_type,
        "reasoning"
            | "reasoning_delta"
            | "response.reasoning_summary_text.delta"
            | "response.reasoning_text.delta"
    ) {
        return v
            .get("delta")
            .and_then(Value::as_str)
            .or_else(|| v.get("text").and_then(Value::as_str))
            .map(ToOwned::to_owned);
    }
    None
}

#[cfg(not(target_os = "ios"))]
enum GeminiStreamChunk {
    Thinking(String),
    Text(String),
    Plain(String),
    Ignore,
}

/// Parses one line from `gemini --output-format stream-json`, with automatic plain-text fallback.
#[cfg(not(target_os = "ios"))]
fn parse_gemini_stream_line(line: &str) -> GeminiStreamChunk {
    let trimmed = line.trim();
    if trimmed.is_empty() {
        return GeminiStreamChunk::Ignore;
    }
    if !trimmed.starts_with('{') {
        return GeminiStreamChunk::Plain(line.to_owned());
    }
    let Ok(v) = serde_json::from_str::<Value>(trimmed) else {
        return GeminiStreamChunk::Plain(line.to_owned());
    };
    let ev_type = v.get("type").and_then(Value::as_str).unwrap_or("");
    match ev_type {
        "thought" | "thinking" | "reasoning" => {
            let text = v
                .get("content")
                .or_else(|| v.get("text"))
                .or_else(|| v.get("delta"))
                .and_then(Value::as_str)
                .unwrap_or("");
            if text.is_empty() {
                GeminiStreamChunk::Ignore
            } else {
                GeminiStreamChunk::Thinking(text.to_owned())
            }
        }
        "message" => {
            let role = v.get("role").and_then(Value::as_str).unwrap_or("assistant");
            if role == "user" {
                return GeminiStreamChunk::Ignore;
            }
            if v.get("thought").and_then(Value::as_bool) == Some(true) {
                let text = v
                    .get("content")
                    .or_else(|| v.get("text"))
                    .and_then(Value::as_str)
                    .unwrap_or("");
                if text.is_empty() {
                    GeminiStreamChunk::Ignore
                } else {
                    GeminiStreamChunk::Thinking(text.to_owned())
                }
            } else {
                let text = v
                    .get("content")
                    .or_else(|| v.get("text"))
                    .and_then(Value::as_str)
                    .unwrap_or("");
                if text.is_empty() {
                    GeminiStreamChunk::Ignore
                } else {
                    GeminiStreamChunk::Text(text.to_owned())
                }
            }
        }
        "delta" | "content" | "text" => {
            let text = v
                .get("content")
                .or_else(|| v.get("text"))
                .or_else(|| v.get("delta"))
                .and_then(Value::as_str)
                .unwrap_or("");
            if text.is_empty() {
                GeminiStreamChunk::Ignore
            } else {
                GeminiStreamChunk::Text(text.to_owned())
            }
        }
        "init" | "result" | "stats" | "tool_use" | "tool_result" => GeminiStreamChunk::Ignore,
        _ => {
            if let Some(th) = v.get("thought").and_then(Value::as_str)
                && !th.is_empty()
            {
                return GeminiStreamChunk::Thinking(th.to_owned());
            }
            if let Some(t) = v.get("text").and_then(Value::as_str)
                && !t.is_empty()
            {
                return GeminiStreamChunk::Text(t.to_owned());
            }
            GeminiStreamChunk::Ignore
        }
    }
}

/// Parses Codex `--json` JSONL output, preferring `agent_message` items over `reasoning` / `error`.
#[cfg(not(target_os = "ios"))]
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

#[cfg(not(target_os = "ios"))]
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

    #[cfg(not(target_os = "ios"))]
    #[test]
    fn cli_auth_status_parsers_detect_signed_in_and_signed_out() {
        let (st, hint) = parse_claude_auth_status(
            true,
            r#"{"loggedIn":true,"authMethod":"claude.ai","apiProvider":"firstParty"}"#,
            "",
        );
        assert_eq!(st, ProviderAuthStatus::SignedIn);
        assert_eq!(hint.as_deref(), Some("claude.ai"));

        let (st2, hint2) =
            parse_claude_auth_status(false, r#"{"loggedIn":false,"authMethod":"none"}"#, "");
        assert_eq!(st2, ProviderAuthStatus::SignedOut);
        assert!(hint2.is_none());

        let (cst, chint) = parse_codex_login_status(true, "Logged in using ChatGPT\n", "");
        assert_eq!(cst, ProviderAuthStatus::SignedIn);
        assert_eq!(chint.as_deref(), Some("ChatGPT subscription"));

        let (cst2, chint2) = parse_codex_login_status(false, "Not logged in", "");
        assert_eq!(cst2, ProviderAuthStatus::SignedOut);
        assert!(chint2.is_none());

        assert_eq!(
            extract_https_url("Open https://claude.ai/oauth/authorize?code=123 in your browser."),
            Some("https://claude.ai/oauth/authorize?code=123".to_owned())
        );
    }

    #[cfg(not(target_os = "ios"))]
    #[test]
    fn codex_and_gemini_stream_parsers_separate_thinking_from_answer() {
        let codex_reason = r#"{"type":"item.completed","item":{"id":"rs_1","type":"reasoning","text":"Checking 1H NMR shifts for 3a."}}"#;
        assert_eq!(
            extract_codex_jsonl_reasoning(codex_reason).as_deref(),
            Some("Checking 1H NMR shifts for 3a.")
        );
        assert!(extract_codex_jsonl_text(codex_reason).is_none());

        let codex_msg = r#"{"type":"item.completed","item":{"id":"msg_1","type":"agent_message","text":"Compound 3a has MW 172.20."}}"#;
        assert!(extract_codex_jsonl_reasoning(codex_msg).is_none());
        assert_eq!(
            extract_codex_jsonl_text(codex_msg).as_deref(),
            Some("Compound 3a has MW 172.20.")
        );

        assert!(matches!(
            parse_gemini_stream_line(r#"{"type":"thought","content":"Verifying valence on C4"}"#),
            GeminiStreamChunk::Thinking(ref s) if s == "Verifying valence on C4"
        ));
        assert!(matches!(
            parse_gemini_stream_line(r#"{"type":"message","role":"assistant","content":"All valences are valid."}"#),
            GeminiStreamChunk::Text(ref s) if s == "All valences are valid."
        ));
        assert!(matches!(
            parse_gemini_stream_line("plain text fallback line"),
            GeminiStreamChunk::Plain(ref s) if s == "plain text fallback line"
        ));
    }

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

    #[test]
    fn read_next_sse_event_buffers_multiline_data_and_rejects_oversized_lines() {
        let cancel = AtomicBool::new(false);
        let raw = "event: delta\ndata: {\"a\":\ndata: 1}\n\n: keepalive\ndata: [DONE]\n\n";
        let mut reader = std::io::Cursor::new(raw.as_bytes());
        let ev1 = read_next_sse_event(&mut reader, &cancel)
            .expect("first SSE event")
            .expect("some");
        assert_eq!(ev1, "{\"a\":\n1}");
        let ev2 = read_next_sse_event(&mut reader, &cancel)
            .expect("second SSE event")
            .expect("some");
        assert_eq!(ev2, "[DONE]");
        assert!(read_next_sse_event(&mut reader, &cancel).unwrap().is_none());

        // Oversized line (> 4 MiB) must be rejected cleanly
        let mut huge = b"data: ".to_vec();
        huge.resize(MAX_SSE_LINE_BYTES + 128, b'A');
        huge.push(b'\n');
        let mut huge_reader = std::io::Cursor::new(huge);
        let err = read_next_sse_event(&mut huge_reader, &cancel)
            .expect_err("oversized SSE line must error");
        assert!(err.to_string().contains("exceeded maximum size"), "got: {err}");
    }

    #[cfg(unix)]
    #[test]
    fn run_command_streaming_handles_invalid_utf8_and_kills_process_group_on_cancel() {
        // 1. Invalid UTF-8 bytes in stdout must NOT abort reading subsequent lines
        let mut cmd = Command::new("/bin/sh");
        cmd.args(["-c", "printf 'ok1\\n\\377\\376bad\\nok2\\n'"]);
        let cancel = Arc::new(AtomicBool::new(false));
        let mut lines = Vec::new();
        let out = run_command_streaming_with_cancel(
            cmd,
            None,
            Duration::from_secs(5),
            "test_utf8",
            &cancel,
            |l| lines.push(l.to_owned()),
        )
        .expect("invalid UTF-8 must not abort stdout reading");
        assert!(out.status.success());
        assert!(lines.iter().any(|l| l.contains("ok1")));
        assert!(lines.iter().any(|l| l.contains("ok2")));

        // 2. Spawning a grandchild in shell and cancelling must terminate the entire process group
        let tmp_pid_file = std::env::temp_dir().join(format!(
            "bondsmith-pgid-test-{}.pid",
            std::process::id()
        ));
        let _ = fs::remove_file(&tmp_pid_file);
        let script = format!(
            "sleep 30 </dev/null >/dev/null 2>&1 & echo $! > '{}'; echo ready; wait",
            tmp_pid_file.display()
        );
        let mut cmd = Command::new("/bin/sh");
        cmd.args(["-c", &script]);
        let cancel_pg = Arc::new(AtomicBool::new(false));
        let cancel_trigger = Arc::clone(&cancel_pg);
        let err = run_command_streaming_with_cancel(
            cmd,
            None,
            Duration::from_secs(5),
            "test_pgid",
            &cancel_pg,
            |line| {
                if line.contains("ready") {
                    cancel_trigger.store(true, Ordering::Relaxed);
                }
            },
        )
        .expect_err("cancelled command must error");
        assert!(matches!(err, AiError::Cancelled));

        if let Ok(pid_str) = fs::read_to_string(&tmp_pid_file)
            && let Ok(grandchild_pid) = pid_str.trim().parse::<u32>()
        {
            // Give the OS a brief moment to reap the SIGKILLed grandchild
            thread::sleep(Duration::from_millis(100));
            assert!(
                !crate::config::is_process_alive(grandchild_pid),
                "grandchild PID {grandchild_pid} must be terminated with its process group"
            );
        }
        let _ = fs::remove_file(&tmp_pid_file);
    }

    #[test]
    fn fix5_normalize_openai_base_url_maps_openrouter_root_to_api_v1() {
        let (url1, is_local1) =
            normalize_openai_base_url("https://openrouter.ai").expect("bare openrouter");
        assert_eq!(url1, "https://openrouter.ai/api/v1");
        assert!(!is_local1);

        let (url2, _) =
            normalize_openai_base_url("https://openrouter.ai/").expect("trailing slash openrouter");
        assert_eq!(url2, "https://openrouter.ai/api/v1");

        let (url3, _) = normalize_openai_base_url("https://openrouter.ai/api/v1/chat/completions")
            .expect("openrouter chat/completions");
        assert_eq!(url3, "https://openrouter.ai/api/v1");

        let (openai_url, _) =
            normalize_openai_base_url("https://api.openai.com").expect("bare openai");
        assert_eq!(openai_url, "https://api.openai.com/v1");
    }

    #[cfg(unix)]
    #[test]
    fn w4_fix6_red14_p1_6_cli_streaming_cancellation_under_50ms() {
        // RED-14 P1 #6: polling at 5 ms (with Acquire/Release) cancels quiet CLI subprocesses
        // well within the < 50 ms cancellation budget (compared to the previous 50 ms step).
        let mut cmd = Command::new("/bin/sleep");
        cmd.arg("30");

        let cancel = Arc::new(AtomicBool::new(false));
        let cancel_trigger = Arc::clone(&cancel);
        let fired_at: Arc<std::sync::OnceLock<Instant>> = Arc::new(std::sync::OnceLock::new());
        let fired_at_setter = Arc::clone(&fired_at);

        let trigger = thread::spawn(move || {
            thread::sleep(Duration::from_millis(30));
            let _ = fired_at_setter.set(Instant::now());
            cancel_trigger.store(true, Ordering::Release);
        });

        let err = run_command_streaming_with_cancel(
            cmd,
            None,
            Duration::from_secs(10),
            "test_cli_cancel_budget",
            &cancel,
            |_line| {},
        )
        .expect_err("cancelled subprocess must return Err(Cancelled)");
        let latency = fired_at
            .get()
            .expect("trigger thread must have fired")
            .elapsed();
        let _ = trigger.join();

        assert!(matches!(err, AiError::Cancelled), "expected Cancelled, got {err:?}");
        assert!(
            latency < Duration::from_millis(50),
            "CLI streaming cancellation latency was {latency:?}, exceeding < 50 ms budget"
        );
    }
}
