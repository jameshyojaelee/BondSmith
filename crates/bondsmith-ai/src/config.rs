//! Local-only BYO AI provider configuration, secret redaction, and live-bridge discovery.
//!
//! API keys are stored ONLY in the user's local OS configuration directory with `0600`
//! permissions on Unix, are redacted in `Debug`/`Display` and UI summaries, and are NEVER
//! embedded in `.chem` or `.chemz` study files.

use std::fmt;
use std::fs;
use std::path::{Path, PathBuf};
#[cfg(not(target_os = "ios"))]
use std::process::Command;

use serde::{Deserialize, Serialize};

use crate::error::AiError;

/// Supported local subscription CLIs, direct API providers, and local inference servers.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProviderKind {
    /// Local `claude` CLI (Claude Pro / Max / Teams subscription, zero extra API billing).
    #[default]
    ClaudeCli,
    /// Local `codex` CLI (ChatGPT Plus / Pro / Teams subscription).
    CodexCli,
    /// Local `gemini` CLI (Google AI Pro / Ultra subscription).
    GeminiCli,
    /// Direct Anthropic Messages API (`https://api.anthropic.com/v1/messages`).
    AnthropicApi,
    /// Direct OpenAI-compatible Chat Completions API (OpenAI, OpenRouter, DeepSeek, Groq,
    /// Together, Azure, LM Studio, vLLM, or custom base URL).
    OpenAiCompatibleApi,
    /// Direct Google Gemini `generateContent` API.
    GeminiApi,
    /// 100% offline local Ollama server (`http://127.0.0.1:11434`).
    OllamaLocal,
}

impl ProviderKind {
    /// Stable display label for UI pickers and diagnostics.
    #[must_use]
    pub const fn display_name(self) -> &'static str {
        match self {
            Self::ClaudeCli => "Claude Code CLI (Subscription)",
            Self::CodexCli => "OpenAI Codex CLI (Subscription)",
            Self::GeminiCli => "Gemini CLI (Subscription)",
            Self::AnthropicApi => "Anthropic API (Direct Key)",
            Self::OpenAiCompatibleApi => "OpenAI-Compatible API (Direct Key / Local)",
            Self::GeminiApi => "Google Gemini API (Direct Key)",
            Self::OllamaLocal => "Ollama (100% Local Offline)",
        }
    }
}

/// Redacts a secret API key for logs and UI summaries (`sk-…abcd`, never revealing the secret).
#[must_use]
pub fn redact_secret(raw: &str) -> String {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return String::new();
    }
    let chars: Vec<char> = trimmed.chars().collect();
    if chars.len() <= 8 {
        return "***".to_owned();
    }
    let prefix: String = chars.iter().take(3).collect();
    let suffix: String = chars[chars.len() - 4..].iter().collect();
    format!("{prefix}…{suffix}")
}

/// Wrapper around an API key that redacts itself in `Debug` and `Display`.
#[derive(Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(transparent)]
pub struct SecretString(String);

impl SecretString {
    #[must_use]
    pub fn new(value: impl Into<String>) -> Self {
        Self(value.into())
    }

    /// Returns the raw secret value strictly for outbound HTTPS Authorization headers.
    #[must_use]
    pub fn expose(&self) -> &str {
        &self.0
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.0.trim().is_empty()
    }

    #[must_use]
    pub fn redacted(&self) -> String {
        redact_secret(&self.0)
    }
}

impl fmt::Debug for SecretString {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "SecretString(\"{}\")", self.redacted())
    }
}

impl fmt::Display for SecretString {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.redacted())
    }
}

const fn default_max_tool_rounds() -> usize {
    8
}

fn default_anthropic_model() -> String {
    "claude-sonnet-5-5".to_owned()
}

fn default_claude_cli_model() -> Option<String> {
    Some("claude-sonnet-5-5".to_owned())
}

/// Returns `true` when `raw` is empty or one of the CLI-default sentinel strings
/// that mean "inherit the CLI's own default model instead of passing `--model`".
#[must_use]
pub fn is_cli_default_model_sentinel(raw: &str) -> bool {
    let trimmed = raw.trim();
    trimmed.is_empty()
        || trimmed.eq_ignore_ascii_case("default")
        || trimmed.eq_ignore_ascii_case("__cli_default__")
        || trimmed.eq_ignore_ascii_case("claude-subscription")
        || trimmed.eq_ignore_ascii_case("codex-subscription")
        || trimmed.eq_ignore_ascii_case("gemini-subscription")
}

/// Validates a model identifier for CLI subprocesses and direct APIs.
///
/// - Must be 1..=128 characters after trimming.
/// - Must start with an ASCII letter or digit (blocks leading `-` flag injection).
/// - Allows ASCII alphanumerics plus `-`, `_`, `.`, `:`, `/`, `[`, `]` (supporting
///   context-window tags like `claude-mythos-5-2[1m]`, Ollama `qwen2.5:14b`, and
///   OpenRouter `anthropic/claude-sonnet-5-5`) while rejecting shell metacharacters
///   and whitespace.
pub fn validate_model_name(raw: &str) -> Result<String, AiError> {
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed.len() > 128 {
        return Err(AiError::Config(
            "Model name must be 1..=128 characters".to_owned(),
        ));
    }
    let first = trimmed.chars().next().unwrap_or('-');
    if !first.is_ascii_alphanumeric() {
        return Err(AiError::Config(
            "Model name must start with an ASCII letter or digit".to_owned(),
        ));
    }
    if !trimmed
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.' | ':' | '/' | '[' | ']'))
    {
        return Err(AiError::Config(
            "Model name contains disallowed characters".to_owned(),
        ));
    }
    Ok(trimmed.to_owned())
}

fn default_openai_base_url() -> String {
    "https://api.openai.com/v1".to_owned()
}

fn default_openai_model() -> String {
    "gpt-5-mini".to_owned()
}

fn default_gemini_model() -> String {
    "gemini-2.5-flash".to_owned()
}

fn default_ollama_base_url() -> String {
    "http://127.0.0.1:11434".to_owned()
}

fn default_ollama_model() -> String {
    "qwen2.5:14b".to_owned()
}

/// User's local BYO AI configuration (persisted with `0600` permissions on Unix).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct AiSettings {
    #[serde(default)]
    pub active_provider: ProviderKind,

    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub anthropic_api_key: Option<SecretString>,
    #[serde(default = "default_anthropic_model")]
    pub anthropic_model: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub anthropic_base_url: Option<String>,

    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub openai_api_key: Option<SecretString>,
    #[serde(default = "default_openai_base_url")]
    pub openai_base_url: String,
    #[serde(default = "default_openai_model")]
    pub openai_model: String,

    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gemini_api_key: Option<SecretString>,
    #[serde(default = "default_gemini_model")]
    pub gemini_model: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gemini_base_url: Option<String>,

    #[serde(default = "default_ollama_base_url")]
    pub ollama_base_url: String,
    #[serde(default = "default_ollama_model")]
    pub ollama_model: String,

    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub claude_cli_path: Option<String>,
    #[serde(default = "default_claude_cli_model")]
    pub claude_cli_model: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub codex_cli_path: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub codex_cli_model: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gemini_cli_path: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gemini_cli_model: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mcp_binary_path: Option<String>,

    #[serde(default = "default_max_tool_rounds")]
    pub max_tool_rounds: usize,
}

impl Default for AiSettings {
    fn default() -> Self {
        Self {
            active_provider: ProviderKind::ClaudeCli,
            anthropic_api_key: None,
            anthropic_model: default_anthropic_model(),
            anthropic_base_url: None,
            openai_api_key: None,
            openai_base_url: default_openai_base_url(),
            openai_model: default_openai_model(),
            gemini_api_key: None,
            gemini_model: default_gemini_model(),
            gemini_base_url: None,
            ollama_base_url: default_ollama_base_url(),
            ollama_model: default_ollama_model(),
            claude_cli_path: None,
            claude_cli_model: default_claude_cli_model(),
            codex_cli_path: None,
            codex_cli_model: None,
            gemini_cli_path: None,
            gemini_cli_model: None,
            mcp_binary_path: None,
            max_tool_rounds: default_max_tool_rounds(),
        }
    }
}

impl AiSettings {
    /// Resolves Anthropic API key from saved settings or `ANTHROPIC_API_KEY`
    /// (env fallback is scoped strictly to `api.anthropic.com` or default endpoint).
    #[must_use]
    pub fn resolve_anthropic_key(&self) -> Option<String> {
        self.anthropic_api_key
            .as_ref()
            .filter(|k| !k.is_empty())
            .map(|k| k.expose().trim().to_owned())
            .or_else(|| {
                let allow_env = match self.anthropic_base_url.as_deref().map(str::trim) {
                    None | Some("") => true,
                    Some(base) => url_host_is(base, "api.anthropic.com"),
                };
                if allow_env {
                    non_empty_env("ANTHROPIC_API_KEY")
                } else {
                    None
                }
            })
    }

    /// Resolves OpenAI-compatible API key from saved settings, or host-scoped env vars
    /// (`OPENAI_API_KEY` strictly for `api.openai.com`; `OPENROUTER_API_KEY` strictly for
    /// `openrouter.ai`). Never attaches env keys to custom, third-party, or loopback hosts.
    #[must_use]
    pub fn resolve_openai_key(&self) -> Option<String> {
        self.openai_api_key
            .as_ref()
            .filter(|k| !k.is_empty())
            .map(|k| k.expose().trim().to_owned())
            .or_else(|| {
                if url_host_is(&self.openai_base_url, "api.openai.com") {
                    non_empty_env("OPENAI_API_KEY")
                } else if url_host_is(&self.openai_base_url, "openrouter.ai") {
                    non_empty_env("OPENROUTER_API_KEY")
                } else {
                    None
                }
            })
    }

    /// Resolves Gemini API key from saved settings or `GEMINI_API_KEY`
    /// (env fallback is scoped strictly to `generativelanguage.googleapis.com` or default endpoint).
    #[must_use]
    pub fn resolve_gemini_key(&self) -> Option<String> {
        self.gemini_api_key
            .as_ref()
            .filter(|k| !k.is_empty())
            .map(|k| k.expose().trim().to_owned())
            .or_else(|| {
                let allow_env = match self.gemini_base_url.as_deref().map(str::trim) {
                    None | Some("") => true,
                    Some(base) => url_host_is(base, "generativelanguage.googleapis.com"),
                };
                if allow_env {
                    non_empty_env("GEMINI_API_KEY")
                } else {
                    None
                }
            })
    }

    /// Produces a UI-safe summary with all API keys strictly redacted.
    #[must_use]
    pub fn redacted_summary(&self) -> AiSettingsSummary {
        AiSettingsSummary {
            active_provider: self.active_provider,
            anthropic_key_redacted: self.resolve_anthropic_key().map(|k| redact_secret(&k)),
            anthropic_model: self.anthropic_model.clone(),
            openai_key_redacted: self.resolve_openai_key().map(|k| redact_secret(&k)),
            openai_base_url: self.openai_base_url.clone(),
            openai_model: self.openai_model.clone(),
            gemini_key_redacted: self.resolve_gemini_key().map(|k| redact_secret(&k)),
            gemini_model: self.gemini_model.clone(),
            ollama_base_url: self.ollama_base_url.clone(),
            ollama_model: self.ollama_model.clone(),
            claude_cli_model: self.claude_cli_model.clone(),
            codex_cli_model: self.codex_cli_model.clone(),
            gemini_cli_model: self.gemini_cli_model.clone(),
            max_tool_rounds: self.max_tool_rounds,
        }
    }
}

/// Redacted settings DTO safe to send over IPC to the desktop UI.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct AiSettingsSummary {
    pub active_provider: ProviderKind,
    pub anthropic_key_redacted: Option<String>,
    pub anthropic_model: String,
    pub openai_key_redacted: Option<String>,
    pub openai_base_url: String,
    pub openai_model: String,
    pub gemini_key_redacted: Option<String>,
    pub gemini_model: String,
    pub ollama_base_url: String,
    pub ollama_model: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub claude_cli_model: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub codex_cli_model: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gemini_cli_model: Option<String>,
    pub max_tool_rounds: usize,
}

/// Optional discovery file written by a running BondSmith desktop window so `bondsmith-mcp`
/// can push live scene mutations into the open canvas over loopback HTTP with a bearer token.
#[derive(Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LiveBridgeInfo {
    pub url: String,
    pub token: SecretString,
    #[serde(default)]
    pub pid: Option<u32>,
}

impl fmt::Debug for LiveBridgeInfo {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("LiveBridgeInfo")
            .field("url", &self.url)
            .field("token", &self.token)
            .field("pid", &self.pid)
            .finish()
    }
}

/// Dynamic discovery configuration for re-reading `live-bridge.json` on demand.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct LiveBridgeDiscovery {
    pub url_override: Option<String>,
    pub token_override: Option<String>,
    pub discovery_file: Option<PathBuf>,
}

/// Validates that a Live Bridge URL is strictly a loopback `http://` origin with an explicit
/// port, no userinfo, root-only path (`""` or `"/"`), and no query or fragment.
///
/// Enforced before sending Bearer tokens or `SceneGraph` payloads so non-loopback or spoofed
/// URLs can never receive local bridge credentials or scene data.
pub fn validate_loopback_bridge_url(raw: &str) -> Result<reqwest::Url, AiError> {
    let trimmed = raw.trim();
    let url = reqwest::Url::parse(trimmed)
        .map_err(|e| AiError::Config(format!("invalid live bridge URL `{trimmed}`: {e}")))?;
    if url.scheme() != "http" {
        return Err(AiError::Config(format!(
            "live bridge URL must use `http` scheme, got `{}`",
            url.scheme()
        )));
    }
    if !url.username().is_empty() || url.password().is_some() {
        return Err(AiError::Config(
            "live bridge URL must not contain userinfo/credentials".to_owned(),
        ));
    }
    let host = url
        .host_str()
        .ok_or_else(|| AiError::Config("live bridge URL is missing a host".to_owned()))?;
    let is_loopback = matches!(
        host.to_ascii_lowercase().as_str(),
        "127.0.0.1" | "::1" | "[::1]" | "localhost"
    );
    if !is_loopback {
        return Err(AiError::Config(format!(
            "live bridge URL host `{host}` is not a loopback address"
        )));
    }
    if url.port().is_none() {
        return Err(AiError::Config(
            "live bridge URL must specify an explicit port".to_owned(),
        ));
    }
    if !matches!(url.path(), "" | "/") {
        return Err(AiError::Config(format!(
            "live bridge URL must not contain a path (`{}`)",
            url.path()
        )));
    }
    if url.query().is_some() || url.fragment().is_some() {
        return Err(AiError::Config(
            "live bridge URL must not contain a query or fragment".to_owned(),
        ));
    }
    Ok(url)
}

pub(crate) fn url_host_is(raw_url: &str, expected_host: &str) -> bool {
    reqwest::Url::parse(raw_url.trim()).ok().is_some_and(|u| {
        u.scheme() == "https"
            && u.username().is_empty()
            && u.password().is_none()
            && u.port().is_none()
            && u.host_str()
                .is_some_and(|h| h.eq_ignore_ascii_case(expected_host))
    })
}

/// Checks whether a local OS process with `pid` is currently alive (without `unsafe` FFI).
#[must_use]
pub fn is_process_alive(pid: u32) -> bool {
    if pid == 0 {
        return false;
    }
    if pid == std::process::id() {
        return true;
    }
    #[cfg(all(unix, not(target_os = "ios")))]
    {
        let proc_path = PathBuf::from(format!("/proc/{pid}"));
        if proc_path.exists() {
            return true;
        }
        let kill_bin = if Path::new("/bin/kill").is_file() {
            "/bin/kill"
        } else {
            "kill"
        };
        match Command::new(kill_bin)
            .args(["-0", &pid.to_string()])
            .output()
        {
            Ok(out) => {
                if out.status.success() {
                    true
                } else {
                    // EPERM means the process exists but belongs to another user.
                    let stderr = String::from_utf8_lossy(&out.stderr).to_ascii_lowercase();
                    stderr.contains("permitted")
                }
            }
            Err(_) => false,
        }
    }
    #[cfg(windows)]
    {
        let filter = format!("PID eq {pid}");
        match Command::new("tasklist")
            .args(["/FI", &filter, "/FO", "CSV", "/NH"])
            .output()
        {
            Ok(out) if out.status.success() => {
                let stdout = String::from_utf8_lossy(&out.stdout);
                let pid_token = format!("\"{pid}\"");
                stdout.lines().any(|line| {
                    line.split(',')
                        .nth(1)
                        .is_some_and(|col| col.trim() == pid_token)
                })
            }
            _ => false,
        }
    }
    #[cfg(any(target_os = "ios", not(any(unix, windows))))]
    {
        let _ = pid;
        false
    }
}

pub(crate) fn non_empty_env(name: &str) -> Option<String> {
    std::env::var(name)
        .ok()
        .map(|v| v.trim().to_owned())
        .filter(|v| !v.is_empty())
}

/// Returns BondSmith's per-user configuration directory (OS-idiomatic).
#[must_use]
pub fn default_config_dir() -> PathBuf {
    #[cfg(target_os = "macos")]
    {
        if let Some(home) = std::env::var_os("HOME") {
            return PathBuf::from(home)
                .join("Library")
                .join("Application Support")
                .join("org.bioforhumanity.bondsmith");
        }
    }
    #[cfg(target_os = "windows")]
    {
        if let Some(appdata) = std::env::var_os("APPDATA") {
            return PathBuf::from(appdata).join("bondsmith");
        }
    }
    if let Some(xdg) = std::env::var_os("XDG_CONFIG_HOME") {
        return PathBuf::from(xdg).join("bondsmith");
    }
    if let Some(home) = std::env::var_os("HOME") {
        return PathBuf::from(home).join(".config").join("bondsmith");
    }
    std::env::temp_dir().join("bondsmith-config")
}

/// Default path for local AI provider settings (`ai-settings.json`).
#[must_use]
pub fn default_settings_path() -> PathBuf {
    default_config_dir().join("ai-settings.json")
}

/// Default path for the desktop app's loopback live-bridge discovery file (`live-bridge.json`).
#[must_use]
pub fn default_live_bridge_path() -> PathBuf {
    default_config_dir().join("live-bridge.json")
}

/// Maximum allowed size of an AI settings JSON file (`1 MiB`).
const MAX_SETTINGS_BYTES: u64 = 1024 * 1024;

/// Loads [`AiSettings`] from `path`, returning [`AiSettings::default`] if the file does not exist.
pub fn load_settings(path: &Path) -> Result<AiSettings, AiError> {
    use std::io::Read as _;

    match fs::symlink_metadata(path) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(AiSettings::default()),
        Err(e) => return Err(e.into()),
        Ok(md) => {
            if md.file_type().is_symlink() {
                return Err(AiError::Config(format!(
                    "refusing to read symlinked AI settings file `{}`",
                    path.display()
                )));
            }
        }
    }
    crate::mcp_configs::reject_config_symlinks(path)?;

    let mut opts = fs::OpenOptions::new();
    opts.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        opts.custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK);
    }
    let file = opts.open(path)?;
    let meta = file.metadata()?;
    if !meta.is_file() {
        return Err(AiError::Config(format!(
            "AI settings path `{}` is not a regular file",
            path.display()
        )));
    }
    let mut raw = Vec::new();
    file.take(MAX_SETTINGS_BYTES + 1).read_to_end(&mut raw)?;
    if raw.len() as u64 > MAX_SETTINGS_BYTES {
        return Err(AiError::Config(format!(
            "AI settings file `{}` exceeds {MAX_SETTINGS_BYTES}-byte limit",
            path.display()
        )));
    }
    Ok(serde_json::from_slice(&raw)?)
}

/// Atomically writes [`AiSettings`] to `path` and sets `0600` permissions on Unix.
pub fn save_settings(path: &Path, settings: &AiSettings) -> Result<(), AiError> {
    crate::mcp_configs::reject_config_symlinks(path)?;
    if let Some(parent) = path.parent() {
        #[allow(unused_mut)]
        let mut builder = fs::DirBuilder::new();
        builder.recursive(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt as _;
            builder.mode(0o700);
        }
        builder.create(parent)?;
    }
    let payload = serde_json::to_string_pretty(settings)?;
    let mut attempts = 0usize;
    let tmp = loop {
        attempts += 1;
        let candidate = path.with_extension(format!("json.tmp-{}", random_uuid_v4()));
        match write_private_file(&candidate, payload.as_bytes()) {
            Ok(()) => break candidate,
            Err(AiError::Io(ref e))
                if e.kind() == std::io::ErrorKind::AlreadyExists && attempts < 16 =>
            {
                continue;
            }
            Err(e) => return Err(e),
        }
    };
    if let Err(e) = fs::rename(&tmp, path) {
        let _ = fs::remove_file(&tmp);
        return Err(e.into());
    }
    enforce_private_permissions(path)?;
    Ok(())
}

/// Discovers an active BondSmith desktop live bridge via explicit override, env vars
/// (`BONDSMITH_BRIDGE_URL` + `BONDSMITH_BRIDGE_TOKEN`), or `live-bridge.json`.
///
/// Every candidate URL is validated via [`validate_loopback_bridge_url`]. When loaded from
/// `live-bridge.json`, a live `pid` is required (`pid.is_none()` or dead PID is rejected),
/// preventing bearer-token transmission to stale ports or remote hosts.
#[must_use]
pub fn discover_live_bridge(
    url_override: Option<&str>,
    token_override: Option<&str>,
    discovery_file: Option<&Path>,
) -> Option<LiveBridgeInfo> {
    if let Some(url) = url_override
        .map(str::trim)
        .filter(|u| !u.is_empty())
        .map(ToOwned::to_owned)
        .or_else(|| non_empty_env("BONDSMITH_BRIDGE_URL"))
    {
        let validated = validate_loopback_bridge_url(&url).ok()?;
        let token = token_override
            .map(str::trim)
            .filter(|t| !t.is_empty())
            .map(ToOwned::to_owned)
            .or_else(|| non_empty_env("BONDSMITH_BRIDGE_TOKEN"))
            .unwrap_or_default();
        return Some(LiveBridgeInfo {
            url: validated.as_str().trim_end_matches('/').to_owned(),
            token: SecretString::new(token),
            pid: None,
        });
    }
    let path = discovery_file
        .map(Path::to_path_buf)
        .unwrap_or_else(default_live_bridge_path);
    let raw = read_private_live_bridge_file(&path)?;
    let mut info = serde_json::from_str::<LiveBridgeInfo>(&raw).ok()?;
    let validated = validate_loopback_bridge_url(&info.url).ok()?;
    info.url = validated.as_str().trim_end_matches('/').to_owned();
    let pid = info.pid?;
    if !is_process_alive(pid) {
        return None;
    }
    Some(info)
}

const MAX_LIVE_BRIDGE_BYTES: u64 = 64 * 1024;

#[cfg(unix)]
#[allow(unsafe_code)]
fn current_euid() -> u32 {
    // SAFETY: `geteuid` is an async-signal-safe POSIX syscall taking no arguments.
    unsafe { libc::geteuid() }
}

fn read_private_live_bridge_file(path: &Path) -> Option<String> {
    use std::io::Read as _;

    crate::mcp_configs::reject_config_symlinks(path).ok()?;
    let sym = fs::symlink_metadata(path).ok()?;
    if sym.file_type().is_symlink() || !sym.is_file() {
        return None;
    }

    #[cfg(unix)]
    let file = {
        use std::os::unix::fs::OpenOptionsExt as _;
        fs::OpenOptions::new()
            .read(true)
            .custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK)
            .open(path)
            .ok()?
    };
    #[cfg(not(unix))]
    let file = fs::OpenOptions::new().read(true).open(path).ok()?;

    let md = file.metadata().ok()?;
    if !md.is_file() || md.len() > MAX_LIVE_BRIDGE_BYTES {
        return None;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt as _;
        if md.uid() != current_euid() || (md.mode() & 0o077) != 0 {
            return None;
        }
    }

    let mut buf = Vec::new();
    file.take(MAX_LIVE_BRIDGE_BYTES + 1)
        .read_to_end(&mut buf)
        .ok()?;
    if buf.len() as u64 > MAX_LIVE_BRIDGE_BYTES {
        return None;
    }
    String::from_utf8(buf).ok()
}

fn random_uuid_v4() -> String {
    uuid::Uuid::new_v4().to_string()
}

fn write_private_file(path: &Path, bytes: &[u8]) -> Result<(), AiError> {
    use std::io::Write as _;
    let mut opts = fs::OpenOptions::new();
    opts.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        opts.mode(0o600);
    }
    let mut f = opts.open(path)?;
    f.write_all(bytes)?;
    f.sync_all()?;
    Ok(())
}

fn enforce_private_permissions(path: &Path) -> Result<(), AiError> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        fs::set_permissions(path, fs::Permissions::from_mode(0o600))?;
    }
    #[cfg(not(unix))]
    {
        let _ = path;
    }
    Ok(())
}
