//! BYO AI assistant, MCP Hub, and loopback-only Live MCP Canvas Bridge for the desktop app.
//!
//! - Every provider call (subscription CLI, direct HTTPS, local Ollama) runs inside
//!   `tauri::async_runtime::spawn_blocking`, so the UI thread never waits on the network and the
//!   blocking HTTP client never runs inside the async runtime.
//! - The engine lock is held only to snapshot the active compound and, afterwards, to commit
//!   one undo step; it is never held across a chat.
//! - The Live Bridge binds `127.0.0.1:0` only, requires a fresh 32-byte CSPRNG bearer token on
//!   every request, and writes its discovery file with `0600` permissions (removed on stop/drop).

use std::collections::BTreeMap;
use std::fs;
use std::io::{Read, Write};
use std::net::{Shutdown, SocketAddr, TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

use bondsmith_ai::{
    AiClient, AiSettings, AiSettingsSummary, ChatMessage, ChatRole, ChemRenderExporter,
    DetectedProvider, LiveBridgeInfo, McpClientKind, McpClientSnippet, ProviderKind, SecretString,
    ToolContext, default_live_bridge_path, default_settings_path, detect_available_providers,
    generate_all_client_snippets, load_settings, merge_mcp_server_into_json_file, save_settings,
};
use chem_model::SceneGraph;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use tauri::{AppHandle, Emitter, Manager, State};

use crate::commands::DesktopState;

/// Tauri event emitted after the Live MCP Bridge commits a pushed scene.
pub const SCENE_UPDATED_EVENT: &str = "bondsmith://scene-updated";
/// Maximum accepted `POST /api/scene` body (8 MiB).
pub const MAX_BODY_BYTES: usize = 8 * 1024 * 1024;
const MAX_HEADER_BYTES: usize = 16 * 1024;
const STREAM_TIMEOUT: Duration = Duration::from_secs(5);
const MAX_CONCURRENT_CONNS: usize = 8;
const MAX_DRAIN_BYTES: usize = 64 * 1024;
const DRAIN_TIMEOUT: Duration = Duration::from_secs(1);

// =============================================================================
// Providers + settings
// =============================================================================

#[derive(Debug, Clone, Serialize)]
pub struct AiProvidersDto {
    pub settings: AiSettingsSummary,
    pub providers: Vec<DetectedProvider>,
    /// Non-fatal note when the settings file could not be read (defaults were used).
    pub settings_note: Option<String>,
}

fn load_settings_or_default() -> (AiSettings, Option<String>) {
    match load_settings(&default_settings_path()) {
        Ok(s) => (s, None),
        Err(e) => (
            AiSettings::default(),
            Some(format!("AI settings unreadable, using defaults: {e}")),
        ),
    }
}

/// Probes local subscription CLIs, Ollama / LM Studio, and configured API keys.
#[tauri::command]
pub async fn ai_detect_providers() -> Result<AiProvidersDto, String> {
    tauri::async_runtime::spawn_blocking(|| {
        let (settings, settings_note) = load_settings_or_default();
        let providers = detect_available_providers(Some(&settings));
        AiProvidersDto {
            settings: settings.redacted_summary(),
            providers,
            settings_note,
        }
    })
    .await
    .map_err(|e| format!("provider detection task failed: {e}"))
}

#[derive(Debug, Clone, Deserialize)]
pub struct AiSaveSettingsRequest {
    pub provider: ProviderKind,
    #[serde(default)]
    pub model: Option<String>,
    #[serde(default)]
    pub base_url: Option<String>,
    #[serde(default)]
    pub api_key: Option<String>,
    #[serde(default)]
    pub clear_api_key: bool,
}

fn non_empty(v: Option<&String>) -> Option<String> {
    v.map(|s| s.trim().to_owned()).filter(|s| !s.is_empty())
}

/// Resolves the stored key: a new non-empty key replaces it, `clear` removes it, otherwise the
/// existing secret is preserved (the UI never receives the raw key back).
fn next_key(
    existing: Option<SecretString>,
    new_key: Option<&String>,
    clear: bool,
) -> Option<SecretString> {
    if let Some(k) = non_empty(new_key) {
        return Some(SecretString::new(k));
    }
    if clear { None } else { existing }
}

/// Applies one provider's settings update in place (pure: no I/O).
pub fn apply_settings_update(settings: &mut AiSettings, req: &AiSaveSettingsRequest) {
    settings.active_provider = req.provider;
    let model = non_empty(req.model.as_ref());
    let base_url = non_empty(req.base_url.as_ref());
    match req.provider {
        ProviderKind::AnthropicApi => {
            if let Some(m) = model {
                settings.anthropic_model = m;
            }
            settings.anthropic_base_url = base_url;
            settings.anthropic_api_key = next_key(
                settings.anthropic_api_key.take(),
                req.api_key.as_ref(),
                req.clear_api_key,
            );
        }
        ProviderKind::OpenAiCompatibleApi => {
            if let Some(m) = model {
                settings.openai_model = m;
            }
            settings.openai_base_url =
                base_url.unwrap_or_else(|| AiSettings::default().openai_base_url);
            settings.openai_api_key = next_key(
                settings.openai_api_key.take(),
                req.api_key.as_ref(),
                req.clear_api_key,
            );
        }
        ProviderKind::GeminiApi => {
            if let Some(m) = model {
                settings.gemini_model = m;
            }
            settings.gemini_base_url = base_url;
            settings.gemini_api_key = next_key(
                settings.gemini_api_key.take(),
                req.api_key.as_ref(),
                req.clear_api_key,
            );
        }
        ProviderKind::OllamaLocal => {
            if let Some(m) = model {
                settings.ollama_model = m;
            }
            settings.ollama_base_url =
                base_url.unwrap_or_else(|| AiSettings::default().ollama_base_url);
        }
        // Subscription CLIs authenticate through their own login; only the active choice is stored.
        ProviderKind::ClaudeCli | ProviderKind::CodexCli | ProviderKind::GeminiCli => {}
    }
}

/// Persists the chosen provider (secrets stay in the local `0600` settings file only).
#[tauri::command]
pub async fn ai_save_settings(req: AiSaveSettingsRequest) -> Result<AiSettingsSummary, String> {
    tauri::async_runtime::spawn_blocking(move || {
        let path = default_settings_path();
        // Never overwrite a settings file we failed to parse (it may hold the user's keys).
        let mut settings =
            load_settings(&path).map_err(|e| format!("cannot read AI settings: {e}"))?;
        apply_settings_update(&mut settings, &req);
        save_settings(&path, &settings).map_err(|e| format!("cannot save AI settings: {e}"))?;
        Ok(settings.redacted_summary())
    })
    .await
    .map_err(|e| format!("settings task failed: {e}"))?
}

// =============================================================================
// Chat
// =============================================================================

#[derive(Debug, Clone, Deserialize)]
pub struct AiChatRequest {
    pub prompt: String,
    #[serde(default)]
    pub history: Vec<ChatMessage>,
    #[serde(default)]
    pub active_compound_id: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct AiToolCallDto {
    pub name: String,
    pub summary: String,
    pub ok: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct AiChatResult {
    pub assistant_text: String,
    pub tool_calls: Vec<AiToolCallDto>,
    pub scene_changed: bool,
    pub provider_label: String,
    pub model: String,
    /// Why a mutated scene was not applied (e.g. the user switched compounds mid-chat).
    pub scene_note: Option<String>,
}

struct ChatSnapshot {
    compound_id: String,
    scene: SceneGraph,
    summary: Value,
}

fn snapshot_active(app: &AppHandle) -> Result<ChatSnapshot, String> {
    let state = app.state::<DesktopState>();
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    let p = &engine.properties;
    let summary = json!({
        "source": "bondsmith_desktop",
        "compound_id": engine.active_compound_id(),
        "label": p.label,
        "formula": p.formula,
        "smiles": p.smiles,
        "inchi_key": p.inchi_key,
        "style_id": engine.scene.style_id,
        "atoms": engine.scene.atoms.len(),
        "bonds": engine.scene.bonds.len(),
        "arrows": engine.scene.arrows.len(),
        "text_boxes": engine.scene.text_boxes.len(),
        "compounds": engine.slots.len(),
        "nmr_experiment": engine.bruker_summary(),
    });
    Ok(ChatSnapshot {
        compound_id: engine.active_compound_id().to_owned(),
        scene: engine.scene.clone(),
        summary,
    })
}

/// Runs one assistant turn with the shared 9-tool chemistry/NMR engine. A mutated scene is
/// committed to the SAME compound as one undo step (skipped if the user switched compounds).
#[tauri::command]
pub async fn ai_chat(app: AppHandle, req: AiChatRequest) -> Result<AiChatResult, String> {
    if req.prompt.trim().is_empty() {
        return Err("Prompt is empty".into());
    }
    let snap = snapshot_active(&app)?;
    if let Some(ref wanted) = req.active_compound_id
        && wanted != &snap.compound_id
    {
        return Err(format!(
            "Active compound changed (`{wanted}` → `{}`); retry the request",
            snap.compound_id
        ));
    }

    tauri::async_runtime::spawn_blocking(move || {
        let (settings, _) = load_settings_or_default();
        let mut messages: Vec<ChatMessage> = req
            .history
            .into_iter()
            .filter(|m| m.role != ChatRole::System && !m.content.trim().is_empty())
            .collect();
        messages.push(ChatMessage {
            role: ChatRole::User,
            content: req.prompt,
        });

        let export_dir = default_settings_path()
            .parent()
            .map(|p| p.join("ai-exports"))
            .unwrap_or_else(|| std::env::temp_dir().join("bondsmith-ai-exports"));
        let _ = std::fs::create_dir_all(&export_dir);

        let original = snap.scene.clone();
        let mut ctx = ToolContext::new()
            .with_scene(snap.scene)
            .with_exporter(Arc::new(ChemRenderExporter::new()))
            .with_allowed_export_dir(export_dir);
        ctx.active_study_summary = Some(snap.summary);

        let client = AiClient::new();
        let resp = client
            .chat(&settings, &messages, &mut ctx)
            .map_err(|e| e.to_string())?;

        let tool_calls = resp
            .tool_calls_made
            .iter()
            .map(|t| AiToolCallDto {
                name: t.name.clone(),
                summary: t.summary.clone(),
                ok: t.ok,
            })
            .collect();

        let mut scene_changed = false;
        let mut scene_note = None;
        if let Some(next) = resp.mutated_scene.clone().filter(|s| *s != original) {
            let state = app.state::<DesktopState>();
            let mut engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            if engine.active_compound_id() != snap.compound_id {
                scene_note = Some(
                    "AI edit not applied: the active compound changed while the assistant was working"
                        .to_owned(),
                );
            } else {
                // `commit_external_scene` validates AND test-compiles the scene before pushing
                // undo or mutating `self.scene`, so failed compiles never poison `redo_stack`.
                match engine.commit_external_scene(next, "AI Assistant edit") {
                    Ok(_) => {
                        engine.refresh_properties(true);
                        scene_changed = true;
                    }
                    Err(e) => scene_note = Some(format!("AI edit rejected: {e}")),
                }
            }
        }

        Ok(AiChatResult {
            assistant_text: resp.text,
            tool_calls,
            scene_changed,
            provider_label: resp.provider.display_name().to_owned(),
            model: resp.model,
            scene_note,
        })
    })
    .await
    .map_err(|e| format!("assistant task failed: {e}"))?
}

// =============================================================================
// MCP Hub
// =============================================================================

fn mcp_binary_name() -> &'static str {
    if cfg!(windows) {
        "bondsmith-mcp.exe"
    } else {
        "bondsmith-mcp"
    }
}

fn is_ephemeral_appimage_mount(p: &Path) -> bool {
    let s = p.to_string_lossy();
    s.starts_with("/tmp/.mount_") || s.contains("/.mount_")
}

/// Sibling of the app executable (`Contents/MacOS/bondsmith-mcp`), then workspace
/// `target/release` / `target/debug`, else the bare name (resolved on `PATH`).
/// Resolves executable symlinks and avoids persisting ephemeral AppImage `/tmp/.mount_*` paths.
pub fn discover_mcp_binary(settings_override: Option<&str>) -> (String, bool) {
    if let Some(p) = settings_override.map(str::trim).filter(|p| !p.is_empty())
        && Path::new(p).is_file()
    {
        return (p.to_owned(), true);
    }
    let name = mcp_binary_name();
    let mut candidates: Vec<PathBuf> = Vec::new();
    let running_in_appimage = std::env::var_os("APPIMAGE").is_some();
    if let Some(appimage) = std::env::var_os("APPIMAGE")
        && let Some(parent) = PathBuf::from(appimage).parent()
    {
        candidates.push(parent.join(name));
    }
    if let Ok(exe) = std::env::current_exe() {
        let exe = exe.canonicalize().unwrap_or(exe);
        if !running_in_appimage
            && !is_ephemeral_appimage_mount(&exe)
            && let Some(dir) = exe.parent()
        {
            candidates.push(dir.join(name));
        }
    }
    if let Some(root) = crate::backend::discover_repo_root() {
        candidates.push(root.join("target").join("release").join(name));
        candidates.push(root.join("target").join("debug").join(name));
    }
    for c in candidates {
        if c.is_file() && !is_ephemeral_appimage_mount(&c) {
            return (c.to_string_lossy().into_owned(), true);
        }
    }
    ("bondsmith-mcp".to_owned(), false)
}

#[derive(Debug, Clone, Serialize)]
pub struct McpHubInfo {
    pub binary_path: String,
    pub binary_found: bool,
    pub live_bridge_enabled: bool,
    pub live_bridge_port: Option<u16>,
    pub snippets: Vec<McpClientSnippet>,
}

#[tauri::command]
pub fn mcp_get_hub_info(state: State<'_, DesktopState>) -> Result<McpHubInfo, String> {
    let (settings, _) = load_settings_or_default();
    let (binary_path, binary_found) = discover_mcp_binary(settings.mcp_binary_path.as_deref());
    let port = state
        .live_bridge
        .lock()
        .map_err(|_| "live bridge lock poisoned".to_owned())?
        .as_ref()
        .map(LiveBridgeServer::port);
    Ok(McpHubInfo {
        snippets: generate_all_client_snippets(&binary_path),
        binary_path,
        binary_found,
        live_bridge_enabled: port.is_some(),
        live_bridge_port: port,
    })
}

/// OS-specific config file for the clients we can install into directly.
pub fn client_config_path(client: McpClientKind) -> Result<PathBuf, String> {
    let home = std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .map(PathBuf::from);
    match client {
        McpClientKind::ClaudeDesktop => {
            if cfg!(target_os = "macos") {
                home.map(|h| {
                    h.join("Library")
                        .join("Application Support")
                        .join("Claude")
                        .join("claude_desktop_config.json")
                })
                .ok_or_else(|| "HOME is not set".to_owned())
            } else if cfg!(windows) {
                std::env::var_os("APPDATA")
                    .map(|a| {
                        PathBuf::from(a)
                            .join("Claude")
                            .join("claude_desktop_config.json")
                    })
                    .ok_or_else(|| "APPDATA is not set".to_owned())
            } else {
                home.map(|h| {
                    h.join(".config")
                        .join("Claude")
                        .join("claude_desktop_config.json")
                })
                .ok_or_else(|| "HOME is not set".to_owned())
            }
        }
        McpClientKind::Cursor => home
            .map(|h| h.join(".cursor").join("mcp.json"))
            .ok_or_else(|| "HOME is not set".to_owned()),
        other => Err(format!(
            "one-click install is only available for Claude Desktop and Cursor (got {other:?}); copy the snippet instead"
        )),
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct McpInstallResult {
    pub path: String,
    pub backup_path: Option<String>,
    pub installed: bool,
}

/// Merges `mcpServers.bondsmith` into `path` (atomic write; `<name>.bak` when a file existed).
pub fn install_into_config(path: &Path, binary_path: &str) -> Result<McpInstallResult, String> {
    let existed = path.exists();
    merge_mcp_server_into_json_file(path, "bondsmith", binary_path, &[], &BTreeMap::new())
        .map_err(|e| e.to_string())?;
    let backup_path = existed.then(|| {
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("mcp_config.json");
        path.with_file_name(format!("{name}.bak"))
            .to_string_lossy()
            .into_owned()
    });
    Ok(McpInstallResult {
        path: path.to_string_lossy().into_owned(),
        backup_path,
        installed: true,
    })
}

#[derive(Debug, Clone, Deserialize)]
pub struct McpInstallRequest {
    pub client_id: McpClientKind,
}

#[tauri::command]
pub fn mcp_install_client_config(req: McpInstallRequest) -> Result<McpInstallResult, String> {
    let path = client_config_path(req.client_id)?;
    let (settings, _) = load_settings_or_default();
    let (binary_path, _) = discover_mcp_binary(settings.mcp_binary_path.as_deref());
    install_into_config(&path, &binary_path)
}

#[derive(Debug, Clone, Deserialize)]
pub struct LiveBridgeToggleRequest {
    pub enabled: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct LiveBridgeStatus {
    pub enabled: bool,
    pub port: Option<u16>,
}

/// Runs off the main thread: stopping joins the bridge thread after releasing the mutex.
#[tauri::command(async)]
pub fn mcp_toggle_live_bridge(
    req: LiveBridgeToggleRequest,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<LiveBridgeStatus, String> {
    if req.enabled {
        let mut guard = state
            .live_bridge
            .lock()
            .map_err(|_| "live bridge lock poisoned".to_owned())?;
        if guard.is_none() {
            let token = generate_token()?;
            let server = LiveBridgeServer::start(
                token,
                app_scene_sink(app),
                Some(default_live_bridge_path()),
            )?;
            *guard = Some(server);
        }
        let port = guard.as_ref().map(LiveBridgeServer::port);
        Ok(LiveBridgeStatus {
            enabled: port.is_some(),
            port,
        })
    } else {
        let server = {
            let mut guard = state
                .live_bridge
                .lock()
                .map_err(|_| "live bridge lock poisoned".to_owned())?;
            guard.take()
        };
        if let Some(mut server) = server {
            server.stop();
        }
        Ok(LiveBridgeStatus {
            enabled: false,
            port: None,
        })
    }
}

// =============================================================================
// Live MCP Canvas Bridge (loopback HTTP)
// =============================================================================

/// Receives a validated pushed scene; returns a human-readable commit message.
pub type SceneSink = Arc<dyn Fn(SceneGraph) -> Result<String, String> + Send + Sync>;

/// Production sink: commit onto the active compound (one undo step), then notify the UI.
fn app_scene_sink(app: AppHandle) -> SceneSink {
    Arc::new(move |scene: SceneGraph| {
        let message = {
            let state = app.state::<DesktopState>();
            let mut engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            engine
                .commit_external_scene(scene, "Live MCP Bridge: scene pushed")?
                .message
        };
        let _ = app.emit(
            SCENE_UPDATED_EVENT,
            json!({ "source": "mcp_live_bridge", "message": message }),
        );
        Ok(message)
    })
}

/// 32 bytes from the OS CSPRNG, hex-encoded (64 chars).
pub fn generate_token() -> Result<String, String> {
    let mut bytes = [0u8; 32];
    getrandom::fill(&mut bytes).map_err(|e| format!("OS CSPRNG unavailable: {e}"))?;
    Ok(bytes.iter().map(|b| format!("{b:02x}")).collect())
}

fn constant_time_eq(a: &[u8], b: &[u8]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    a.iter().zip(b).fold(0u8, |acc, (x, y)| acc | (x ^ y)) == 0
}

/// Writes `bytes` to `path` with `0600` permissions on Unix (atomic temp + rename).
fn write_private_file(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent)?;
    }
    let tmp = path.with_extension(format!("json.tmp-{}", std::process::id()));
    {
        #[cfg(unix)]
        let mut f = {
            use std::os::unix::fs::OpenOptionsExt as _;
            fs::OpenOptions::new()
                .create(true)
                .write(true)
                .truncate(true)
                .mode(0o600)
                .open(&tmp)?
        };
        #[cfg(not(unix))]
        let mut f = fs::File::create(&tmp)?;
        f.write_all(bytes)?;
        f.sync_all()?;
    }
    fs::rename(&tmp, path)?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        fs::set_permissions(path, fs::Permissions::from_mode(0o600))?;
    }
    Ok(())
}

/// Background loopback HTTP server (`127.0.0.1:<ephemeral>`).
pub struct LiveBridgeServer {
    port: u16,
    shutdown: Arc<AtomicBool>,
    thread: Option<JoinHandle<()>>,
    discovery_path: Option<PathBuf>,
}

impl std::fmt::Debug for LiveBridgeServer {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("LiveBridgeServer")
            .field("port", &self.port)
            .field("running", &self.thread.is_some())
            .finish()
    }
}

impl LiveBridgeServer {
    /// Binds `127.0.0.1:0`, writes the discovery file (if a path is given), and serves until stopped.
    pub fn start(
        token: String,
        sink: SceneSink,
        discovery_path: Option<PathBuf>,
    ) -> Result<Self, String> {
        if token.len() < 32 {
            return Err("live bridge token too short".into());
        }
        let listener = TcpListener::bind(("127.0.0.1", 0))
            .map_err(|e| format!("cannot bind loopback port: {e}"))?;
        let port = listener
            .local_addr()
            .map_err(|e| format!("cannot read bound port: {e}"))?
            .port();

        if let Some(ref path) = discovery_path {
            let info = LiveBridgeInfo {
                url: format!("http://127.0.0.1:{port}"),
                token: SecretString::new(token.clone()),
                pid: Some(std::process::id()),
            };
            let payload = serde_json::to_vec_pretty(&info).map_err(|e| e.to_string())?;
            write_private_file(path, &payload)
                .map_err(|e| format!("cannot write live bridge discovery file: {e}"))?;
        }

        let shutdown = Arc::new(AtomicBool::new(false));
        let stop = Arc::clone(&shutdown);
        let active_conns = Arc::new(AtomicUsize::new(0));
        let token = Arc::new(token);
        let thread = std::thread::Builder::new()
            .name("bondsmith-live-bridge".into())
            .spawn(move || {
                for stream in listener.incoming() {
                    if stop.load(Ordering::SeqCst) {
                        break;
                    }
                    let Ok(mut stream) = stream else {
                        continue;
                    };
                    // Reserve a worker slot (capped concurrency to resist local slowloris DoS).
                    let reserved = loop {
                        let cur = active_conns.load(Ordering::SeqCst);
                        if cur >= MAX_CONCURRENT_CONNS {
                            break false;
                        }
                        if active_conns
                            .compare_exchange(cur, cur + 1, Ordering::SeqCst, Ordering::SeqCst)
                            .is_ok()
                        {
                            break true;
                        }
                    };
                    if !reserved {
                        let _ = stream.set_write_timeout(Some(Duration::from_millis(250)));
                        write_response(
                            &mut stream,
                            503,
                            &error_body("too many concurrent bridge requests"),
                        );
                        continue;
                    }
                    let tok = Arc::clone(&token);
                    let sink = Arc::clone(&sink);
                    let counter = Arc::clone(&active_conns);
                    let spawned = std::thread::Builder::new()
                        .name("bondsmith-bridge-conn".into())
                        .spawn(move || {
                            struct ConnGuard(Arc<AtomicUsize>);
                            impl Drop for ConnGuard {
                                fn drop(&mut self) {
                                    self.0.fetch_sub(1, Ordering::SeqCst);
                                }
                            }
                            let _guard = ConnGuard(counter);
                            handle_connection(stream, &tok, &sink);
                        });
                    if spawned.is_err() {
                        active_conns.fetch_sub(1, Ordering::SeqCst);
                    }
                }
            })
            .map_err(|e| format!("cannot spawn live bridge thread: {e}"))?;

        Ok(Self {
            port,
            shutdown,
            thread: Some(thread),
            discovery_path,
        })
    }

    #[must_use]
    pub fn port(&self) -> u16 {
        self.port
    }

    /// Stops the accept loop, joins the thread, and deletes the discovery file.
    pub fn stop(&mut self) {
        if let Some(thread) = self.thread.take() {
            self.shutdown.store(true, Ordering::SeqCst);
            // Wake the blocking `accept` so the loop observes the shutdown flag.
            let addr = SocketAddr::from(([127, 0, 0, 1], self.port));
            let _ = TcpStream::connect_timeout(&addr, Duration::from_millis(500));
            let _ = thread.join();
        }
        if let Some(path) = self.discovery_path.take() {
            let _ = fs::remove_file(path);
        }
    }
}

impl Drop for LiveBridgeServer {
    fn drop(&mut self) {
        self.stop();
    }
}

struct HttpRequest {
    method: String,
    path: String,
    headers: Vec<(String, String)>,
    body_start: Vec<u8>,
}

impl HttpRequest {
    fn header(&self, name: &str) -> Option<&str> {
        self.headers
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case(name))
            .map(|(_, v)| v.as_str())
    }
}

fn set_remaining_read_timeout(
    stream: &TcpStream,
    deadline: Instant,
) -> Result<(), (u16, &'static str)> {
    let rem = deadline.saturating_duration_since(Instant::now());
    if rem.is_zero() {
        return Err((408, "request timeout"));
    }
    let _ = stream.set_read_timeout(Some(rem));
    Ok(())
}

fn read_head(stream: &mut TcpStream, deadline: Instant) -> Result<HttpRequest, (u16, &'static str)> {
    let mut buf = Vec::with_capacity(1024);
    let mut chunk = [0u8; 2048];
    let head_end = loop {
        if let Some(pos) = buf.windows(4).position(|w| w == b"\r\n\r\n") {
            break pos;
        }
        if buf.len() > MAX_HEADER_BYTES {
            return Err((431, "request headers too large"));
        }
        set_remaining_read_timeout(stream, deadline)?;
        let n = stream
            .read(&mut chunk)
            .map_err(|_| (408, "request timeout"))?;
        if n == 0 {
            return Err((400, "connection closed before headers"));
        }
        buf.extend_from_slice(&chunk[..n]);
    };
    let head = std::str::from_utf8(&buf[..head_end]).map_err(|_| (400, "non-UTF-8 headers"))?;
    let mut lines = head.split("\r\n");
    let mut request_line = lines.next().unwrap_or_default().split_whitespace();
    let method = request_line.next().unwrap_or_default().to_owned();
    let path = request_line.next().unwrap_or_default().to_owned();
    if method.is_empty() || path.is_empty() {
        return Err((400, "malformed request line"));
    }
    let headers = lines
        .filter_map(|l| l.split_once(':'))
        .map(|(k, v)| (k.trim().to_owned(), v.trim().to_owned()))
        .collect();
    Ok(HttpRequest {
        method,
        path,
        headers,
        body_start: buf[head_end + 4..].to_vec(),
    })
}

fn write_response(stream: &mut TcpStream, status: u16, body: &Value) {
    let reason = match status {
        200 => "OK",
        400 => "Bad Request",
        401 => "Unauthorized",
        404 => "Not Found",
        405 => "Method Not Allowed",
        408 => "Request Timeout",
        409 => "Conflict",
        411 => "Length Required",
        413 => "Payload Too Large",
        422 => "Unprocessable Entity",
        431 => "Request Header Fields Too Large",
        503 => "Service Unavailable",
        _ => "Internal Server Error",
    };
    let payload = body.to_string();
    let auth = if status == 401 {
        "WWW-Authenticate: Bearer\r\n"
    } else {
        ""
    };
    let head = format!(
        "HTTP/1.1 {status} {reason}\r\nContent-Type: application/json\r\nContent-Length: {}\r\n{auth}Connection: close\r\n\r\n",
        payload.len()
    );
    let _ = stream.write_all(head.as_bytes());
    let _ = stream.write_all(payload.as_bytes());
    let _ = stream.flush();
}

fn error_body(msg: &str) -> Value {
    json!({ "ok": false, "error": msg })
}

/// Accepts `{"scene": <SceneGraph>}` (what `bondsmith-mcp` posts) or a bare `SceneGraph`.
fn parse_scene_body(body: &[u8]) -> Result<SceneGraph, String> {
    let mut value: Value =
        serde_json::from_slice(body).map_err(|e| format!("invalid JSON: {e}"))?;
    let inner = match value.as_object_mut().and_then(|o| o.remove("scene")) {
        Some(scene) => scene,
        None => value,
    };
    serde_json::from_value(inner).map_err(|e| format!("invalid SceneGraph: {e}"))
}

fn handle_connection(mut stream: TcpStream, token: &str, sink: &SceneSink) {
    let deadline = Instant::now() + STREAM_TIMEOUT;
    let _ = stream.set_read_timeout(Some(STREAM_TIMEOUT));
    let _ = stream.set_write_timeout(Some(STREAM_TIMEOUT));
    let (status, body) = match read_head(&mut stream, deadline) {
        Ok(req) => route(&mut stream, &req, token, sink, deadline),
        Err((status, msg)) => (status, error_body(msg)),
    };
    let rem_write = deadline
        .saturating_duration_since(Instant::now())
        .max(Duration::from_millis(250));
    let _ = stream.set_write_timeout(Some(rem_write));
    write_response(&mut stream, status, &body);
    finish(stream);
}

/// Half-closes, then briefly drains any unread request bytes (capped at 64 KiB / 1 s) so the
/// client reliably receives the response without exposing the worker to slow-body drain DoS.
fn finish(mut stream: TcpStream) {
    let _ = stream.shutdown(Shutdown::Write);
    let drain_deadline = Instant::now() + DRAIN_TIMEOUT;
    let mut sink = [0u8; 8192];
    let mut drained = 0usize;
    while drained < MAX_DRAIN_BYTES {
        let rem = drain_deadline.saturating_duration_since(Instant::now());
        if rem.is_zero() {
            break;
        }
        let _ = stream.set_read_timeout(Some(rem));
        let limit = (MAX_DRAIN_BYTES - drained).min(sink.len());
        match stream.read(&mut sink[..limit]) {
            Ok(0) | Err(_) => break,
            Ok(n) => drained += n,
        }
    }
}

fn route(
    stream: &mut TcpStream,
    req: &HttpRequest,
    token: &str,
    sink: &SceneSink,
    deadline: Instant,
) -> (u16, Value) {
    let presented = req
        .header("authorization")
        .and_then(|v| {
            let (scheme, rest) = v.split_once(' ')?;
            scheme.eq_ignore_ascii_case("bearer").then(|| rest.trim())
        })
        .unwrap_or_default();
    if presented.is_empty() || !constant_time_eq(presented.as_bytes(), token.as_bytes()) {
        return (401, error_body("missing or invalid bearer token"));
    }

    let path = req.path.split('?').next().unwrap_or_default();
    match (req.method.as_str(), path) {
        ("GET", "/health") => (
            200,
            json!({ "ok": true, "app": "BondSmith", "version": env!("CARGO_PKG_VERSION") }),
        ),
        ("POST", "/api/scene") => {
            let Some(len) = req
                .header("content-length")
                .and_then(|v| v.parse::<usize>().ok())
            else {
                return (411, error_body("Content-Length required"));
            };
            if len > MAX_BODY_BYTES {
                return (413, error_body("scene body exceeds 8 MiB"));
            }
            let mut body = req.body_start.clone();
            body.truncate(len);
            let mut chunk = [0u8; 16 * 1024];
            while body.len() < len {
                if let Err((status, msg)) = set_remaining_read_timeout(stream, deadline) {
                    return (status, error_body(msg));
                }
                let want = (len - body.len()).min(chunk.len());
                match stream.read(&mut chunk[..want]) {
                    Ok(0) => return (400, error_body("body shorter than Content-Length")),
                    Ok(n) => body.extend_from_slice(&chunk[..n]),
                    Err(_) => return (408, error_body("request timeout")),
                }
            }
            let scene = match parse_scene_body(&body) {
                Ok(s) => s,
                Err(e) => return (400, error_body(&e)),
            };
            if let Err(e) = scene.validate() {
                return (422, error_body(&format!("scene validation failed: {e}")));
            }
            match sink(scene) {
                Ok(message) => (200, json!({ "ok": true, "message": message })),
                Err(e) => (409, error_body(&e)),
            }
        }
        (_, "/health" | "/api/scene") => (405, error_body("method not allowed")),
        _ => (404, error_body("not found")),
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Mutex;

    use super::*;
    use crate::backend::EngineCore;

    fn http(port: u16, raw: &[u8]) -> (u16, String) {
        let mut s = TcpStream::connect(("127.0.0.1", port)).expect("connect");
        s.set_read_timeout(Some(Duration::from_secs(10))).ok();
        s.write_all(raw).expect("write");
        let mut out = String::new();
        let _ = s.read_to_string(&mut out);
        let status = out
            .split_whitespace()
            .nth(1)
            .and_then(|c| c.parse().ok())
            .unwrap_or(0);
        (status, out)
    }

    fn post_scene(port: u16, auth: Option<&str>, body: &str) -> (u16, String) {
        let auth = auth
            .map(|t| format!("Authorization: Bearer {t}\r\n"))
            .unwrap_or_default();
        let raw = format!(
            "POST /api/scene HTTP/1.1\r\nHost: 127.0.0.1\r\n{auth}Content-Type: application/json\r\nContent-Length: {}\r\n\r\n{body}",
            body.len()
        );
        http(port, raw.as_bytes())
    }

    fn engine_sink(engine: &Arc<Mutex<EngineCore>>) -> SceneSink {
        let engine = Arc::clone(engine);
        Arc::new(move |scene| {
            let mut e = engine.lock().map_err(|_| "poisoned".to_owned())?;
            Ok(e.commit_external_scene(scene, "test push")?.message)
        })
    }

    #[test]
    fn token_is_64_hex_chars_and_unique() {
        let a = generate_token().expect("token");
        let b = generate_token().expect("token");
        assert_eq!(a.len(), 64);
        assert!(a.chars().all(|c| c.is_ascii_hexdigit()));
        assert_ne!(a, b);
    }

    #[test]
    fn live_bridge_rejects_bad_tokens_and_commits_valid_scene_as_one_undo_step() {
        let engine = Arc::new(Mutex::new(EngineCore::new()));
        let token = generate_token().expect("token");
        let dir =
            std::env::temp_dir().join(format!("bondsmith-bridge-test-{}", std::process::id()));
        let discovery = dir.join("live-bridge.json");
        let mut server =
            LiveBridgeServer::start(token.clone(), engine_sink(&engine), Some(discovery.clone()))
                .expect("start bridge");
        let port = server.port();

        // Discovery file: loopback URL without a path, the token, and 0600 permissions.
        let info: LiveBridgeInfo =
            serde_json::from_slice(&fs::read(&discovery).expect("discovery")).expect("json");
        assert_eq!(info.url, format!("http://127.0.0.1:{port}"));
        assert_eq!(info.token.expose(), token);
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            let mode = fs::metadata(&discovery).expect("meta").permissions().mode() & 0o777;
            assert_eq!(mode, 0o600);
        }

        let (base_undo, base_atoms) = {
            let e = engine.lock().expect("lock");
            (e.undo_stack.len(), e.scene.atoms.len())
        };
        let mut pushed = engine.lock().expect("lock").scene.clone();
        pushed.atoms.truncate(1);
        pushed.bonds.clear();
        assert_ne!(
            pushed.atoms.len(),
            base_atoms,
            "fixture must differ from the live scene"
        );
        let body = json!({ "scene": pushed }).to_string();

        // Missing token, wrong token, wrong scheme -> 401 and no state change.
        assert_eq!(post_scene(port, None, &body).0, 401);
        assert_eq!(post_scene(port, Some(&"0".repeat(64)), &body).0, 401);
        let basic = format!(
            "POST /api/scene HTTP/1.1\r\nAuthorization: Basic {token}\r\nContent-Length: {}\r\n\r\n{body}",
            body.len()
        );
        assert_eq!(http(port, basic.as_bytes()).0, 401);
        let health_noauth = http(port, b"GET /health HTTP/1.1\r\nHost: x\r\n\r\n");
        assert_eq!(health_noauth.0, 401);
        assert_eq!(engine.lock().expect("lock").undo_stack.len(), base_undo);

        // Authenticated health check.
        let health = http(
            port,
            format!("GET /health HTTP/1.1\r\nAuthorization: Bearer {token}\r\n\r\n").as_bytes(),
        );
        assert_eq!(health.0, 200, "{}", health.1);

        // Oversized body is refused before it is read.
        let big = format!(
            "POST /api/scene HTTP/1.1\r\nAuthorization: Bearer {token}\r\nContent-Length: {}\r\n\r\n",
            MAX_BODY_BYTES + 1
        );
        assert_eq!(http(port, big.as_bytes()).0, 413);

        // Malformed scene -> 400, no state change.
        assert_eq!(post_scene(port, Some(&token), "{\"scene\": 42}").0, 400);
        assert_eq!(engine.lock().expect("lock").undo_stack.len(), base_undo);

        // Valid token + valid scene -> 200, exactly one undo step, scene replaced.
        let (status, resp) = post_scene(port, Some(&token), &body);
        assert_eq!(status, 200, "{resp}");
        {
            let e = engine.lock().expect("lock");
            assert_eq!(e.undo_stack.len(), base_undo + 1);
            assert_eq!(e.scene.atoms.len(), 1);
        }
        // Bare SceneGraph body is accepted too.
        let bare = serde_json::to_string(&pushed).expect("json");
        assert_eq!(post_scene(port, Some(&token), &bare).0, 200);

        server.stop();
        assert!(!discovery.exists(), "discovery file removed on stop");
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn settings_update_preserves_or_clears_secret() {
        let mut s = AiSettings {
            anthropic_api_key: Some(SecretString::new("sk-ant-existing-secret-1234")),
            ..AiSettings::default()
        };
        let mut req = AiSaveSettingsRequest {
            provider: ProviderKind::AnthropicApi,
            model: Some("claude-test".into()),
            base_url: Some("  ".into()),
            api_key: Some(String::new()),
            clear_api_key: false,
        };
        apply_settings_update(&mut s, &req);
        assert_eq!(s.active_provider, ProviderKind::AnthropicApi);
        assert_eq!(s.anthropic_model, "claude-test");
        assert_eq!(s.anthropic_base_url, None);
        assert_eq!(
            s.anthropic_api_key.as_ref().map(SecretString::expose),
            Some("sk-ant-existing-secret-1234")
        );

        req.api_key = Some("sk-ant-new-secret-9999".into());
        apply_settings_update(&mut s, &req);
        assert_eq!(
            s.anthropic_api_key.as_ref().map(SecretString::expose),
            Some("sk-ant-new-secret-9999")
        );

        req.api_key = None;
        req.clear_api_key = true;
        apply_settings_update(&mut s, &req);
        assert!(s.anthropic_api_key.is_none());

        let ollama = AiSaveSettingsRequest {
            provider: ProviderKind::OllamaLocal,
            model: None,
            base_url: None,
            api_key: None,
            clear_api_key: false,
        };
        apply_settings_update(&mut s, &ollama);
        assert_eq!(s.ollama_base_url, AiSettings::default().ollama_base_url);
    }

    #[test]
    fn install_into_config_merges_and_backs_up() {
        let dir =
            std::env::temp_dir().join(format!("bondsmith-mcp-install-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        let path = dir.join("claude_desktop_config.json");
        let first = install_into_config(&path, "/opt/bondsmith-mcp").expect("fresh install");
        assert!(first.installed && first.backup_path.is_none());

        fs::write(
            &path,
            r#"{"theme":"dark","mcpServers":{"other":{"command":"x","args":[]}}}"#,
        )
        .expect("seed");
        let second = install_into_config(&path, "/opt/bondsmith-mcp").expect("merge");
        let backup = second.backup_path.expect("backup path");
        assert!(Path::new(&backup).exists());
        let merged: Value = serde_json::from_slice(&fs::read(&path).expect("read")).expect("json");
        assert_eq!(merged["theme"], "dark");
        assert_eq!(merged["mcpServers"]["other"]["command"], "x");
        assert_eq!(
            merged["mcpServers"]["bondsmith"]["command"],
            "/opt/bondsmith-mcp"
        );
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn serde_wire_names_match_typescript_unions() {
        let kinds = [
            ProviderKind::ClaudeCli,
            ProviderKind::CodexCli,
            ProviderKind::GeminiCli,
            ProviderKind::AnthropicApi,
            ProviderKind::OpenAiCompatibleApi,
            ProviderKind::GeminiApi,
            ProviderKind::OllamaLocal,
        ];
        let names: Vec<String> = kinds
            .iter()
            .map(|k| serde_json::to_string(k).expect("json"))
            .collect();
        assert_eq!(
            names.join(","),
            r#""claude_cli","codex_cli","gemini_cli","anthropic_api","open_ai_compatible_api","gemini_api","ollama_local""#
        );
        let clients = [
            McpClientKind::ClaudeDesktop,
            McpClientKind::ClaudeCode,
            McpClientKind::OpenAiCodex,
            McpClientKind::Cursor,
            McpClientKind::GeminiCli,
            McpClientKind::VsCodeWindsurf,
        ];
        let names: Vec<String> = clients
            .iter()
            .map(|k| serde_json::to_string(k).expect("json"))
            .collect();
        assert_eq!(
            names.join(","),
            r#""claude_desktop","claude_code","open_ai_codex","cursor","gemini_cli","vs_code_windsurf""#
        );
    }
}
