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
    CliLoginLaunchResult, DetectedProvider, HandoffCapsule, HandoffRequest, ImageAttachment,
    LiveBridgeInfo, LiveNmrSnapshot, McpClientKind, McpClientSnippet, ModelInfo,
    MultimodalChatMessage, ProviderKind, SecretString, StreamEvent, ToolContext,
    build_chemistry_handoff_capsule, default_live_bridge_path, default_settings_path,
    detect_available_providers, format_atom_topology_table, generate_all_client_snippets,
    is_cli_default_model_sentinel, launch_cli_login, list_models, load_settings,
    merge_mcp_server_into_json_file_returning_backup, save_settings, test_connection,
    validate_model_name as validate_ai_model_name,
};
use chem_model::SceneGraph;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use tauri::{AppHandle, Emitter, Manager, State};

use crate::commands::DesktopState;

/// Tauri event emitted after the Live MCP Bridge commits a pushed scene.
pub const SCENE_UPDATED_EVENT: &str = "bondsmith://scene-updated";
/// Tauri event emitted incrementally during [`ai_chat_stream`].
pub const AI_STREAM_EVENT: &str = "bondsmith://ai-stream";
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

/// Validates a model identifier for CLI subprocesses and direct APIs.
/// Allows `[` and `]` for context-window tags like `claude-mythos-5-2[1m]` while
/// blocking leading `-` flag injection and shell metacharacters.
pub fn validate_model_name(raw: &str) -> Result<String, String> {
    validate_ai_model_name(raw).map_err(|e| e.to_string())
}

fn resolve_cli_model_override(raw: Option<String>) -> Result<Option<String>, String> {
    let Some(m) = raw else {
        return Ok(None);
    };
    if is_cli_default_model_sentinel(&m) {
        return Ok(None);
    }
    validate_model_name(&m).map(Some)
}

/// Applies one provider's settings update in place (pure: no I/O).
/// Validates any non-empty model name before mutating `settings`.
pub fn apply_settings_update(
    settings: &mut AiSettings,
    req: &AiSaveSettingsRequest,
) -> Result<(), String> {
    let model = non_empty(req.model.as_ref());
    let base_url = non_empty(req.base_url.as_ref());
    match req.provider {
        ProviderKind::AnthropicApi => {
            let validated_model = model.as_deref().map(validate_model_name).transpose()?;
            settings.active_provider = req.provider;
            if let Some(m) = validated_model {
                settings.anthropic_model = m;
            }
            if let Some(raw_url) = req.base_url.as_ref() {
                settings.anthropic_base_url = non_empty(Some(raw_url));
            }
            settings.anthropic_api_key = next_key(
                settings.anthropic_api_key.take(),
                req.api_key.as_ref(),
                req.clear_api_key,
            );
        }
        ProviderKind::OpenAiCompatibleApi => {
            let validated_model = model.as_deref().map(validate_model_name).transpose()?;
            settings.active_provider = req.provider;
            if let Some(m) = validated_model {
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
            let validated_model = model.as_deref().map(validate_model_name).transpose()?;
            settings.active_provider = req.provider;
            if let Some(m) = validated_model {
                settings.gemini_model = m;
            }
            if let Some(raw_url) = req.base_url.as_ref() {
                settings.gemini_base_url = non_empty(Some(raw_url));
            }
            settings.gemini_api_key = next_key(
                settings.gemini_api_key.take(),
                req.api_key.as_ref(),
                req.clear_api_key,
            );
        }
        ProviderKind::OllamaLocal => {
            let validated_model = model.as_deref().map(validate_model_name).transpose()?;
            settings.active_provider = req.provider;
            if let Some(m) = validated_model {
                settings.ollama_model = m;
            }
            settings.ollama_base_url =
                base_url.unwrap_or_else(|| AiSettings::default().ollama_base_url);
        }
        ProviderKind::ClaudeCli => {
            let validated = resolve_cli_model_override(model)?;
            settings.active_provider = req.provider;
            settings.claude_cli_model = validated;
        }
        ProviderKind::CodexCli => {
            let validated = resolve_cli_model_override(model)?;
            settings.active_provider = req.provider;
            settings.codex_cli_model = validated;
        }
        ProviderKind::GeminiCli => {
            let validated = resolve_cli_model_override(model)?;
            settings.active_provider = req.provider;
            settings.gemini_cli_model = validated;
        }
    }
    Ok(())
}

/// Persists the chosen provider (secrets stay in the local `0600` settings file only).
#[tauri::command]
pub async fn ai_save_settings(req: AiSaveSettingsRequest) -> Result<AiSettingsSummary, String> {
    tauri::async_runtime::spawn_blocking(move || {
        let path = default_settings_path();
        // Never overwrite a settings file we failed to parse (it may hold the user's keys).
        let mut settings =
            load_settings(&path).map_err(|e| format!("cannot read AI settings: {e}"))?;
        apply_settings_update(&mut settings, &req)?;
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

#[derive(Debug, Clone, Deserialize)]
pub struct AiChatMsgDto {
    pub role: ChatRole,
    pub content: String,
    #[serde(default)]
    pub images: Vec<ImageAttachment>,
}

#[derive(Debug, Clone, Serialize)]
pub struct AiChatResponseDto {
    pub request_id: String,
    pub assistant_text: String,
    pub tool_calls: Vec<AiToolCallDto>,
    pub scene_changed: bool,
    pub provider_label: String,
    pub model: String,
    pub scene_note: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AiModelInfoDto {
    pub id: String,
    pub label: String,
    pub supports_vision: bool,
    pub local: bool,
}

impl From<ModelInfo> for AiModelInfoDto {
    fn from(m: ModelInfo) -> Self {
        Self {
            id: m.id,
            label: m.label,
            supports_vision: m.supports_vision,
            local: m.local,
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct AiConnectionTestDto {
    pub ok: bool,
    pub latency_ms: u64,
    pub summary: String,
    pub detected_version: Option<String>,
    pub models: Vec<AiModelInfoDto>,
}

struct ChatSnapshot {
    compound_id: String,
    scene: SceneGraph,
    summary: Value,
    selection_ids: Vec<String>,
    nmr_snapshot: Option<LiveNmrSnapshot>,
}

fn format_structure_check_summary(report: &chem_model::LintReport) -> String {
    if report.warnings.is_empty() {
        return "Structure Check warnings: None (0 errors, 0 warnings)".to_owned();
    }
    let items: Vec<String> = report
        .warnings
        .iter()
        .map(|w| {
            let sev = match w.severity {
                chem_model::WarningSeverity::Error => "ERROR",
                chem_model::WarningSeverity::Warning => "WARN",
                chem_model::WarningSeverity::Info => "INFO",
            };
            let mut refs = Vec::new();
            if !w.atom_ids.is_empty() {
                refs.push(format!("atoms: {}", w.atom_ids.join(", ")));
            }
            if !w.bond_ids.is_empty() {
                refs.push(format!("bonds: {}", w.bond_ids.join(", ")));
            }
            let target = if refs.is_empty() {
                String::new()
            } else {
                format!(" ({})", refs.join("; "))
            };
            format!("[{sev} {}] {}{target}: {}", w.code, w.title, w.message)
        })
        .collect();
    format!(
        "Structure Check warnings: {} error(s), {} warning(s) — {}",
        report.error_count,
        report.warning_count,
        items.join(" | ")
    )
}

fn redact_summary_path(raw: Option<&str>) -> Option<String> {
    let trimmed = raw?.trim();
    if trimmed.is_empty() {
        return None;
    }
    trimmed
        .rsplit(['/', '\\'])
        .find(|s| !s.is_empty())
        .map(ToOwned::to_owned)
}

fn build_study_summary_json(engine: &crate::backend::EngineCore) -> Value {
    let p = &engine.properties;
    let state_dto = engine.study_state("");
    let report = engine.current_lint_report();
    let structure_check_summary = format_structure_check_summary(&report);
    let mut nmr_experiment = engine.bruker_summary();
    if let Some(ref mut nmr_val) = nmr_experiment
        && let Some(obj) = nmr_val.as_object_mut()
        && let Some(folder) = obj.get("folder").and_then(Value::as_str).map(ToOwned::to_owned)
    {
        obj.insert(
            "folder".to_owned(),
            Value::String(redact_summary_path(Some(&folder)).unwrap_or_default()),
        );
    }
    json!({
        "source": "bondsmith_desktop",
        "document_name": state_dto.document_name,
        "document_path": redact_summary_path(state_dto.document_path.as_deref()),
        "dirty": state_dto.dirty,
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
        "compounds": state_dto.compounds,
        "compound_count": engine.slots.len(),
        "multiplets_count": engine.multiplets.len(),
        "assignments_count": engine.assignments.len(),
        "nmr_experiment": nmr_experiment,
        "warnings": report.warnings,
        "error_count": report.error_count,
        "warning_count": report.warning_count,
        "info_count": report.info_count,
        "structure_check_summary": structure_check_summary,
    })
}

fn snapshot_active(app: &AppHandle) -> Result<ChatSnapshot, String> {
    let state = app.state::<DesktopState>();
    let selection_ids = state
        .live_selection_ids
        .lock()
        .map(|g| g.clone())
        .unwrap_or_default();
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    if chem_rdkit_bridge::is_loaded() {
        engine.refresh_properties(false);
    }
    let summary = build_study_summary_json(&engine);
    let nmr_snapshot = engine.live_nmr_snapshot();
    Ok(ChatSnapshot {
        compound_id: engine.active_compound_id().to_owned(),
        scene: engine.scene.clone(),
        summary,
        selection_ids,
        nmr_snapshot,
    })
}

fn build_grounded_tool_context(snap: &ChatSnapshot) -> ToolContext {
    let workspace_root = bondsmith_ai::tools::resolve_workspace_root(None);
    let _ = std::fs::create_dir_all(&workspace_root);

    let mut ctx = ToolContext::new()
        .with_scene(snap.scene.clone())
        .with_exporter(Arc::new(ChemRenderExporter::new()))
        .with_workspace_root(workspace_root.clone())
        .with_allowed_export_dir(workspace_root)
        .with_live_selection_ids(snap.selection_ids.clone());
    if let Ok(scene_json) = serde_json::to_string(&snap.scene) {
        ctx = ctx.with_live_scene_json(scene_json);
    }
    if !snap.scene.atoms.is_empty() {
        ctx = ctx.with_live_atom_topology(format_atom_topology_table(&snap.scene));
    }
    if let Some(ref nmr) = snap.nmr_snapshot {
        ctx = ctx.with_live_nmr_snapshot(nmr.clone());
    }
    if let Some(warnings_val) = snap.summary.get("warnings")
        && let Ok(warnings) =
            serde_json::from_value::<Vec<chem_model::StructureWarning>>(warnings_val.clone())
    {
        ctx = ctx.with_live_warnings(warnings);
    }
    ctx.active_study_summary = Some(snap.summary.clone());
    ctx
}

fn commit_ai_mutated_scene(
    app: &AppHandle,
    snap_compound_id: &str,
    original: &SceneGraph,
    mutated: Option<&SceneGraph>,
) -> Result<(bool, Option<String>), String> {
    let Some(next) = mutated.filter(|s| *s != original) else {
        return Ok((false, None));
    };
    let state = app.state::<DesktopState>();
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    if engine.active_compound_id() != snap_compound_id {
        return Ok((
            false,
            Some(
                "AI edit not applied: the active compound changed while the assistant was working"
                    .to_owned(),
            ),
        ));
    }
    match engine.commit_external_scene(next.clone(), "AI Assistant edit") {
        Ok(receipt) => {
            engine.refresh_properties(true);
            let msg = receipt.message;
            drop(engine);
            let _ = app.emit(
                SCENE_UPDATED_EVENT,
                json!({ "source": "ai_assistant", "message": msg }),
            );
            Ok((true, None))
        }
        Err(e) => Ok((false, Some(format!("AI edit rejected: {e}")))),
    }
}

/// Runs one assistant turn with the shared chemistry/NMR tool engine grounded in the live
/// canvas scene, selection, atom topology, and live processed 1D NMR spectrum.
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

        let original = snap.scene.clone();
        let mut ctx = build_grounded_tool_context(&snap);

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

        let (scene_changed, scene_note) = commit_ai_mutated_scene(
            &app,
            &snap.compound_id,
            &original,
            resp.mutated_scene.as_ref(),
        )?;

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

struct CancelCleanup {
    id: String,
    token: Arc<AtomicBool>,
    map: Arc<std::sync::Mutex<BTreeMap<String, Arc<AtomicBool>>>>,
}

impl Drop for CancelCleanup {
    fn drop(&mut self) {
        if let Ok(mut map) = self.map.lock()
            && map
                .get(&self.id)
                .is_some_and(|cur| Arc::ptr_eq(cur, &self.token))
        {
            map.remove(&self.id);
        }
    }
}

fn register_cancel_token(
    map: &Arc<std::sync::Mutex<BTreeMap<String, Arc<AtomicBool>>>>,
    id: &str,
) -> Result<(Arc<AtomicBool>, CancelCleanup), String> {
    let cancel = Arc::new(AtomicBool::new(false));
    {
        let mut tokens = map
            .lock()
            .map_err(|_| "ai_cancel_tokens lock poisoned".to_owned())?;
        if let Some(prev) = tokens.insert(id.to_owned(), Arc::clone(&cancel)) {
            prev.store(true, Ordering::Relaxed);
        }
    }
    let cleanup = CancelCleanup {
        id: id.to_owned(),
        token: Arc::clone(&cancel),
        map: Arc::clone(map),
    };
    Ok((cancel, cleanup))
}

/// Streaming multimodal AI chat emitting `"bondsmith://ai-stream"` events (`delta`,
/// `tool_start`, `tool_finish`, `done`, `error`) with immediate per-request cancellation.
#[tauri::command]
pub async fn ai_chat_stream(
    request_id: String,
    messages: Vec<AiChatMsgDto>,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<AiChatResponseDto, String> {
    let req_id = request_id.trim().to_owned();
    if req_id.is_empty() {
        return Err("request_id cannot be empty".into());
    }
    let mm_messages: Vec<MultimodalChatMessage> = messages
        .into_iter()
        .filter(|m| m.role != ChatRole::System && (!m.content.trim().is_empty() || !m.images.is_empty()))
        .map(|m| MultimodalChatMessage {
            role: m.role,
            content: m.content,
            images: m.images,
        })
        .collect();
    if mm_messages.is_empty() {
        return Err("messages cannot be empty".into());
    }

    let snap = snapshot_active(&app)?;
    let (cancel, cleanup) = register_cancel_token(&state.ai_cancel_tokens, &req_id)?;

    let app_for_task = app.clone();
    let req_id_for_task = req_id.clone();
    tauri::async_runtime::spawn_blocking(move || {
        let _cleanup = cleanup;

        let (settings, _) = load_settings_or_default();
        let original = snap.scene.clone();
        let mut ctx = build_grounded_tool_context(&snap);

        let app_emit = app_for_task.clone();
        let id_emit = req_id_for_task.clone();
        let cancel_check = Arc::clone(&cancel);
        let client = AiClient::new();
        let resp = client.chat_stream_multimodal(
            &settings,
            &mm_messages,
            &mut ctx,
            cancel,
            move |ev| match ev {
                StreamEvent::Delta { text } => {
                    let _ = app_emit.emit(
                        AI_STREAM_EVENT,
                        json!({ "request_id": id_emit, "kind": "delta", "text": text }),
                    );
                }
                StreamEvent::ThinkingDelta { text } => {
                    let _ = app_emit.emit(
                        AI_STREAM_EVENT,
                        json!({ "request_id": id_emit, "kind": "thinking_delta", "text": text }),
                    );
                }
                StreamEvent::Status { phase } => {
                    let _ = app_emit.emit(
                        AI_STREAM_EVENT,
                        json!({ "request_id": id_emit, "kind": "status", "phase": phase }),
                    );
                }
                StreamEvent::ToolStart { name } => {
                    let _ = app_emit.emit(
                        AI_STREAM_EVENT,
                        json!({ "request_id": id_emit, "kind": "tool_start", "name": name }),
                    );
                }
                StreamEvent::ToolFinish { name, summary } => {
                    let _ = app_emit.emit(
                        AI_STREAM_EVENT,
                        json!({
                            "request_id": id_emit,
                            "kind": "tool_finish",
                            "name": name,
                            "summary": summary
                        }),
                    );
                }
                StreamEvent::Error { message } => {
                    let _ = app_emit.emit(
                        AI_STREAM_EVENT,
                        json!({ "request_id": id_emit, "kind": "error", "message": message }),
                    );
                }
                // Defer emitting `done` until after any mutated_scene is committed to EngineCore.
                StreamEvent::Done { .. } => {}
            },
        );

        let resp = resp.map_err(|e| e.to_string())?;
        if cancel_check.load(Ordering::SeqCst) {
            return Err(bondsmith_ai::AiError::Cancelled.to_string());
        }
        let tool_calls = resp
            .tool_calls_made
            .iter()
            .map(|t| AiToolCallDto {
                name: t.name.clone(),
                summary: t.summary.clone(),
                ok: t.ok,
            })
            .collect();

        let (scene_changed, scene_note) = commit_ai_mutated_scene(
            &app_for_task,
            &snap.compound_id,
            &original,
            resp.mutated_scene.as_ref(),
        )?;

        let dto = AiChatResponseDto {
            request_id: req_id_for_task.clone(),
            assistant_text: resp.text,
            tool_calls,
            scene_changed,
            provider_label: resp.provider.display_name().to_owned(),
            model: resp.model,
            scene_note,
        };
        let _ = app_for_task.emit(
            AI_STREAM_EVENT,
            json!({
                "request_id": req_id_for_task,
                "kind": "done",
                "response": &dto
            }),
        );
        Ok(dto)
    })
    .await
    .map_err(|e| format!("streaming assistant task failed: {e}"))?
}

/// Cancels an in-flight [`ai_chat_stream`] request by setting its atomic cancel token.
#[tauri::command]
pub fn ai_chat_cancel(
    request_id: String,
    state: State<'_, DesktopState>,
) -> Result<bool, String> {
    let tokens = state
        .ai_cancel_tokens
        .lock()
        .map_err(|_| "ai_cancel_tokens lock poisoned".to_owned())?;
    if let Some(flag) = tokens.get(request_id.trim()) {
        flag.store(true, Ordering::SeqCst);
        Ok(true)
    } else {
        Ok(false)
    }
}

/// Discovers live or curated models for the active BYO AI provider.
#[tauri::command]
pub async fn ai_list_models() -> Result<Vec<AiModelInfoDto>, String> {
    tauri::async_runtime::spawn_blocking(|| {
        let (settings, _) = load_settings_or_default();
        list_models(&settings)
            .map(|list| list.into_iter().map(AiModelInfoDto::from).collect())
            .map_err(|e| e.to_string())
    })
    .await
    .map_err(|e| format!("list_models task failed: {e}"))?
}

/// Tests connectivity / authentication for the active BYO AI provider.
#[tauri::command]
pub async fn ai_test_connection() -> Result<AiConnectionTestDto, String> {
    tauri::async_runtime::spawn_blocking(|| {
        let (settings, _) = load_settings_or_default();
        let res = test_connection(&settings);
        AiConnectionTestDto {
            ok: res.ok,
            latency_ms: res.latency_ms,
            summary: res.summary,
            detected_version: res.detected_version,
            models: res.models.into_iter().map(AiModelInfoDto::from).collect(),
        }
    })
    .await
    .map_err(|e| format!("test_connection task failed: {e}"))
}

/// Syncs the current canvas selection IDs so AI chats and `GET /api/selection` stay live-grounded.
#[tauri::command]
pub fn ai_update_selection(
    selection_ids: Vec<String>,
    state: State<'_, DesktopState>,
) -> Result<(), String> {
    let mut guard = state
        .live_selection_ids
        .lock()
        .map_err(|_| "live_selection_ids lock poisoned".to_owned())?;
    *guard = selection_ids;
    Ok(())
}

/// Builds a deterministic, grounded Chemistry Handoff Capsule for `/compact` or
/// mid-conversation model/provider switching, pinning engine-verified live canvas/NMR facts.
#[tauri::command]
pub async fn ai_compact_handoff(
    req: HandoffRequest,
    app: AppHandle,
) -> Result<HandoffCapsule, String> {
    let snap = snapshot_active(&app).ok();
    tauri::async_runtime::spawn_blocking(move || {
        let ctx = snap.as_ref().map(build_grounded_tool_context);
        build_chemistry_handoff_capsule(&req, ctx.as_ref())
    })
    .await
    .map_err(|e| format!("handoff compaction task failed: {e}"))
}

/// Launches the official local subscription CLI's browser sign-in flow (`claude auth login`,
/// `codex login`, or `gemini`) so users can connect their existing subscription in 1 click.
#[tauri::command]
pub async fn ai_launch_cli_login(provider: ProviderKind) -> Result<CliLoginLaunchResult, String> {
    tauri::async_runtime::spawn_blocking(move || {
        let (settings, _) = load_settings_or_default();
        launch_cli_login(provider, &settings).map_err(|e| e.to_string())
    })
    .await
    .map_err(|e| format!("cli login launcher task failed: {e}"))?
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

/// Discovers `(command, args, found)` for MCP client configs:
/// prefers explicit override, AppImage binary with `["--mcp"]`, or sibling `bondsmith-mcp` wrapper
/// (`args = []`), falling back to the single multi-call `bondsmith-desktop` binary with `["--mcp"]`.
pub fn discover_mcp_command(settings_override: Option<&str>) -> (String, Vec<String>, bool) {
    if let Some(p) = settings_override.map(str::trim).filter(|p| !p.is_empty())
        && Path::new(p).is_file()
    {
        return (p.to_owned(), Vec::new(), true);
    }
    if let Some(appimage) = std::env::var_os("APPIMAGE") {
        let p = PathBuf::from(&appimage);
        if p.is_file() {
            return (
                p.to_string_lossy().into_owned(),
                vec!["--mcp".to_owned()],
                true,
            );
        }
    }
    let (bin, found) = discover_mcp_binary(settings_override);
    if found {
        return (bin, Vec::new(), true);
    }
    let running_in_appimage = std::env::var_os("APPIMAGE").is_some();
    if let Ok(exe) = std::env::current_exe() {
        let exe = exe.canonicalize().unwrap_or(exe);
        let in_deps = exe
            .parent()
            .and_then(|p| p.file_name())
            .and_then(|n| n.to_str())
            == Some("deps");
        if !running_in_appimage && !is_ephemeral_appimage_mount(&exe) && !in_deps && exe.is_file() {
            return (
                exe.to_string_lossy().into_owned(),
                vec!["--mcp".to_owned()],
                true,
            );
        }
    }
    (bin, Vec::new(), false)
}

fn generate_snippets_with_args(command: &str, args: &[String]) -> Vec<McpClientSnippet> {
    let mut snippets = generate_all_client_snippets(command);
    if args.is_empty() {
        return snippets;
    }
    let json_args = serde_json::to_string(args).unwrap_or_else(|_| "[\"--mcp\"]".to_owned());
    let joined_cli = args.join(" ");
    for s in &mut snippets {
        match s.format.as_str() {
            "json" => {
                s.snippet = s
                    .snippet
                    .replace("\"args\": []", &format!("\"args\": {json_args}"));
            }
            "toml" => {
                s.snippet = s
                    .snippet
                    .replace("args = []", &format!("args = {json_args}"));
            }
            "shell" => {
                s.snippet = format!("{} {joined_cli}", s.snippet);
            }
            _ => {}
        }
    }
    snippets
}

#[derive(Debug, Clone, Serialize)]
pub struct McpHubInfo {
    pub binary_path: String,
    pub binary_args: Vec<String>,
    pub binary_found: bool,
    pub live_bridge_enabled: bool,
    pub live_bridge_port: Option<u16>,
    pub snippets: Vec<McpClientSnippet>,
}

#[tauri::command]
pub fn mcp_get_hub_info(state: State<'_, DesktopState>) -> Result<McpHubInfo, String> {
    let (settings, _) = load_settings_or_default();
    let (binary_path, binary_args, binary_found) =
        discover_mcp_command(settings.mcp_binary_path.as_deref());
    let port = state
        .live_bridge
        .lock()
        .map_err(|_| "live bridge lock poisoned".to_owned())?
        .as_ref()
        .map(LiveBridgeServer::port);
    Ok(McpHubInfo {
        snippets: generate_snippets_with_args(&binary_path, &binary_args),
        binary_path,
        binary_args,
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
    install_into_config_with_args(path, binary_path, &[])
}

/// Merges `mcpServers.bondsmith` with explicit `args` (e.g. `["--mcp"]` for single-binary mode).
pub fn install_into_config_with_args(
    path: &Path,
    binary_path: &str,
    args: &[String],
) -> Result<McpInstallResult, String> {
    let backup_path = merge_mcp_server_into_json_file_returning_backup(
        path,
        "bondsmith",
        binary_path,
        args,
        &BTreeMap::new(),
    )
    .map_err(|e| e.to_string())?
    .map(|p| p.to_string_lossy().into_owned());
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
    let (binary_path, binary_args, _) = discover_mcp_command(settings.mcp_binary_path.as_deref());
    install_into_config_with_args(&path, &binary_path, &binary_args)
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
            let server = LiveBridgeServer::start_bidirectional(
                token,
                app_scene_sink(app.clone()),
                app_read_handlers(app),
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

/// Type aliases for authenticated read closures backing `GET /api/{study,scene,selection,nmr}`.
pub type StudyReader = Arc<dyn Fn() -> Result<Value, String> + Send + Sync>;
pub type SceneReader = Arc<dyn Fn() -> Result<SceneGraph, String> + Send + Sync>;
pub type SelectionReader = Arc<dyn Fn() -> Result<Vec<String>, String> + Send + Sync>;
pub type NmrReader = Arc<dyn Fn() -> Result<Option<LiveNmrSnapshot>, String> + Send + Sync>;

/// Authenticated read handlers backing `GET /api/{study,scene,selection,nmr}`.
#[derive(Clone, Default)]
pub struct LiveBridgeReadHandlers {
    pub get_study: Option<StudyReader>,
    pub get_scene: Option<SceneReader>,
    pub get_selection: Option<SelectionReader>,
    pub get_nmr: Option<NmrReader>,
}

/// Production read handlers querying live `DesktopState`.
fn app_read_handlers(app: AppHandle) -> LiveBridgeReadHandlers {
    let app_study = app.clone();
    let app_scene = app.clone();
    let app_sel = app.clone();
    let app_nmr = app;
    LiveBridgeReadHandlers {
        get_study: Some(Arc::new(move || {
            let state = app_study.state::<DesktopState>();
            let mut engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            if chem_rdkit_bridge::is_loaded() {
                engine.refresh_properties(false);
            }
            Ok(build_study_summary_json(&engine))
        })),
        get_scene: Some(Arc::new(move || {
            let state = app_scene.state::<DesktopState>();
            let engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            Ok(engine.scene.clone())
        })),
        get_selection: Some(Arc::new(move || {
            let state = app_sel.state::<DesktopState>();
            let guard = state
                .live_selection_ids
                .lock()
                .map_err(|_| "live_selection_ids lock poisoned".to_owned())?;
            Ok(guard.clone())
        })),
        get_nmr: Some(Arc::new(move || {
            let state = app_nmr.state::<DesktopState>();
            let engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            Ok(engine.live_nmr_snapshot())
        })),
    }
}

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
    let mut diff = 0u8;
    for (&x, &y) in a.iter().zip(b) {
        diff = std::hint::black_box(diff | (x ^ y));
    }
    std::hint::black_box(diff) == 0
}

/// Writes `bytes` to `path` with `0600` permissions on Unix (atomic random-UUID temp + rename).
fn write_private_file(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent)?;
    }
    let mut attempts = 0usize;
    let tmp = loop {
        attempts += 1;
        let candidate = path.with_extension(format!("json.tmp-{}", uuid::Uuid::new_v4()));
        let mut opts = fs::OpenOptions::new();
        opts.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt as _;
            opts.mode(0o600);
        }
        match opts.open(&candidate) {
            Ok(mut f) => {
                if let Err(e) = f.write_all(bytes).and_then(|()| f.sync_all()) {
                    drop(f);
                    let _ = fs::remove_file(&candidate);
                    return Err(e);
                }
                break candidate;
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists && attempts < 16 => continue,
            Err(e) => return Err(e),
        }
    };
    if let Err(e) = fs::rename(&tmp, path) {
        let _ = fs::remove_file(&tmp);
        return Err(e);
    }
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
        Self::start_bidirectional(
            token,
            sink,
            LiveBridgeReadHandlers::default(),
            discovery_path,
        )
    }

    /// Starts the bidirectional Live Bridge supporting both `POST /api/scene` and authenticated
    /// `GET /api/{study,scene,selection,nmr}`.
    pub fn start_bidirectional(
        token: String,
        sink: SceneSink,
        readers: LiveBridgeReadHandlers,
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
        let readers = Arc::new(readers);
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
                    let readers = Arc::clone(&readers);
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
                            handle_connection(stream, port, &tok, &sink, &readers);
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

    fn headers_named<'a>(&'a self, name: &'a str) -> impl Iterator<Item = &'a str> {
        self.headers
            .iter()
            .filter(move |(k, _)| k.eq_ignore_ascii_case(name))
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

fn write_response(stream: &mut TcpStream, status: u16, payload: &str) {
    let reason = match status {
        200 => "OK",
        400 => "Bad Request",
        401 => "Unauthorized",
        403 => "Forbidden",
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

fn error_body(msg: &str) -> String {
    json!({ "ok": false, "error": msg }).to_string()
}

fn is_matching_bound_port(p: &str, bound_port: u16) -> bool {
    !p.is_empty()
        && p.bytes().all(|b| b.is_ascii_digit())
        && p.parse::<u16>().is_ok_and(|n| n > 0 && n == bound_port)
}

/// Returns `true` only when `Host` names loopback (`127.0.0.1`, `localhost`, or `[::1]`) and,
/// whenever a port is present, matches the server's bound `bound_port` — blocks DNS-rebinding
/// and cross-port requests from untrusted browser origins.
fn is_loopback_host(raw: &str, bound_port: u16) -> bool {
    let h = raw.trim();
    if h.is_empty() {
        return false;
    }
    if let Some(rest) = h.strip_prefix('[') {
        let Some((addr, after)) = rest.split_once(']') else {
            return false;
        };
        let port_ok = after.is_empty()
            || after
                .strip_prefix(':')
                .is_some_and(|p| is_matching_bound_port(p, bound_port));
        return port_ok && addr.eq_ignore_ascii_case("::1");
    }
    let (host, port_ok) = match h.split_once(':') {
        Some((host, port)) => (host, is_matching_bound_port(port, bound_port)),
        None => (h, true),
    };
    port_ok && (host == "127.0.0.1" || host.eq_ignore_ascii_case("localhost"))
}

#[derive(Serialize)]
struct ApiNmrResponse<'a> {
    ok: bool,
    nmr: Option<&'a LiveNmrSnapshot>,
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

fn handle_connection(
    mut stream: TcpStream,
    bound_port: u16,
    token: &str,
    sink: &SceneSink,
    readers: &LiveBridgeReadHandlers,
) {
    let deadline = Instant::now() + STREAM_TIMEOUT;
    let _ = stream.set_read_timeout(Some(STREAM_TIMEOUT));
    let _ = stream.set_write_timeout(Some(STREAM_TIMEOUT));
    let (status, body) = match read_head(&mut stream, deadline) {
        Ok(req) => route(&mut stream, &req, bound_port, token, sink, readers, deadline),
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
    bound_port: u16,
    token: &str,
    sink: &SceneSink,
    readers: &LiveBridgeReadHandlers,
    deadline: Instant,
) -> (u16, String) {
    // Reject HTTP request-smuggling framing headers unconditionally.
    if req.header("transfer-encoding").is_some() {
        return (400, error_body("Transfer-Encoding header is not permitted"));
    }
    if req.headers_named("content-length").count() > 1 {
        return (400, error_body("duplicate Content-Length headers rejected"));
    }

    // DNS-rebinding & cross-origin defense BEFORE authentication.
    if req.header("origin").is_some() {
        return (403, error_body("browser Origin header is not permitted"));
    }
    let mut hosts = req.headers_named("host");
    let Some(host) = hosts.next() else {
        return (403, error_body("missing Host header rejected"));
    };
    if hosts.next().is_some() {
        return (403, error_body("duplicate Host headers rejected"));
    }
    if !is_loopback_host(host, bound_port) {
        return (403, error_body("non-loopback Host header rejected"));
    }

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
            json!({ "ok": true, "app": "BondSmith", "version": env!("CARGO_PKG_VERSION") })
                .to_string(),
        ),
        ("GET", "/api/study") => match &readers.get_study {
            Some(f) => match f() {
                Ok(val) => (200, val.to_string()),
                Err(e) => (500, error_body(&e)),
            },
            None => (503, error_body("study reader unavailable")),
        },
        ("GET", "/api/scene") => match &readers.get_scene {
            Some(f) => match f() {
                Ok(scene) => (200, json!({ "ok": true, "scene": scene }).to_string()),
                Err(e) => (500, error_body(&e)),
            },
            None => (503, error_body("scene reader unavailable")),
        },
        ("GET", "/api/selection") => match &readers.get_selection {
            Some(f) => match f() {
                Ok(selection) => (
                    200,
                    json!({ "ok": true, "selection": selection }).to_string(),
                ),
                Err(e) => (500, error_body(&e)),
            },
            None => (503, error_body("selection reader unavailable")),
        },
        ("GET", "/api/nmr") => match &readers.get_nmr {
            Some(f) => match f() {
                Ok(Some(nmr)) => match serde_json::to_string(&ApiNmrResponse {
                    ok: true,
                    nmr: Some(&nmr),
                }) {
                    Ok(payload) => (200, payload),
                    Err(e) => (500, error_body(&format!("NMR serialization failed: {e}"))),
                },
                Ok(None) => (404, error_body("no NMR spectrum loaded")),
                Err(e) => (500, error_body(&e)),
            },
            None => (503, error_body("nmr reader unavailable")),
        },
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
                Ok(message) => (200, json!({ "ok": true, "message": message }).to_string()),
                Err(e) => (409, error_body(&e)),
            }
        }
        (
            _,
            "/health" | "/api/study" | "/api/scene" | "/api/selection" | "/api/nmr",
        ) => (405, error_body("method not allowed")),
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
            "POST /api/scene HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nAuthorization: Basic {token}\r\nContent-Length: {}\r\n\r\n{body}",
            body.len()
        );
        assert_eq!(http(port, basic.as_bytes()).0, 401);
        let health_noauth = http(port, b"GET /health HTTP/1.1\r\nHost: 127.0.0.1\r\n\r\n");
        assert_eq!(health_noauth.0, 401);
        // DNS-rebinding & Origin header rejections fire BEFORE auth (403 Forbidden).
        let missing_host = http(
            port,
            format!("GET /health HTTP/1.1\r\nAuthorization: Bearer {token}\r\n\r\n").as_bytes(),
        );
        assert_eq!(missing_host.0, 403, "missing Host header must return 403");
        let dup_host = http(
            port,
            format!(
                "GET /health HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nHost: 127.0.0.1:{port}\r\nAuthorization: Bearer {token}\r\n\r\n"
            )
            .as_bytes(),
        );
        assert_eq!(dup_host.0, 403, "duplicate Host headers must return 403");
        let overflow_port = http(
            port,
            format!(
                "GET /health HTTP/1.1\r\nHost: 127.0.0.1:65536\r\nAuthorization: Bearer {token}\r\n\r\n"
            )
            .as_bytes(),
        );
        assert_eq!(overflow_port.0, 403, "non-u16 port must return 403");
        let bad_host = http(
            port,
            format!(
                "GET /health HTTP/1.1\r\nHost: evil.example:12345\r\nAuthorization: Bearer {token}\r\n\r\n"
            )
            .as_bytes(),
        );
        assert_eq!(bad_host.0, 403);
        let with_origin = http(
            port,
            format!(
                "GET /health HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nOrigin: http://evil.example\r\nAuthorization: Bearer {token}\r\n\r\n"
            )
            .as_bytes(),
        );
        assert_eq!(with_origin.0, 403);
        assert_eq!(engine.lock().expect("lock").undo_stack.len(), base_undo);

        // Authenticated health check.
        let health = http(
            port,
            format!(
                "GET /health HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nAuthorization: Bearer {token}\r\n\r\n"
            )
            .as_bytes(),
        );
        assert_eq!(health.0, 200, "{}", health.1);

        // Oversized body is refused before it is read.
        let big = format!(
            "POST /api/scene HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nAuthorization: Bearer {token}\r\nContent-Length: {}\r\n\r\n",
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
        apply_settings_update(&mut s, &req).expect("apply anthropic settings");
        assert_eq!(s.active_provider, ProviderKind::AnthropicApi);
        assert_eq!(s.anthropic_model, "claude-test");
        assert_eq!(s.anthropic_base_url, None);
        assert_eq!(
            s.anthropic_api_key.as_ref().map(SecretString::expose),
            Some("sk-ant-existing-secret-1234")
        );

        req.api_key = Some("sk-ant-new-secret-9999".into());
        apply_settings_update(&mut s, &req).expect("apply updated anthropic key");
        assert_eq!(
            s.anthropic_api_key.as_ref().map(SecretString::expose),
            Some("sk-ant-new-secret-9999")
        );

        req.api_key = None;
        req.clear_api_key = true;
        apply_settings_update(&mut s, &req).expect("clear anthropic key");
        assert!(s.anthropic_api_key.is_none());

        let ollama = AiSaveSettingsRequest {
            provider: ProviderKind::OllamaLocal,
            model: None,
            base_url: None,
            api_key: None,
            clear_api_key: false,
        };
        apply_settings_update(&mut s, &ollama).expect("apply ollama settings");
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

    #[test]
    fn v03_bidirectional_live_bridge_serves_authenticated_study_scene_selection_and_nmr() {
        let engine = Arc::new(Mutex::new(EngineCore::new()));
        let selection = Arc::new(Mutex::new(vec!["a_1".to_owned(), "b_1".to_owned()]));
        let token = generate_token().expect("token");

        let e_study = Arc::clone(&engine);
        let e_scene = Arc::clone(&engine);
        let sel_read = Arc::clone(&selection);
        let e_nmr = Arc::clone(&engine);
        let readers = LiveBridgeReadHandlers {
            get_study: Some(Arc::new(move || {
                let e = e_study.lock().map_err(|_| "poisoned".to_owned())?;
                Ok(build_study_summary_json(&e))
            })),
            get_scene: Some(Arc::new(move || {
                let e = e_scene.lock().map_err(|_| "poisoned".to_owned())?;
                Ok(e.scene.clone())
            })),
            get_selection: Some(Arc::new(move || {
                let s = sel_read.lock().map_err(|_| "poisoned".to_owned())?;
                Ok(s.clone())
            })),
            get_nmr: Some(Arc::new(move || {
                let e = e_nmr.lock().map_err(|_| "poisoned".to_owned())?;
                Ok(e.live_nmr_snapshot())
            })),
        };

        let mut server = LiveBridgeServer::start_bidirectional(
            token.clone(),
            engine_sink(&engine),
            readers,
            None,
        )
        .expect("start bidirectional bridge");
        let port = server.port();

        // Unauthenticated requests to all 4 GET endpoints must return 401.
        for ep in ["/api/study", "/api/scene", "/api/selection", "/api/nmr"] {
            let raw = format!("GET {ep} HTTP/1.1\r\nHost: 127.0.0.1\r\n\r\n");
            assert_eq!(http(port, raw.as_bytes()).0, 401, "unauth {ep}");
        }

        let info = LiveBridgeInfo {
            url: format!("http://127.0.0.1:{port}"),
            token: SecretString::new(token.clone()),
            pid: Some(std::process::id()),
        };

        // Authenticated GET /api/study, /api/scene, /api/selection succeed via bondsmith_ai helpers.
        let study = bondsmith_ai::fetch_live_study(&info).expect("fetch_live_study");
        assert_eq!(study["compound_id"], "cmpd_001");
        assert_eq!(study["atoms"], 13);
        assert!(
            study["warnings"].is_array(),
            "GET /api/study must include warnings array"
        );
        assert!(study["error_count"].is_u64());
        assert!(study["warning_count"].is_u64());
        assert!(
            study["structure_check_summary"]
                .as_str()
                .is_some_and(|s| s.starts_with("Structure Check warnings:"))
        );

        let scene = bondsmith_ai::fetch_live_scene(&info).expect("fetch_live_scene");
        assert_eq!(scene.atoms.len(), 13);

        let sel = bondsmith_ai::fetch_live_selection(&info).expect("fetch_live_selection");
        assert_eq!(sel, vec!["a_1".to_owned(), "b_1".to_owned()]);

        // Push a pentavalent carbon, validate, and verify GET /api/study exposes live warnings.
        if chem_rdkit_bridge::bridge().is_ok() {
            use chem_model::{AtomId, BondId, BondOrder, SceneAtom, SceneBond};
            let mut bad = SceneGraph::new("acs_journal_14_4pt");
            bad.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
            for i in 2..=6u64 {
                let ang = ((i - 2) as f64) * std::f64::consts::TAU / 5.0;
                bad.atoms.push(SceneAtom::new(
                    AtomId(i),
                    "C",
                    14.4 * ang.cos(),
                    14.4 * ang.sin(),
                ));
                bad.bonds.push(SceneBond::new(
                    BondId(i - 1),
                    AtomId(1),
                    AtomId(i),
                    BondOrder::Single,
                ));
            }
            {
                let mut e = engine.lock().unwrap();
                e.commit_external_scene(bad, "seed pentavalent carbon")
                    .unwrap();
                e.validate_active_structure();
            }
            let study_bad = bondsmith_ai::fetch_live_study(&info).expect("fetch_live_study bad");
            let warns = study_bad["warnings"]
                .as_array()
                .expect("warnings array on GET /api/study");
            assert!(
                !warns.is_empty(),
                "expected non-empty warnings on pentavalent carbon"
            );
            assert!(study_bad["error_count"].as_u64().unwrap_or(0) >= 1);
            assert!(
                warns.iter().any(|w| {
                    w["atom_ids"]
                        .as_array()
                        .is_some_and(|ids| ids.iter().any(|id| id == "a_1"))
                }),
                "expected warning targeting a_1 in GET /api/study: {warns:?}"
            );
        }

        // Before loading NMR, GET /api/nmr returns 404 -> fetch_live_nmr returns None.
        assert!(bondsmith_ai::fetch_live_nmr(&info).is_none());

        // Load a real BMRB 1D spectrum and verify GET /api/nmr returns a compact live snapshot!
        let fixtures = EngineCore::list_dev_bmrb_fixtures();
        if let Some(f_1h) = fixtures.iter().find(|f| f.id == "bmse000427_1H") {
            engine.lock().unwrap().open_bruker_1d(&f_1h.path).unwrap();
            let nmr = bondsmith_ai::fetch_live_nmr(&info).expect("fetch_live_nmr after load");
            assert!(nmr.ppm_axis.is_empty(), "compact snapshot omits redundant ppm_axis");
            assert!(nmr.offset_ppm.is_some() && nmr.sw_ppm.is_some());
            assert_eq!(nmr.resolved_ppm_axis().len(), nmr.intensity.len());
            assert!(nmr.intensity.len() >= 16_384);
            assert!(nmr.nucleus.contains("1H"));
        }

        server.stop();
    }

    #[test]
    fn v03_normalize_open_path_handles_file_urls_and_skips_flags() {
        assert_eq!(
            crate::normalize_open_path("file:///Users/chemist/My%20Study.chemz").as_deref(),
            Some("/Users/chemist/My Study.chemz")
        );
        assert_eq!(
            crate::normalize_open_path("/tmp/test.chemz").as_deref(),
            Some("/tmp/test.chemz")
        );
        assert_eq!(crate::normalize_open_path("--smoke-startup"), None);
        assert_eq!(crate::normalize_open_path("-psn_0_123456"), None);
    }

    #[test]
    fn r3_cancel_token_duplicate_request_id_and_drop_safety() {
        let map = Arc::new(Mutex::new(BTreeMap::<String, Arc<AtomicBool>>::new()));
        let (tok1, cleanup1) = register_cancel_token(&map, "req-dup").expect("first");
        assert!(!tok1.load(Ordering::Relaxed));

        let (tok2, cleanup2) = register_cancel_token(&map, "req-dup").expect("second");
        assert!(
            tok1.load(Ordering::Relaxed),
            "displaced duplicate request_id token must be cancelled"
        );
        assert!(!tok2.load(Ordering::Relaxed));

        // Dropping the older cleanup must NOT remove the newer token from the map.
        drop(cleanup1);
        {
            let guard = map.lock().unwrap();
            let cur = guard.get("req-dup").expect("newer token still registered");
            assert!(Arc::ptr_eq(cur, &tok2));
        }

        // Dropping the active cleanup removes it cleanly.
        drop(cleanup2);
        assert!(map.lock().unwrap().is_empty());
    }

    #[test]
    fn r3_dns_rebinding_host_validator() {
        let bound_port = 49152;
        for ok in [
            "127.0.0.1",
            "127.0.0.1:49152",
            "localhost",
            "LOCALHOST:49152",
            "[::1]",
            "[::1]:49152",
        ] {
            assert!(
                is_loopback_host(ok, bound_port),
                "should accept loopback host `{ok}`"
            );
        }
        for bad in [
            "",
            "evil.com",
            "evil.com:49152",
            "127.0.0.1.evil.com",
            "localhost.evil.com",
            "127.0.0.1:8080",
            "LOCALHOST:8080",
            "[::1]:12345",
            "127.0.0.1:notaport",
            "127.0.0.1:0",
            "127.0.0.1:65536",
            "127.0.0.1:99999999999",
            "127.0.0.1:+80",
            "[::1]:65536",
            "[::1]:0",
            "[::1]evil",
            "0.0.0.0",
        ] {
            assert!(
                !is_loopback_host(bad, bound_port),
                "should reject hostile or mismatched-port host `{bad}`"
            );
        }
    }

    #[cfg(unix)]
    #[test]
    fn r3_install_into_config_symlink_refusal_and_non_clobbering_0600_backups() {
        use std::os::unix::fs::{PermissionsExt as _, symlink};

        let dir = std::env::temp_dir().join(format!(
            "bondsmith-mcp-symlink-backup-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        let real_dir = dir.join("real");
        let link_dir = dir.join("link");
        fs::create_dir_all(&real_dir).unwrap();
        fs::create_dir_all(&link_dir).unwrap();

        let real_cfg = real_dir.join("real_mcp.json");
        fs::write(&real_cfg, r#"{"mcpServers":{}}"#).unwrap();
        fs::set_permissions(&real_cfg, fs::Permissions::from_mode(0o644)).unwrap();
        let link_cfg = link_dir.join("claude_desktop_config.json");
        symlink(&real_cfg, &link_cfg).unwrap();

        // P0-BS-1: Symlinked config path MUST be refused without modifying target
        assert!(
            install_into_config_with_args(&link_cfg, "/opt/bondsmith", &["--mcp".to_owned()])
                .is_err(),
            "install_into_config_with_args must refuse symlinked config path"
        );
        assert_eq!(fs::read_to_string(&real_cfg).unwrap(), r#"{"mcpServers":{}}"#);

        // Regular config path tightens to 0600 and rotates `.bak` -> `.1.bak` without clobbering
        let res1 = install_into_config_with_args(
            &real_cfg,
            "/opt/bondsmith-v1",
            &["--mcp".to_owned()],
        )
        .expect("install 1");
        let bak1 = PathBuf::from(res1.backup_path.expect("backup 1"));
        assert_eq!(bak1, real_dir.join("real_mcp.json.bak"));
        assert_eq!(fs::metadata(&real_cfg).unwrap().permissions().mode() & 0o777, 0o600);
        assert_eq!(fs::metadata(&bak1).unwrap().permissions().mode() & 0o777, 0o600);

        let res2 = install_into_config_with_args(
            &real_cfg,
            "/opt/bondsmith-v2",
            &["--mcp".to_owned()],
        )
        .expect("install 2");
        let bak2 = PathBuf::from(res2.backup_path.expect("backup 2"));
        assert_eq!(bak2, real_dir.join("real_mcp.json.1.bak"));
        assert_eq!(fs::read_to_string(&bak1).unwrap(), r#"{"mcpServers":{}}"#);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn fix5_ai_bridge_workspace_root_base_url_preserve_and_smuggling_guards() {
        // 1. build_grounded_tool_context always binds allowed_workspace_root.
        let engine = EngineCore::new();
        let snap = ChatSnapshot {
            compound_id: engine.active_compound_id().to_owned(),
            scene: engine.scene.clone(),
            summary: build_study_summary_json(&engine),
            selection_ids: Vec::new(),
            nmr_snapshot: None,
        };
        let ctx = build_grounded_tool_context(&snap);
        assert!(
            ctx.allowed_workspace_root.is_some(),
            "in-app AI ToolContext must bind allowed_workspace_root"
        );

        // 2. apply_settings_update preserves custom proxy base_url when base_url is None.
        let mut s = AiSettings {
            anthropic_base_url: Some("https://proxy.lab.internal/anthropic".to_owned()),
            gemini_base_url: Some("https://proxy.lab.internal/gemini".to_owned()),
            ..AiSettings::default()
        };
        apply_settings_update(
            &mut s,
            &AiSaveSettingsRequest {
                provider: ProviderKind::AnthropicApi,
                model: Some("claude-sonnet-4-6".to_owned()),
                base_url: None,
                api_key: None,
                clear_api_key: false,
            },
        )
        .expect("apply anthropic api update");
        assert_eq!(
            s.anthropic_base_url.as_deref(),
            Some("https://proxy.lab.internal/anthropic"),
            "base_url: None must preserve existing anthropic_base_url"
        );
        apply_settings_update(
            &mut s,
            &AiSaveSettingsRequest {
                provider: ProviderKind::GeminiApi,
                model: Some("gemini-2.5-flash".to_owned()),
                base_url: None,
                api_key: None,
                clear_api_key: false,
            },
        )
        .expect("apply gemini api update");
        assert_eq!(
            s.gemini_base_url.as_deref(),
            Some("https://proxy.lab.internal/gemini"),
            "base_url: None must preserve existing gemini_base_url"
        );

        // 3. constant_time_eq sanity.
        assert!(constant_time_eq(b"secret-token-1234", b"secret-token-1234"));
        assert!(!constant_time_eq(b"secret-token-1234", b"secret-token-1235"));
        assert!(!constant_time_eq(b"short", b"longer"));

        // 4. LiveBridgeServer rejects mismatched Host port (403), duplicate Content-Length (400),
        //    and Transfer-Encoding (400).
        let engine_arc = Arc::new(Mutex::new(EngineCore::new()));
        let token = generate_token().expect("token");
        let mut server =
            LiveBridgeServer::start(token.clone(), engine_sink(&engine_arc), None).expect("bridge");
        let port = server.port();
        let wrong_port = if port == u16::MAX { port - 1 } else { port + 1 };

        let wrong_port_req = format!(
            "GET /health HTTP/1.1\r\nHost: 127.0.0.1:{wrong_port}\r\nAuthorization: Bearer {token}\r\n\r\n"
        );
        assert_eq!(
            http(port, wrong_port_req.as_bytes()).0,
            403,
            "mismatched Host port must return 403"
        );

        let te_req = format!(
            "POST /api/scene HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nAuthorization: Bearer {token}\r\nTransfer-Encoding: chunked\r\n\r\n0\r\n\r\n"
        );
        assert_eq!(
            http(port, te_req.as_bytes()).0,
            400,
            "Transfer-Encoding header must return 400"
        );

        let dup_cl_req = format!(
            "POST /api/scene HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nAuthorization: Bearer {token}\r\nContent-Length: 2\r\nContent-Length: 2\r\n\r\n{{}}"
        );
        assert_eq!(
            http(port, dup_cl_req.as_bytes()).0,
            400,
            "duplicate Content-Length headers must return 400"
        );

        server.stop();
    }

    #[test]
    fn cli_model_settings_update_persists_and_clears_defaults() {
        let mut s = AiSettings::default();
        assert_eq!(s.claude_cli_model.as_deref(), Some("claude-sonnet-5-5"));
        assert_eq!(s.anthropic_model, "claude-sonnet-5-5");

        // CodexCli: store explicit model, then clear on sentinel/default/blank.
        apply_settings_update(
            &mut s,
            &AiSaveSettingsRequest {
                provider: ProviderKind::CodexCli,
                model: Some("gpt-6.3-astra".to_owned()),
                base_url: None,
                api_key: None,
                clear_api_key: false,
            },
        )
        .expect("apply codex cli model");
        assert_eq!(s.active_provider, ProviderKind::CodexCli);
        assert_eq!(s.codex_cli_model.as_deref(), Some("gpt-6.3-astra"));
        assert_eq!(
            s.redacted_summary().codex_cli_model.as_deref(),
            Some("gpt-6.3-astra")
        );

        for clear_val in [
            Some("__cli_default__".to_owned()),
            Some("codex-subscription".to_owned()),
            Some("default".to_owned()),
            Some("   ".to_owned()),
            None,
        ] {
            s.codex_cli_model = Some("gpt-6.3-astra".to_owned());
            apply_settings_update(
                &mut s,
                &AiSaveSettingsRequest {
                    provider: ProviderKind::CodexCli,
                    model: clear_val,
                    base_url: None,
                    api_key: None,
                    clear_api_key: false,
                },
            )
            .expect("clear codex cli model");
            assert_eq!(s.codex_cli_model, None);
        }

        // GeminiCli: store explicit model, then clear on sentinel/default/blank.
        apply_settings_update(
            &mut s,
            &AiSaveSettingsRequest {
                provider: ProviderKind::GeminiCli,
                model: Some("gemini-4-neon".to_owned()),
                base_url: None,
                api_key: None,
                clear_api_key: false,
            },
        )
        .expect("apply gemini cli model");
        assert_eq!(s.active_provider, ProviderKind::GeminiCli);
        assert_eq!(s.gemini_cli_model.as_deref(), Some("gemini-4-neon"));
        assert_eq!(
            s.redacted_summary().gemini_cli_model.as_deref(),
            Some("gemini-4-neon")
        );

        for clear_val in [
            Some("__cli_default__".to_owned()),
            Some("gemini-subscription".to_owned()),
            Some("default".to_owned()),
            Some("".to_owned()),
            None,
        ] {
            s.gemini_cli_model = Some("gemini-4-neon".to_owned());
            apply_settings_update(
                &mut s,
                &AiSaveSettingsRequest {
                    provider: ProviderKind::GeminiCli,
                    model: clear_val,
                    base_url: None,
                    api_key: None,
                    clear_api_key: false,
                },
            )
            .expect("clear gemini cli model");
            assert_eq!(s.gemini_cli_model, None);
        }

        // ClaudeCli: store pinned 5.5 and 5.2 [1m] context-window models.
        apply_settings_update(
            &mut s,
            &AiSaveSettingsRequest {
                provider: ProviderKind::ClaudeCli,
                model: Some("claude-mythos-5-2[1m]".to_owned()),
                base_url: None,
                api_key: None,
                clear_api_key: false,
            },
        )
        .expect("apply claude mythos 1m model");
        assert_eq!(s.claude_cli_model.as_deref(), Some("claude-mythos-5-2[1m]"));
        assert_eq!(
            s.redacted_summary().claude_cli_model.as_deref(),
            Some("claude-mythos-5-2[1m]")
        );

        // Rejects leading-dash flag injection and shell metacharacters without mutating settings.
        let before = s.clone();
        assert!(
            apply_settings_update(
                &mut s,
                &AiSaveSettingsRequest {
                    provider: ProviderKind::ClaudeCli,
                    model: Some("--dangerously-skip-permissions".to_owned()),
                    base_url: None,
                    api_key: None,
                    clear_api_key: false,
                },
            )
            .is_err()
        );
        assert!(
            apply_settings_update(
                &mut s,
                &AiSaveSettingsRequest {
                    provider: ProviderKind::CodexCli,
                    model: Some("gpt-6.3-astra;whoami".to_owned()),
                    base_url: None,
                    api_key: None,
                    clear_api_key: false,
                },
            )
            .is_err()
        );
        assert_eq!(s, before, "rejected updates must leave settings untouched");
    }

    #[test]
    fn model_name_validation_allows_1m_brackets_and_blocks_flag_or_shell_injection() {
        for valid in [
            "claude-sonnet-5-5",
            "claude-opus-5-5",
            "claude-haiku-5-5",
            "claude-fable-5-2",
            "claude-mythos-5-2[1m]",
            "claude-opus-5-5[1m]",
            "claude-opus-5-6",
            "claude-sonnet-5-6",
            "claude-opus-4-6",
            "claude-sonnet-4-6",
            "sonnet",
            "opus",
            "haiku",
            "gpt-6.3-astra",
            "gpt-5.4-mini",
            "gpt-5.3-codex",
            "gemini-4-neon",
            "gemini-3.1-pro-preview",
            "qwen2.5:14b",
            "anthropic/claude-sonnet-5-5",
            "  claude-mythos-5-2[1m]  ",
        ] {
            let parsed = validate_model_name(valid)
                .unwrap_or_else(|e| panic!("expected valid model `{valid}`, got err: {e}"));
            assert_eq!(parsed, valid.trim());
        }

        let too_long = "a".repeat(129);
        for invalid in [
            "",
            "   ",
            "-m",
            "--model",
            "--dangerously-skip-permissions",
            "[1m]",
            "claude-sonnet-5-5;rm -rf /",
            "claude-sonnet-5-5|cat /etc/passwd",
            "claude-sonnet-5-5 && id",
            "claude-sonnet-5-5$(whoami)",
            "claude-sonnet-5-5`id`",
            "claude sonnet 5 5",
            "claude-sonnet-5-5\n--help",
            "claude-sonnet-5-5'\"",
            too_long.as_str(),
        ] {
            assert!(
                validate_model_name(invalid).is_err(),
                "expected invalid model `{invalid}` to be rejected"
            );
        }
    }
}
