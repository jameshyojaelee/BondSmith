//! Bring-your-own-key AI commands on top of `bondsmith-ai`.
//!
//! Only direct HTTPS providers and local inference servers are offered. Subscription CLIs, the MCP
//! hub and the loopback Live Bridge of the desktop app need child processes or other desktop
//! programs and are left out. HTTP runs in `spawn_blocking`, and the engine is locked only to
//! take the snapshot and to commit the result as one undo step.

use std::collections::btree_map::Entry;
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use bondsmith_ai::{
    AiClient, AiSettings, AiSettingsSummary, ChatMessage, ChatResponse, ChatRole,
    ChemRenderExporter, DetectedProvider, HandoffCapsule, HandoffRequest, ImageAttachment,
    LiveNmrSnapshot, ModelInfo, MultimodalChatMessage, ProviderKind, SecretString, StreamEvent,
    ToolContext, build_chemistry_handoff_capsule, detect_available_providers,
    format_atom_topology_table, format_structure_warnings_summary, list_models, load_settings,
    save_settings, test_connection,
};
use chem_model::{SceneGraph, StructureWarning};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use tauri::{AppHandle, Emitter, Manager, Runtime, State};

use crate::backend::EngineCore;
use crate::state::{BondSmithState, CancelTokens, StudioPaths};

/// Emitted after an assistant turn changed the canvas.
pub const SCENE_UPDATED_EVENT: &str = "bondsmith://scene-updated";
/// Emitted while [`ai_chat_stream`] runs.
pub const AI_STREAM_EVENT: &str = "bondsmith://ai-stream";

async fn blocking<T: Send + 'static>(
    task: impl FnOnce() -> Result<T, String> + Send + 'static,
) -> Result<T, String> {
    tauri::async_runtime::spawn_blocking(task)
        .await
        .map_err(|e| format!("AI task failed: {e}"))?
}

// =============================================================================
// Providers + settings
// =============================================================================

const fn is_cli(kind: ProviderKind) -> bool {
    matches!(
        kind,
        ProviderKind::ClaudeCli | ProviderKind::CodexCli | ProviderKind::GeminiCli
    )
}

/// `bondsmith-ai` defaults to the Claude CLI. Replace a CLI choice with the first provider that
/// has a key, else Anthropic, so that the first error a user sees is "set an API key".
fn use_mobile_provider(settings: &mut AiSettings) {
    if !is_cli(settings.active_provider) {
        return;
    }
    settings.active_provider = if settings.resolve_anthropic_key().is_some() {
        ProviderKind::AnthropicApi
    } else if settings.resolve_openai_key().is_some() {
        ProviderKind::OpenAiCompatibleApi
    } else if settings.resolve_gemini_key().is_some() {
        ProviderKind::GeminiApi
    } else {
        ProviderKind::AnthropicApi
    };
}

fn load_mobile_settings(path: &Path) -> (AiSettings, Option<String>) {
    let (mut settings, note) = match load_settings(path) {
        Ok(settings) => (settings, None),
        Err(e) => (
            AiSettings::default(),
            Some(format!("AI settings unreadable, using defaults: {e}")),
        ),
    };
    use_mobile_provider(&mut settings);
    (settings, note)
}

#[derive(Debug, Clone, Serialize)]
pub struct AiProvidersDto {
    pub settings: AiSettingsSummary,
    pub providers: Vec<DetectedProvider>,
    /// Set when the settings file could not be read and defaults are shown.
    pub settings_note: Option<String>,
}

/// Lists API-key and local-server providers, with keys redacted.
#[tauri::command]
pub async fn ai_detect_providers(
    state: State<'_, BondSmithState>,
) -> Result<AiProvidersDto, String> {
    let path = state.paths.ai_settings.clone();
    blocking(move || {
        let (settings, settings_note) = load_mobile_settings(&path);
        let mut providers = detect_available_providers(Some(&settings));
        providers.retain(|p| !is_cli(p.kind));
        Ok(AiProvidersDto {
            settings: settings.redacted_summary(),
            providers,
            settings_note,
        })
    })
    .await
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

/// Applies one provider's settings. An empty key keeps the stored one, because the UI never
/// receives it back; `clear_api_key` removes it.
pub fn apply_settings_update(
    settings: &mut AiSettings,
    req: &AiSaveSettingsRequest,
) -> Result<(), String> {
    let text = |v: &Option<String>| {
        v.as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned)
    };
    let model = match text(&req.model) {
        Some(m) => Some(bondsmith_ai::validate_model_name(&m).map_err(|e| e.to_string())?),
        None => None,
    };
    let base_url = text(&req.base_url);
    let update_key = |stored: &mut Option<SecretString>| {
        if let Some(key) = text(&req.api_key) {
            *stored = Some(SecretString::new(key));
        } else if req.clear_api_key {
            *stored = None;
        }
    };
    let update_model = |stored: &mut String| {
        if let Some(model) = &model {
            stored.clone_from(model);
        }
    };
    match req.provider {
        ProviderKind::AnthropicApi => {
            update_model(&mut settings.anthropic_model);
            update_key(&mut settings.anthropic_api_key);
            settings.anthropic_base_url = base_url;
        }
        ProviderKind::OpenAiCompatibleApi => {
            update_model(&mut settings.openai_model);
            update_key(&mut settings.openai_api_key);
            settings.openai_base_url =
                base_url.unwrap_or_else(|| AiSettings::default().openai_base_url);
        }
        ProviderKind::GeminiApi => {
            update_model(&mut settings.gemini_model);
            update_key(&mut settings.gemini_api_key);
            settings.gemini_base_url = base_url;
        }
        ProviderKind::OllamaLocal => {
            update_model(&mut settings.ollama_model);
            settings.ollama_base_url =
                base_url.unwrap_or_else(|| AiSettings::default().ollama_base_url);
        }
        ProviderKind::ClaudeCli | ProviderKind::CodexCli | ProviderKind::GeminiCli => {
            return Err(format!(
                "{} runs on BondSmith Desktop only. Choose an API key or local server provider",
                req.provider.display_name()
            ));
        }
    }
    settings.active_provider = req.provider;
    Ok(())
}

#[tauri::command]
pub async fn ai_save_settings(
    req: AiSaveSettingsRequest,
    state: State<'_, BondSmithState>,
) -> Result<AiSettingsSummary, String> {
    let path = state.paths.ai_settings.clone();
    blocking(move || {
        // A file that cannot be parsed may still hold the user's keys: never overwrite it.
        let mut settings =
            load_settings(&path).map_err(|e| format!("cannot read AI settings: {e}"))?;
        apply_settings_update(&mut settings, &req)?;
        save_settings(&path, &settings).map_err(|e| format!("cannot save AI settings: {e}"))?;
        Ok(settings.redacted_summary())
    })
    .await
}

#[derive(Debug, Clone, Serialize)]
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

#[tauri::command]
pub async fn ai_list_models(
    state: State<'_, BondSmithState>,
) -> Result<Vec<AiModelInfoDto>, String> {
    let path = state.paths.ai_settings.clone();
    blocking(move || {
        let (settings, _) = load_mobile_settings(&path);
        let models = list_models(&settings).map_err(|e| e.to_string())?;
        Ok(models.into_iter().map(AiModelInfoDto::from).collect())
    })
    .await
}

#[derive(Debug, Clone, Serialize)]
pub struct AiConnectionTestDto {
    pub ok: bool,
    pub latency_ms: u64,
    pub summary: String,
    pub detected_version: Option<String>,
    pub models: Vec<AiModelInfoDto>,
}

#[tauri::command]
pub async fn ai_test_connection(
    state: State<'_, BondSmithState>,
) -> Result<AiConnectionTestDto, String> {
    let path = state.paths.ai_settings.clone();
    blocking(move || {
        let (settings, _) = load_mobile_settings(&path);
        let result = test_connection(&settings);
        Ok(AiConnectionTestDto {
            ok: result.ok,
            latency_ms: result.latency_ms,
            summary: result.summary,
            detected_version: result.detected_version,
            models: result
                .models
                .into_iter()
                .map(AiModelInfoDto::from)
                .collect(),
        })
    })
    .await
}

/// Keeps the selection used to ground AI chats in step with the canvas.
#[tauri::command]
pub fn ai_update_selection(
    selection_ids: Vec<String>,
    state: State<'_, BondSmithState>,
) -> Result<(), String> {
    *state
        .live_selection_ids
        .lock()
        .map_err(|_| "selection lock poisoned".to_owned())? = selection_ids;
    Ok(())
}

// =============================================================================
// Grounding: what the model sees of the open study
// =============================================================================

struct ChatSnapshot {
    compound_id: String,
    scene: SceneGraph,
    summary: Value,
    warnings: Vec<StructureWarning>,
    selection_ids: Vec<String>,
    nmr: Option<LiveNmrSnapshot>,
}

fn snapshot_active(state: &BondSmithState) -> Result<ChatSnapshot, String> {
    let selection_ids = state
        .live_selection_ids
        .lock()
        .map(|ids| ids.clone())
        .unwrap_or_default();
    state.with_engine(|engine| {
        if chem_rdkit_bridge::is_loaded() {
            engine.refresh_properties(false);
        }
        Ok(ChatSnapshot {
            compound_id: engine.active_compound_id().to_owned(),
            scene: engine.scene.clone(),
            summary: study_summary(engine),
            warnings: engine.current_lint_report().warnings,
            selection_ids,
            nmr: engine.live_nmr_snapshot(),
        })
    })
}

fn study_summary(engine: &EngineCore) -> Value {
    let study = engine.study_state("");
    let report = engine.current_lint_report();
    let p = &engine.properties;
    let mut nmr_experiment = engine.bruker_summary();
    if let Some(ref mut nmr_val) = nmr_experiment
        && let Some(obj) = nmr_val.as_object_mut()
        && let Some(folder) = obj.get("folder").and_then(Value::as_str).map(ToOwned::to_owned)
    {
        let base = folder
            .trim()
            .rsplit(['/', '\\'])
            .find(|s| !s.is_empty())
            .unwrap_or("")
            .to_owned();
        obj.insert("folder".to_owned(), Value::String(base));
    }
    json!({
        "source": "bondsmith_ios",
        "document_name": study.document_name,
        "dirty": study.dirty,
        "compound_id": study.active_id,
        "label": p.label,
        "formula": p.formula,
        "smiles": p.smiles,
        "inchi_key": p.inchi_key,
        "style_id": engine.scene.style_id,
        "atoms": engine.scene.atoms.len(),
        "bonds": engine.scene.bonds.len(),
        "arrows": engine.scene.arrows.len(),
        "text_boxes": engine.scene.text_boxes.len(),
        "compounds": study.compounds,
        "compound_count": engine.slots.len(),
        "multiplets_count": engine.multiplets.len(),
        "assignments_count": engine.assignments.len(),
        "nmr_experiment": nmr_experiment,
        "error_count": report.error_count,
        "warning_count": report.warning_count,
        "info_count": report.info_count,
        "structure_check_summary": format_structure_warnings_summary(&report.warnings),
        "warnings": report.warnings,
    })
}

fn tool_context(snapshot: &ChatSnapshot, paths: &StudioPaths) -> ToolContext {
    let export_dir = paths.ai_exports();
    let vault_root = paths.vault_root();
    // Best effort: ensure the vault root and export directory exist so workspace-root
    // canonicalization and figure exports succeed cleanly on first launch.
    let _ = std::fs::create_dir_all(&vault_root);
    let _ = std::fs::create_dir_all(&export_dir);
    let mut ctx = ToolContext::new()
        .with_privacy_tier(if bondsmith_ai::is_strict_offline(None) {
            bondsmith_ai::PrivacyTier::StrictOffline
        } else {
            bondsmith_ai::PrivacyTier::SummaryOnly
        })
        .with_scene(snapshot.scene.clone())
        .with_exporter(Arc::new(ChemRenderExporter::new()))
        .with_workspace_root(vault_root)
        .with_allowed_export_dir(export_dir)
        .with_live_selection_ids(snapshot.selection_ids.clone())
        .with_live_warnings(snapshot.warnings.clone());
    if let Ok(scene_json) = serde_json::to_string(&snapshot.scene) {
        ctx = ctx.with_live_scene_json(scene_json);
    }
    if !snapshot.scene.atoms.is_empty() {
        ctx = ctx.with_live_atom_topology(format_atom_topology_table(&snapshot.scene));
    }
    if let Some(nmr) = &snapshot.nmr {
        ctx = ctx.with_live_nmr_snapshot(nmr.clone());
    }
    ctx.active_study_summary = Some(snapshot.summary.clone());
    ctx
}

/// Commits a scene the assistant edited. Returns whether the canvas changed and, if an edit was
/// dropped, why.
fn commit_scene<R: Runtime>(
    app: &AppHandle<R>,
    snapshot: &ChatSnapshot,
    edited: Option<&SceneGraph>,
) -> Result<(bool, Option<String>), String> {
    let Some(next) = edited.filter(|scene| **scene != snapshot.scene) else {
        return Ok((false, None));
    };
    let outcome = app.state::<BondSmithState>().with_engine(|engine| {
        if engine.active_compound_id() != snapshot.compound_id {
            return Ok(Err(
                "AI edit not applied: the active compound changed while the assistant was working"
                    .to_owned(),
            ));
        }
        match engine.commit_external_scene(next.clone(), "AI Assistant edit") {
            Ok(receipt) => {
                engine.refresh_properties(true);
                Ok(Ok(receipt.message))
            }
            Err(e) => Ok(Err(format!("AI edit rejected: {e}"))),
        }
    })?;
    match outcome {
        Ok(message) => {
            let _ = app.emit(
                SCENE_UPDATED_EVENT,
                json!({ "source": "ai_assistant", "message": message }),
            );
            Ok((true, None))
        }
        Err(note) => Ok((false, Some(note))),
    }
}

// =============================================================================
// Chat
// =============================================================================

#[derive(Debug, Clone, Serialize)]
pub struct AiToolCallDto {
    pub name: String,
    pub summary: String,
    pub ok: bool,
}

fn tool_calls(response: &ChatResponse) -> Vec<AiToolCallDto> {
    response
        .tool_calls_made
        .iter()
        .map(|t| AiToolCallDto {
            name: t.name.clone(),
            summary: t.summary.clone(),
            ok: t.ok,
        })
        .collect()
}

#[derive(Debug, Clone, Deserialize)]
pub struct AiChatRequest {
    pub prompt: String,
    #[serde(default)]
    pub history: Vec<ChatMessage>,
    #[serde(default)]
    pub active_compound_id: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct AiChatResult {
    pub assistant_text: String,
    pub tool_calls: Vec<AiToolCallDto>,
    pub scene_changed: bool,
    pub provider_label: String,
    pub model: String,
    /// Why an edited scene was not applied.
    pub scene_note: Option<String>,
}

/// Runs one assistant turn, grounded in the open study.
#[tauri::command]
pub async fn ai_chat<R: Runtime>(
    app: AppHandle<R>,
    req: AiChatRequest,
) -> Result<AiChatResult, String> {
    if req.prompt.trim().is_empty() {
        return Err("Prompt is empty".to_owned());
    }
    blocking(move || {
        let state = app.state::<BondSmithState>();
        let snapshot = snapshot_active(&state)?;
        if let Some(wanted) = &req.active_compound_id
            && *wanted != snapshot.compound_id
        {
            return Err(format!(
                "Active compound changed (`{wanted}` → `{}`); retry the request",
                snapshot.compound_id
            ));
        }
        let mut messages = req.history;
        messages.retain(|m| m.role != ChatRole::System && !m.content.trim().is_empty());
        messages.push(ChatMessage {
            role: ChatRole::User,
            content: req.prompt,
        });

        let (settings, _) = load_mobile_settings(&state.paths.ai_settings);
        let mut ctx = tool_context(&snapshot, &state.paths);
        let response = AiClient::new()
            .chat(&settings, &messages, &mut ctx)
            .map_err(|e| e.to_string())?;
        let (scene_changed, scene_note) =
            commit_scene(&app, &snapshot, response.mutated_scene.as_ref())?;
        Ok(AiChatResult {
            tool_calls: tool_calls(&response),
            assistant_text: response.text,
            scene_changed,
            provider_label: response.provider.display_name().to_owned(),
            model: response.model,
            scene_note,
        })
    })
    .await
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

/// Registers a stream so [`ai_chat_cancel`] can find it; unregisters on drop.
struct CancelGuard {
    id: String,
    flag: Arc<AtomicBool>,
    tokens: CancelTokens,
}

impl CancelGuard {
    /// A second stream with the same id cancels the first.
    fn register(tokens: &CancelTokens, id: &str) -> Result<Self, String> {
        let flag = Arc::new(AtomicBool::new(false));
        let previous = tokens
            .lock()
            .map_err(|_| "AI cancel lock poisoned".to_owned())?
            .insert(id.to_owned(), Arc::clone(&flag));
        if let Some(previous) = previous {
            previous.store(true, Ordering::Relaxed);
        }
        Ok(Self {
            id: id.to_owned(),
            flag,
            tokens: Arc::clone(tokens),
        })
    }
}

impl Drop for CancelGuard {
    fn drop(&mut self) {
        if let Ok(mut tokens) = self.tokens.lock()
            && let Entry::Occupied(entry) = tokens.entry(self.id.clone())
            && Arc::ptr_eq(entry.get(), &self.flag)
        {
            entry.remove();
        }
    }
}

/// Streams one assistant turn as [`AI_STREAM_EVENT`] events: `delta`, `tool_start`,
/// `tool_finish`, `error`, and `done` once any edit is on the canvas.
#[tauri::command]
pub async fn ai_chat_stream<R: Runtime>(
    request_id: String,
    messages: Vec<AiChatMsgDto>,
    app: AppHandle<R>,
) -> Result<AiChatResponseDto, String> {
    let request_id = request_id.trim().to_owned();
    if request_id.is_empty() {
        return Err("request_id cannot be empty".to_owned());
    }
    let messages: Vec<MultimodalChatMessage> = messages
        .into_iter()
        .filter(|m| {
            m.role != ChatRole::System && !(m.content.trim().is_empty() && m.images.is_empty())
        })
        .map(|m| MultimodalChatMessage {
            role: m.role,
            content: m.content,
            images: m.images,
        })
        .collect();
    if messages.is_empty() {
        return Err("messages cannot be empty".to_owned());
    }
    // Registered before the task is queued, so an immediate cancel is not lost.
    let cancel =
        CancelGuard::register(&app.state::<BondSmithState>().ai_cancel_tokens, &request_id)?;

    blocking(move || {
        let state = app.state::<BondSmithState>();
        let snapshot = snapshot_active(&state)?;
        let (settings, _) = load_mobile_settings(&state.paths.ai_settings);
        let mut ctx = tool_context(&snapshot, &state.paths);

        let response = AiClient::new()
            .chat_stream_multimodal(&settings, &messages, &mut ctx, Arc::clone(&cancel.flag), {
                let (app, id) = (app.clone(), request_id.clone());
                move |event| {
                    let event = match event {
                        StreamEvent::Status { phase } => {
                            json!({ "request_id": id, "kind": "status", "phase": phase })
                        }
                        StreamEvent::Delta { text } => {
                            json!({ "request_id": id, "kind": "delta", "text": text })
                        }
                        StreamEvent::ThinkingDelta { text } => {
                            json!({ "request_id": id, "kind": "thinking_delta", "text": text })
                        }
                        StreamEvent::ToolStart { name } => {
                            json!({ "request_id": id, "kind": "tool_start", "name": name })
                        }
                        StreamEvent::ToolFinish { name, summary } => json!({
                            "request_id": id, "kind": "tool_finish", "name": name, "summary": summary
                        }),
                        StreamEvent::Error { message } => {
                            json!({ "request_id": id, "kind": "error", "message": message })
                        }
                        // Sent below, after the edited scene is committed.
                        StreamEvent::Done { .. } => return,
                    };
                    let _ = app.emit(AI_STREAM_EVENT, event);
                }
            })
            .map_err(|e| e.to_string())?;

        let (scene_changed, scene_note) =
            commit_scene(&app, &snapshot, response.mutated_scene.as_ref())?;
        let dto = AiChatResponseDto {
            request_id: request_id.clone(),
            tool_calls: tool_calls(&response),
            assistant_text: response.text,
            scene_changed,
            provider_label: response.provider.display_name().to_owned(),
            model: response.model,
            scene_note,
        };
        let _ = app.emit(
            AI_STREAM_EVENT,
            json!({ "request_id": request_id, "kind": "done", "response": &dto }),
        );
        Ok(dto)
    })
    .await
}

/// Returns `false` when no such stream is running.
#[tauri::command]
pub fn ai_chat_cancel(
    request_id: String,
    state: State<'_, BondSmithState>,
) -> Result<bool, String> {
    let tokens = state
        .ai_cancel_tokens
        .lock()
        .map_err(|_| "AI cancel lock poisoned".to_owned())?;
    let flag = tokens.get(request_id.trim());
    if let Some(flag) = flag {
        flag.store(true, Ordering::SeqCst);
    }
    Ok(flag.is_some())
}

/// Builds a deterministic, grounded Chemistry Handoff Capsule for `/compact` or
/// mid-conversation model/provider switching.
#[tauri::command]
pub async fn ai_compact_handoff<R: Runtime>(
    req: HandoffRequest,
    app: AppHandle<R>,
) -> Result<HandoffCapsule, String> {
    blocking(move || {
        let state = app.state::<BondSmithState>();
        let ctx = snapshot_active(&state)
            .ok()
            .map(|snap| tool_context(&snap, &state.paths));
        Ok(build_chemistry_handoff_capsule(&req, ctx.as_ref()))
    })
    .await
}

#[cfg(test)]
mod tests {
    use super::*;

    fn request(provider: ProviderKind, api_key: Option<&str>) -> AiSaveSettingsRequest {
        AiSaveSettingsRequest {
            provider,
            model: None,
            base_url: None,
            api_key: api_key.map(str::to_owned),
            clear_api_key: false,
        }
    }

    #[test]
    fn cli_providers_are_refused_and_never_active() {
        let mut settings = AiSettings::default();
        assert!(
            is_cli(settings.active_provider),
            "upstream default is a CLI"
        );
        let before = settings.clone();
        for kind in [
            ProviderKind::ClaudeCli,
            ProviderKind::CodexCli,
            ProviderKind::GeminiCli,
        ] {
            assert!(apply_settings_update(&mut settings, &request(kind, None)).is_err());
        }
        assert_eq!(settings, before, "a refused provider changes nothing");

        settings.gemini_api_key = Some(SecretString::new("k-gemini"));
        use_mobile_provider(&mut settings);
        assert!(!is_cli(settings.active_provider));
    }

    #[test]
    fn a_saved_key_survives_a_model_change_and_is_redacted() {
        let mut settings = AiSettings::default();
        let key = "sk-ant-secret-0123456789";
        apply_settings_update(
            &mut settings,
            &request(ProviderKind::AnthropicApi, Some(key)),
        )
        .unwrap();
        let mut change_model = request(ProviderKind::AnthropicApi, None);
        change_model.model = Some("some-model".to_owned());
        apply_settings_update(&mut settings, &change_model).unwrap();

        assert_eq!(settings.resolve_anthropic_key().as_deref(), Some(key));
        assert_eq!(settings.anthropic_model, "some-model");
        let shown = serde_json::to_string(&settings.redacted_summary()).unwrap();
        assert!(!shown.contains(key));

        let mut clear = request(ProviderKind::AnthropicApi, None);
        clear.clear_api_key = true;
        apply_settings_update(&mut settings, &clear).unwrap();
        assert!(settings.anthropic_api_key.is_none());
    }

    /// Saves settings, streams a turn from a local OpenAI-compatible server and checks what
    /// reaches the server, the events and the reply.
    #[test]
    fn streams_a_grounded_turn_from_a_local_server() {
        use std::io::{BufRead as _, BufReader, Read as _, Write as _};
        use std::sync::mpsc;
        use tauri::Listener as _;
        use tauri::ipc::{CallbackFn, InvokeBody};
        use tauri::test::{INVOKE_KEY, get_ipc_response, mock_builder, mock_context, noop_assets};

        let server = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
        let base_url = format!("http://{}/v1", server.local_addr().unwrap());
        let (sent, received) = mpsc::channel();
        std::thread::spawn(move || {
            let (mut stream, _) = server.accept().unwrap();
            let mut reader = BufReader::new(stream.try_clone().unwrap());
            let (mut head, mut length) = (String::new(), 0);
            loop {
                let mut line = String::new();
                reader.read_line(&mut line).unwrap();
                if line.trim().is_empty() {
                    break;
                }
                if let Some(n) = line.to_ascii_lowercase().strip_prefix("content-length:") {
                    length = n.trim().parse().unwrap();
                }
                head.push_str(&line);
            }
            let mut body = vec![0; length];
            reader.read_exact(&mut body).unwrap();
            sent.send((head, String::from_utf8(body).unwrap())).unwrap();
            let chunk = |text: &str| {
                format!(
                    "data: {}\n\n",
                    json!({"choices": [{"index": 0, "delta": {"content": text}}]})
                )
            };
            write!(
                stream,
                "HTTP/1.1 200 OK\r\nContent-Type: text/event-stream\r\nConnection: close\r\n\r\n\
                 {}{}data: [DONE]\n\n",
                chunk("Hello "),
                chunk("aspirin")
            )
            .unwrap();
        });

        let dir = std::env::temp_dir().join(format!("bondsmith-ai-test-{}", uuid::Uuid::now_v7()));
        let _cleanup = crate::backend::TempDirGuard::new(dir.clone());
        let paths = crate::state::StudioPaths {
            ai_settings: dir.join("config/ai-settings.json"),
            vault: dir.join("OSI-Vault/Chemistry"),
        };
        let app = mock_builder()
            .manage(BondSmithState::new(paths))
            .invoke_handler(tauri::generate_handler![ai_save_settings, ai_chat_stream])
            .build(mock_context(noop_assets()))
            .unwrap();
        let window = tauri::WebviewWindowBuilder::new(&app, "main", Default::default())
            .build()
            .unwrap();
        let (event_tx, events) = mpsc::channel::<Value>();
        app.listen_any(AI_STREAM_EVENT, move |event| {
            let _ = event_tx.send(serde_json::from_str(event.payload()).unwrap());
        });
        let call = |cmd: &str, args: Value| {
            let request = tauri::webview::InvokeRequest {
                cmd: cmd.to_owned(),
                callback: CallbackFn(0),
                error: CallbackFn(1),
                url: if cfg!(any(windows, target_os = "android")) {
                    "http://tauri.localhost"
                } else {
                    "tauri://localhost"
                }
                .parse()
                .unwrap(),
                body: InvokeBody::Json(args),
                headers: Default::default(),
                invoke_key: INVOKE_KEY.to_owned(),
            };
            get_ipc_response(&window, request).map(|b| b.deserialize::<Value>().unwrap())
        };

        let key = "sk-local-0123456789abcdef";
        let saved = call(
            "ai_save_settings",
            json!({"req": {
                "provider": "open_ai_compatible_api", "model": "test-model",
                "base_url": base_url, "api_key": key
            }}),
        )
        .unwrap();
        assert!(
            !saved.to_string().contains(key),
            "the key is not echoed back"
        );

        let reply = call(
            "ai_chat_stream",
            json!({"requestId": "r1", "messages": [{"role": "user", "content": "What is this?"}]}),
        )
        .unwrap();
        assert_eq!(reply["assistant_text"], "Hello aspirin");
        assert_eq!(reply["scene_changed"], false);

        let (head, body) = received.recv().unwrap();
        assert!(
            head.contains(key),
            "the key is sent to the configured server"
        );
        assert!(
            body.contains("CC(=O)Oc1ccccc1C(=O)O"),
            "the open structure grounds the chat"
        );

        let events: Vec<Value> = events.try_iter().collect();
        assert!(events.iter().all(|e| e["request_id"] == "r1"));
        let text: String = events
            .iter()
            .filter(|e| e["kind"] == "delta")
            .map(|e| e["text"].as_str().unwrap())
            .collect();
        assert_eq!(text, "Hello aspirin");
        assert_eq!(events.last().unwrap()["kind"], "done");
        assert!(
            app.state::<BondSmithState>()
                .ai_cancel_tokens
                .lock()
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn a_reused_request_id_cancels_the_older_stream_only() {
        let tokens = CancelTokens::default();
        let first = CancelGuard::register(&tokens, "r1").unwrap();
        let second = CancelGuard::register(&tokens, "r1").unwrap();
        assert!(first.flag.load(Ordering::Relaxed));
        assert!(!second.flag.load(Ordering::Relaxed));
        drop(first);
        assert!(
            tokens.lock().unwrap().contains_key("r1"),
            "the newer stream stays registered"
        );
        drop(second);
        assert!(tokens.lock().unwrap().is_empty());
    }
}
