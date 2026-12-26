//! `bondsmith-ai`: Zero-cloud BYO AI subscription & direct-API client, shared chemistry/NMR
//! tool engine, declarative multi-panel reaction scheme compiler, and standards-compliant
//! `bondsmith-mcp` stdio server.

pub mod async_stream;
pub mod case_referee;
pub mod config;
pub mod error;
pub mod handoff;
pub mod mcp_configs;
pub mod mcp_server;
pub mod nmr_assist;
pub mod providers;
pub mod rdkit_gates;
pub mod reagents;
pub mod scheme_builder;
pub mod tools;

pub use config::{
    AiSettings, AiSettingsSummary, LiveBridgeDiscovery, LiveBridgeInfo, ProviderKind, SecretString,
    default_config_dir, default_live_bridge_path, default_settings_path, discover_live_bridge,
    is_cli_default_model_sentinel, is_process_alive, load_settings, redact_secret, save_settings,
    validate_loopback_bridge_url, validate_model_name,
};
pub use error::AiError;
pub use handoff::{
    ContextUsageEstimate, DEFAULT_KEEP_RECENT_TURNS, HandoffCapsule, HandoffRequest,
    MAX_KEEP_RECENT_TURNS, build_chemistry_handoff_capsule, estimate_context_usage,
    estimate_context_window, estimate_text_tokens,
};
pub use mcp_configs::{
    McpClientKind, McpClientSnippet, generate_all_client_snippets,
    merge_mcp_server_into_json_file, merge_mcp_server_into_json_file_returning_backup,
};
pub use mcp_server::{MAX_MCP_LINE_BYTES, McpServer, SUPPORTED_PROTOCOL_VERSIONS};
pub use nmr_assist::{
    ConsistencyReport, ConsistencyStatus, DEFAULT_NMR_MAX_PEAKS, ExperimentalDraft,
    ExperimentalDraftRequest, ExperimentalJournalStyle, LiveNmrSnapshot, NmrPeak,
    ProcessedNmrSummary, SolventPeakMatch, StructureFeatureCounts, TentativeRegionMatch,
    check_nmr_structure_consistency, check_nmr_structure_consistency_with_temp,
    cluster_first_order_multiplets, draft_experimental_section, fulmer_solvents_json,
    process_bruker_1d, process_bruker_1d_with_pipeline, process_live_nmr_snapshot,
    shared_nmr_pipeline,
};
pub use providers::{
    ALLOWED_IMAGE_MIME_TYPES, AiClient, CLI_SUBPROCESS_TIMEOUT, ChatMessage, ChatResponse,
    ChatRole, CliLoginLaunchResult, ConnectionTestResult, DetectedProvider, ImageAttachment,
    MAX_IMAGE_ATTACHMENT_BYTES, MAX_IMAGES_PER_REQUEST, MAX_RAW_BASE64_BYTES,
    MAX_TOTAL_IMAGE_DECODED_BYTES, ModelInfo, MultimodalChatMessage, ProviderAuthStatus,
    SYSTEM_PROMPT, StreamEvent, ToolCallTrace, VISION_SCENE_GUIDANCE, augmented_path_dirs,
    chat_stream, detect_available_providers, find_executable, launch_cli_login, list_models,
    test_connection,
};
pub use reagents::{REAGENTS, ReagentEntry, all_reagents, lookup_reagent};
pub use scheme_builder::{
    AddArrowSpec, AddStampSpec, AddTextBoxSpec, AtomBadgeSpec, BuiltSchemeSummary, CalloutBoxSpec,
    NextIds, RadicalAtomSpec, ReactionSchemeSpec, RingFillSpec, SchemeItemSpec, SchemePanelSpec,
    SchemeRowSpec, StyleAnnotateSpec, add_molecule_to_scene, build_reaction_scheme,
    molecule_to_fragment, style_and_annotate_scene,
};
pub use tools::{
    ChemRenderExporter, ExportFormat, ExportedFigure, FigureExporter, MAX_INLINE_SVG_BYTES,
    PrivacyTier, ToolAnnotations, ToolContext, ToolEngine, ToolExecutionOutput, ToolSpec,
    default_osi_vault_root, enforce_privacy_egress, fetch_live_nmr, fetch_live_scene,
    fetch_live_selection, fetch_live_study, format_atom_topology_table,
    format_structure_warnings_summary, is_strict_offline, load_embedded_canonical_styles,
    parse_live_study_warnings, validate_path_within_workspace,
};
