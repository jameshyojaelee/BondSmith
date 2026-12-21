//! `bondsmith-ai`: Zero-cloud BYO AI subscription & direct-API client, shared chemistry/NMR
//! tool engine, declarative multi-panel reaction scheme compiler, and standards-compliant
//! `bondsmith-mcp` stdio server.

pub mod config;
pub mod error;
pub mod mcp_configs;
pub mod mcp_server;
pub mod nmr_assist;
pub mod providers;
pub mod scheme_builder;
pub mod tools;

pub use config::{
    AiSettings, AiSettingsSummary, LiveBridgeDiscovery, LiveBridgeInfo, ProviderKind, SecretString,
    default_config_dir, default_live_bridge_path, default_settings_path, discover_live_bridge,
    is_process_alive, load_settings, redact_secret, save_settings,
};
pub use error::AiError;
pub use mcp_configs::{
    McpClientKind, McpClientSnippet, generate_all_client_snippets,
    merge_mcp_server_into_json_file,
};
pub use mcp_server::{MAX_MCP_LINE_BYTES, McpServer, SUPPORTED_PROTOCOL_VERSIONS};
pub use nmr_assist::{
    ConsistencyReport, ExperimentalDraft, ExperimentalDraftRequest, ExperimentalJournalStyle,
    NmrPeak, ProcessedNmrSummary, SolventPeakMatch, StructureFeatureCounts, TentativeRegionMatch,
    check_nmr_structure_consistency, check_nmr_structure_consistency_with_temp,
    draft_experimental_section, fulmer_solvents_json, process_bruker_1d,
};
pub use providers::{
    AiClient, CLI_SUBPROCESS_TIMEOUT, ChatMessage, ChatResponse, ChatRole, DetectedProvider,
    SYSTEM_PROMPT, ToolCallTrace, augmented_path_dirs, detect_available_providers, find_executable,
};
pub use scheme_builder::{
    AddArrowSpec, AddStampSpec, AddTextBoxSpec, AtomBadgeSpec, BuiltSchemeSummary, CalloutBoxSpec,
    NextIds, RadicalAtomSpec, ReactionSchemeSpec, RingFillSpec, SchemeItemSpec, SchemePanelSpec,
    SchemeRowSpec, StyleAnnotateSpec, add_molecule_to_scene, build_reaction_scheme,
    molecule_to_fragment, style_and_annotate_scene,
};
pub use tools::{
    ChemRenderExporter, ExportFormat, ExportedFigure, FigureExporter, MAX_INLINE_SVG_BYTES,
    ToolContext, ToolEngine, ToolExecutionOutput, ToolSpec, load_embedded_canonical_styles,
};
