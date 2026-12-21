//! Shared Chemistry & NMR Tool Engine used identically by in-app BYO AI providers and
//! the `bondsmith-mcp` stdio server.

use std::collections::BTreeMap;
use std::fs::OpenOptions;
use std::io::{Read as _, Write as _};
use std::path::{Component, Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Duration;

use chem_layout::{FontRegistry, LayoutOptions, compile_scene};
use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, DEFAULT_STYLE_ID, JournalStyle, LintReport, SceneBond,
    SceneGraph, StructureWarning, Study, SuperatomGroup, WarningCategory, WarningSeverity,
    load_chem_dir, load_chemz, load_styles_dir,
};
use chem_render::{SvgOptions, render_pdf_1_4, render_png_600dpi, render_svg};
use reqwest::redirect::Policy;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::config::{
    LiveBridgeDiscovery, LiveBridgeInfo, discover_live_bridge, is_process_alive,
    validate_loopback_bridge_url,
};
use crate::error::AiError;
use crate::nmr_assist::{
    ExperimentalDraftRequest, LiveNmrSnapshot, NmrPeak, check_nmr_structure_consistency_with_temp,
    draft_experimental_section, process_bruker_1d, process_live_nmr_snapshot,
};
use crate::providers::ImageAttachment;
use crate::reagents::lookup_reagent;
use crate::scheme_builder::{
    ReactionSchemeSpec, StyleAnnotateSpec, add_molecule_to_scene, build_reaction_scheme,
    molecule_to_fragment, style_and_annotate_scene,
};

/// Maximum inline SVG size returned directly in JSON tool outputs (512 KiB).
/// Larger SVGs are still written in full to `output_path` when provided, while the inline
/// string is omitted to prevent oversized JSON-RPC frames.
pub const MAX_INLINE_SVG_BYTES: usize = 512 * 1024;

/// Output format requested from [`FigureExporter`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExportFormat {
    Svg,
    Pdf,
    #[serde(rename = "png_600dpi")]
    Png600Dpi,
}

impl ExportFormat {
    pub fn parse(raw: &str) -> Result<Self, AiError> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "svg" => Ok(Self::Svg),
            "pdf" | "pdf_1_4" => Ok(Self::Pdf),
            "png" | "png_600dpi" | "png600" => Ok(Self::Png600Dpi),
            other => Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: format!("unsupported format `{other}` (expected svg, pdf, or png_600dpi)"),
            }),
        }
    }

    #[must_use]
    pub const fn mime_type(self) -> &'static str {
        match self {
            Self::Svg => "image/svg+xml",
            Self::Pdf => "application/pdf",
            Self::Png600Dpi => "image/png",
        }
    }

    #[must_use]
    pub const fn extension(self) -> &'static str {
        match self {
            Self::Svg => "svg",
            Self::Pdf => "pdf",
            Self::Png600Dpi => "png",
        }
    }
}

/// Exported publication figure payload returned by a [`FigureExporter`].
#[derive(Clone, Debug)]
pub struct ExportedFigure {
    pub format: ExportFormat,
    pub bytes: Vec<u8>,
    pub width_pt: f64,
    pub height_pt: f64,
}

/// Pluggable figure exporter trait so `chem-render` wires into `bondsmith-ai` cleanly.
pub trait FigureExporter: Send + Sync {
    fn export(
        &self,
        scene: &SceneGraph,
        style: &JournalStyle,
        format: ExportFormat,
    ) -> Result<ExportedFigure, AiError>;
}

/// Built-in publication renderer powered by `chem-layout` + `chem-render`, producing
/// strict PDF 1.4, standalone SVG, and 600-DPI PNG (`pHYs = 23622`) with round-trippable
/// embedded `SceneGraph` metadata.
pub struct ChemRenderExporter {
    fonts: Mutex<FontRegistry>,
}

impl std::fmt::Debug for ChemRenderExporter {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ChemRenderExporter").finish_non_exhaustive()
    }
}

impl Default for ChemRenderExporter {
    fn default() -> Self {
        Self::new()
    }
}

impl ChemRenderExporter {
    /// Creates a new exporter with bundled permissive `OFL-1.1` fonts pre-registered.
    #[must_use]
    pub fn new() -> Self {
        Self {
            fonts: Mutex::new(FontRegistry::new()),
        }
    }
}

impl FigureExporter for ChemRenderExporter {
    fn export(
        &self,
        scene: &SceneGraph,
        style: &JournalStyle,
        format: ExportFormat,
    ) -> Result<ExportedFigure, AiError> {
        let mut fonts = self
            .fonts
            .lock()
            .map_err(|_| AiError::Scene("font registry lock poisoned".to_owned()))?;
        let display = compile_scene(scene, style, &mut fonts, LayoutOptions::default())
            .map_err(|e| AiError::Scene(format!("layout compile failed: {e}")))?;
        let b = display.bounds;
        let width_pt = f64::from(b.max_x - b.min_x).max(0.0);
        let height_pt = f64::from(b.max_y - b.min_y).max(0.0);

        let bytes = match format {
            ExportFormat::Svg => render_svg(&display, scene, &SvgOptions::default())
                .map_err(|e| AiError::Scene(format!("SVG render failed: {e}")))?
                .into_bytes(),
            ExportFormat::Pdf => render_pdf_1_4(&display, scene)
                .map_err(|e| AiError::Scene(format!("PDF 1.4 render failed: {e}")))?,
            ExportFormat::Png600Dpi => render_png_600dpi(&display, scene)
                .map_err(|e| AiError::Scene(format!("600-DPI PNG render failed: {e}")))?,
        };

        Ok(ExportedFigure {
            format,
            bytes,
            width_pt,
            height_pt,
        })
    }
}

/// JSON-Schema tool descriptor shared by Anthropic, OpenAI, Gemini, Ollama, and MCP `tools/list`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ToolSpec {
    pub name: String,
    pub description: String,
    pub input_schema: Value,
}

/// Structured result of executing a BondSmith tool.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ToolExecutionOutput {
    pub result: Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mutated_scene: Option<SceneGraph>,
    pub summary: String,
}

/// Mutable session context passed to [`ToolEngine::execute`].
pub struct ToolContext {
    pub active_scene: Option<SceneGraph>,
    pub active_study_summary: Option<Value>,
    pub styles: BTreeMap<String, JournalStyle>,
    pub exporter: Option<Arc<dyn FigureExporter>>,
    pub live_bridge: Option<LiveBridgeInfo>,
    /// Optional dynamic discovery settings for re-reading `live-bridge.json` on demand.
    pub live_bridge_discovery: Option<LiveBridgeDiscovery>,
    /// Optional directory sandbox for `export_publication_figure` (`None` = unrestricted for MCP CLI).
    pub allowed_export_dir: Option<PathBuf>,
    /// Optional live open-canvas `SceneGraph` JSON (in-app or fetched from the live bridge).
    pub live_scene_json: Option<String>,
    /// Currently selected atom/bond/arrow/shape IDs in the desktop canvas.
    pub live_selection_ids: Vec<String>,
    /// Compact atom-ID -> element/neighbors/(x, y) table grounding AI edits to exact real atoms.
    pub live_atom_topology: Option<String>,
    /// Live processed 1D NMR spectrum snapshot currently displayed on screen.
    pub live_nmr_snapshot: Option<LiveNmrSnapshot>,
    /// Active scientific structure validation warnings on the live canvas (including RDKit
    /// sanitization diagnostics hydrated from the desktop app or Live Bridge `GET /api/study`).
    pub live_warnings: Vec<StructureWarning>,
    /// Optional validated image attachments applied to the latest user turn in `AiClient::chat*`.
    pub attached_images: Vec<ImageAttachment>,
}

impl std::fmt::Debug for ToolContext {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ToolContext")
            .field("has_active_scene", &self.active_scene.is_some())
            .field("styles", &self.styles.keys().collect::<Vec<_>>())
            .field("has_exporter", &self.exporter.is_some())
            .field("live_bridge", &self.live_bridge)
            .field("live_bridge_discovery", &self.live_bridge_discovery)
            .field("allowed_export_dir", &self.allowed_export_dir)
            .field("has_live_scene_json", &self.live_scene_json.is_some())
            .field("live_selection_count", &self.live_selection_ids.len())
            .field("has_live_atom_topology", &self.live_atom_topology.is_some())
            .field("has_live_nmr_snapshot", &self.live_nmr_snapshot.is_some())
            .field("live_warning_count", &self.live_warnings.len())
            .field("attached_image_count", &self.attached_images.len())
            .finish()
    }
}

impl Default for ToolContext {
    fn default() -> Self {
        Self::new()
    }
}

impl ToolContext {
    /// Creates a new context preloaded with BondSmith's 5 canonical publisher styles.
    #[must_use]
    pub fn new() -> Self {
        Self {
            active_scene: None,
            active_study_summary: None,
            styles: load_embedded_canonical_styles(),
            exporter: None,
            live_bridge: None,
            live_bridge_discovery: None,
            allowed_export_dir: None,
            live_scene_json: None,
            live_selection_ids: Vec::new(),
            live_atom_topology: None,
            live_nmr_snapshot: None,
            live_warnings: Vec::new(),
            attached_images: Vec::new(),
        }
    }

    #[must_use]
    pub fn with_scene(mut self, scene: SceneGraph) -> Self {
        self.active_scene = Some(scene);
        self
    }

    #[must_use]
    pub fn with_exporter(mut self, exporter: Arc<dyn FigureExporter>) -> Self {
        self.exporter = Some(exporter);
        self
    }

    #[must_use]
    pub fn with_live_bridge(mut self, bridge: LiveBridgeInfo) -> Self {
        self.live_bridge = Some(bridge);
        self
    }

    #[must_use]
    pub fn with_live_bridge_discovery(mut self, discovery: LiveBridgeDiscovery) -> Self {
        self.live_bridge_discovery = Some(discovery);
        self
    }

    #[must_use]
    pub fn with_allowed_export_dir(mut self, dir: PathBuf) -> Self {
        self.allowed_export_dir = Some(dir);
        self
    }

    #[must_use]
    pub fn with_live_scene_json(mut self, scene_json: impl Into<String>) -> Self {
        self.live_scene_json = Some(scene_json.into());
        self
    }

    #[must_use]
    pub fn with_live_selection_ids(mut self, ids: Vec<String>) -> Self {
        self.live_selection_ids = ids;
        self
    }

    #[must_use]
    pub fn with_live_atom_topology(mut self, topology: impl Into<String>) -> Self {
        self.live_atom_topology = Some(topology.into());
        self
    }

    #[must_use]
    pub fn with_live_nmr_snapshot(mut self, snapshot: LiveNmrSnapshot) -> Self {
        self.live_nmr_snapshot = Some(snapshot);
        self
    }

    #[must_use]
    pub fn with_live_warnings(mut self, warnings: Vec<StructureWarning>) -> Self {
        self.live_warnings = warnings;
        self
    }

    #[must_use]
    pub fn with_attached_images(mut self, images: Vec<ImageAttachment>) -> Self {
        self.attached_images = images;
        self
    }

    /// Returns a compact atom-ID -> element/neighbors/(x, y) topology table from
    /// `live_atom_topology`, `active_scene`, or `live_scene_json`.
    #[must_use]
    pub fn resolved_atom_topology(&self) -> Option<String> {
        if let Some(ref topo) = self.live_atom_topology
            && !topo.trim().is_empty()
        {
            return Some(topo.clone());
        }
        if let Some(ref scene) = self.active_scene
            && !scene.atoms.is_empty()
        {
            return Some(format_atom_topology_table(scene));
        }
        if let Some(ref raw) = self.live_scene_json
            && let Ok(scene) = serde_json::from_str::<SceneGraph>(raw)
            && !scene.atoms.is_empty()
        {
            return Some(format_atom_topology_table(&scene));
        }
        None
    }

    /// Resolves a style ID, failing on an unknown explicit `style_id` and defaulting to
    /// `acs_journal_14_4pt` when `style_id` is `None`.
    pub fn resolve_style(&self, style_id: Option<&str>) -> Result<JournalStyle, AiError> {
        if let Some(explicit) = style_id.map(str::trim).filter(|s| !s.is_empty()) {
            return self.styles.get(explicit).cloned().ok_or_else(|| {
                let known: Vec<&str> = self.styles.keys().map(String::as_str).collect();
                AiError::InvalidArgs {
                    tool: "style_id".to_owned(),
                    message: format!(
                        "unknown style_id `{explicit}` (available: {})",
                        known.join(", ")
                    ),
                }
            });
        }
        self.styles
            .get(DEFAULT_STYLE_ID)
            .or_else(|| self.styles.values().next())
            .cloned()
            .ok_or_else(|| AiError::Config(format!("style `{DEFAULT_STYLE_ID}` not available")))
    }
}

/// Loads all 5 canonical publisher styles from disk if found, falling back to compile-time TOMLs.
#[must_use]
pub fn load_embedded_canonical_styles() -> BTreeMap<String, JournalStyle> {
    if let Ok(raw_exe) = std::env::current_exe() {
        let exe = std::fs::canonicalize(&raw_exe).unwrap_or(raw_exe);
        if let Some(dir) = exe.parent() {
            for rel in [
                "../Resources/styles",
                "styles",
                "../lib/BondSmith/styles",
                "../share/bondsmith/styles",
            ] {
                if let Ok(styles) = load_styles_dir(&dir.join(rel))
                    && !styles.is_empty()
                {
                    return styles;
                }
            }
        }
    }
    if let Some(appdir) = std::env::var_os("APPDIR") {
        let base = PathBuf::from(appdir);
        for rel in ["usr/lib/BondSmith/styles", "usr/share/bondsmith/styles"] {
            if let Ok(styles) = load_styles_dir(&base.join(rel))
                && !styles.is_empty()
            {
                return styles;
            }
        }
    }
    let embedded: [(&str, &str); 5] = [
        (
            "acs_journal_14_4pt.toml",
            include_str!("../../../styles/acs_journal_14_4pt.toml"),
        ),
        (
            "rsc_journal_12_2pt.toml",
            include_str!("../../../styles/rsc_journal_12_2pt.toml"),
        ),
        (
            "wiley_angewandte.toml",
            include_str!("../../../styles/wiley_angewandte.toml"),
        ),
        (
            "nature_research.toml",
            include_str!("../../../styles/nature_research.toml"),
        ),
        (
            "slide_16_9_hd.toml",
            include_str!("../../../styles/slide_16_9_hd.toml"),
        ),
    ];
    let mut map = BTreeMap::new();
    for (name, src) in embedded {
        if let Ok(s) = JournalStyle::from_toml_str(name, src) {
            map.insert(s.id.clone(), s);
        }
    }
    map
}

/// Shared tool execution engine.
#[derive(Clone, Debug, Default)]
pub struct ToolEngine;

impl ToolEngine {
    #[must_use]
    pub const fn new() -> Self {
        Self
    }

    /// Returns the canonical JSON-Schema registry of all 11 BondSmith chemistry & NMR tools.
    #[must_use]
    pub fn tool_specs(&self) -> Vec<ToolSpec> {
        vec![
            ToolSpec {
                name: "analyze_molecule".to_owned(),
                description: "Parse a SMILES string or V2000/V3000 Molblock with RDKit + InChI 1.07 and return canonical SMILES, InChI, InChIKey, Hill formula, monoisotopic & average mass, calculated ESI HRMS adducts ([M+H]+, [M+Na]+, [M-H]-), and stereocenter/ring/heavy-atom counts.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "smiles": { "type": "string", "description": "SMILES string to analyze" },
                        "molblock": { "type": "string", "description": "Optional V2000/V3000 molblock (used if smiles omitted)" }
                    }
                }),
            },
            ToolSpec {
                name: "add_molecule_to_canvas".to_owned(),
                description: "Generate a clean CoordGen 2D layout from SMILES and place it into the active BondSmith SceneGraph without overlapping existing molecules.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "required": ["smiles"],
                    "properties": {
                        "smiles": { "type": "string", "description": "SMILES string of the molecule to add" },
                        "x": { "type": "number", "description": "Optional X placement coordinate in pt" },
                        "y": { "type": "number", "description": "Optional Y placement coordinate in pt" },
                        "label": { "type": "string", "description": "Optional caption/compound label (supports **bold**, _2, ^+, {#hex|text})" },
                        "color": { "type": "string", "description": "Optional hex highlight color (e.g. #c81e32)" },
                        "style_id": { "type": "string", "description": "Optional canonical style id (acs_journal_14_4pt, rsc_journal_12_2pt, wiley_angewandte, nature_research, slide_16_9_hd)" }
                    }
                }),
            },
            ToolSpec {
                name: "build_reaction_scheme".to_owned(),
                description: "Compile a declarative multi-panel reaction scheme JSON specification (molecules from SMILES, straight/equilibrium/resonance/retrosynthetic/block/curved arrows with rich-text conditions above/below, photoredox/hν/radical/Δ stamps, circular PG/R badges, ring fills, callout boxes, header bars) into an auto-spaced, zero-overlap BondSmith v0.2 SceneGraph.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "style_id": { "type": "string" },
                        "title": { "type": "string" },
                        "title_bar_fill_hex": { "type": "string" },
                        "panels": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "header": { "type": "string" },
                                    "header_fill_hex": { "type": "string" },
                                    "caption": { "type": "string" },
                                    "callout_box": {
                                        "type": "object",
                                        "properties": {
                                            "stroke_hex": { "type": "string" },
                                            "fill_hex": { "type": "string" },
                                            "stroke_width_pt": { "type": "number" },
                                            "corner_radius_pt": { "type": "number" },
                                            "top_badge": { "type": "string" }
                                        }
                                    },
                                    "rows": {
                                        "type": "array",
                                        "items": {
                                            "type": "object",
                                            "properties": {
                                                "item_gap_pt": { "type": "number" },
                                                "items": {
                                                    "type": "array",
                                                    "items": {
                                                        "type": "object",
                                                        "properties": {
                                                            "type": { "type": "string", "enum": ["molecule", "arrow", "stamp", "text"] },
                                                            "smiles": { "type": "string" },
                                                            "label": { "type": "string" },
                                                            "kind": { "type": "string" },
                                                            "above": { "type": "string" },
                                                            "below": { "type": "string" },
                                                            "markup": { "type": "string" },
                                                            "color": { "type": "string" }
                                                        },
                                                        "required": ["type"]
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        },
                        "rows": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "item_gap_pt": { "type": "number" },
                                    "items": {
                                        "type": "array",
                                        "items": {
                                            "type": "object",
                                            "properties": {
                                                "type": { "type": "string", "enum": ["molecule", "arrow", "stamp", "text"] },
                                                "smiles": { "type": "string" },
                                                "label": { "type": "string" },
                                                "kind": { "type": "string" },
                                                "above": { "type": "string" },
                                                "below": { "type": "string" },
                                                "markup": { "type": "string" },
                                                "color": { "type": "string" }
                                            },
                                            "required": ["type"]
                                        }
                                    }
                                }
                            }
                        },
                        "caption": { "type": "string" }
                    }
                }),
            },
            ToolSpec {
                name: "style_and_annotate_scene".to_owned(),
                description: "Mutate the active BondSmith SceneGraph: highlight atoms/bonds by index or element, attach circular badges, add translucent ring fills, add rich-text boxes/arrows/stamps/callout boxes, switch journal style, or horizontally align connected components.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "style_id": { "type": "string" },
                        "highlight_atom_indices": { "type": "array", "items": { "type": "integer" } },
                        "highlight_elements": { "type": "array", "items": { "type": "string" } },
                        "highlight_bond_indices": { "type": "array", "items": { "type": "integer" } },
                        "highlight_color": { "type": "string" },
                        "bold_bond_indices": { "type": "array", "items": { "type": "integer" } },
                        "dashed_bond_indices": { "type": "array", "items": { "type": "integer" } },
                        "badges": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "atom_index": { "type": "integer" },
                                    "radius_pt": { "type": "number" },
                                    "fill_hex": { "type": "string" },
                                    "stroke_hex": { "type": "string" },
                                    "label": { "type": "string" },
                                    "label_color_hex": { "type": "string" }
                                },
                                "required": ["atom_index", "fill_hex"]
                            }
                        },
                        "ring_fills": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "atom_indices": { "type": "array", "items": { "type": "integer" } },
                                    "fill_hex": { "type": "string" },
                                    "opacity": { "type": "number" }
                                },
                                "required": ["atom_indices", "fill_hex"]
                            }
                        },
                        "add_text_boxes": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "x": { "type": "number" },
                                    "y": { "type": "number" },
                                    "markup": { "type": "string" },
                                    "font_size_pt": { "type": "number" },
                                    "bg_fill_hex": { "type": "string" },
                                    "padding_pt": { "type": "number" }
                                },
                                "required": ["x", "y", "markup"]
                            }
                        },
                        "add_arrows": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "kind": { "type": "string" },
                                    "start": { "type": "object", "properties": { "x": { "type": "number" }, "y": { "type": "number" } }, "required": ["x", "y"] },
                                    "end": { "type": "object", "properties": { "x": { "type": "number" }, "y": { "type": "number" } }, "required": ["x", "y"] },
                                    "above": { "type": "string" },
                                    "below": { "type": "string" },
                                    "color": { "type": "string" }
                                },
                                "required": ["start", "end"]
                            }
                        },
                        "add_stamps": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "kind": { "type": "string" },
                                    "x": { "type": "number" },
                                    "y": { "type": "number" },
                                    "scale": { "type": "number" },
                                    "color": { "type": "string" },
                                    "fill_hex": { "type": "string" },
                                    "label": { "type": "string" }
                                },
                                "required": ["kind", "x", "y"]
                            }
                        },
                        "add_callout_box": {
                            "type": "object",
                            "properties": {
                                "stroke_hex": { "type": "string" },
                                "fill_hex": { "type": "string" },
                                "stroke_width_pt": { "type": "number" },
                                "corner_radius_pt": { "type": "number" },
                                "top_badge": { "type": "string" }
                            }
                        },
                        "align_components_horizontal_gap_pt": { "type": "number" }
                    }
                }),
            },
            ToolSpec {
                name: "export_publication_figure".to_owned(),
                description: "Export the active SceneGraph (or a supplied SceneGraph / .chem / .chemz path) to publication-grade SVG, PDF 1.4, or 600-DPI PNG using the attached renderer.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "required": ["format"],
                    "properties": {
                        "format": { "type": "string", "enum": ["svg", "pdf", "png_600dpi"] },
                        "style_id": { "type": "string" },
                        "study_path": { "type": "string", "description": "Optional path to .chem or .chemz file" },
                        "output_path": { "type": "string", "description": "Optional destination path (extension must match format: .svg, .pdf, or .png)" },
                        "overwrite": { "type": "boolean", "description": "Explicitly allow overwriting an existing file at output_path (default false)" },
                        "scene": {
                            "type": "object",
                            "description": "Optional explicit SceneGraph JSON",
                            "properties": {
                                "style_id": { "type": "string" },
                                "atoms": { "type": "array", "items": { "type": "object", "properties": { "element": { "type": "string" } } } },
                                "bonds": { "type": "array", "items": { "type": "object", "properties": { "order": { "type": "string" } } } }
                            }
                        }
                    }
                }),
            },
            ToolSpec {
                name: "process_bruker_1d_nmr".to_owned(),
                description: "Read and process a Bruker 1D experiment folder (fid + acqus) using pure-Rust spectra-io and nmr-dsp (digital filter correction, FFT, auto-phase, arPLS baseline, Fulmer solvent referencing) OR analyze the live on-screen NMR spectrum when `bruker_path` is omitted or `\"live\"`, returning metadata, diagnostics, SNR, unrounded parabolic peaks, and clustered first-order multiplets.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "bruker_path": { "type": "string", "description": "Optional filesystem path to Bruker 1D experiment folder containing fid and acqus (omit or pass \"live\" to analyze the live desktop NMR spectrum)" },
                        "max_peaks": { "type": "integer", "description": "Maximum peaks to return (default 40)" }
                    }
                }),
            },
            ToolSpec {
                name: "check_nmr_structure_consistency".to_owned(),
                description: "Perform a heuristic literature shift-window consistency check between a SMILES structure and observed 1H or 13C NMR peaks (or a Bruker 1D folder), cross-checking Fulmer (2010) residual solvent/water peaks. Explicitly heuristic — NOT DFT shift prediction.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "required": ["smiles"],
                    "properties": {
                        "smiles": { "type": "string" },
                        "nucleus": { "type": "string", "description": "1H or 13C (inferred from Bruker folder if omitted)" },
                        "solvent": { "type": "string", "description": "Solvent name (e.g. CDCl3, DMSO-d6, D2O, CD3OD)" },
                        "bruker_path": { "type": "string", "description": "Optional Bruker 1D folder to process & pick peaks from" },
                        "peaks": {
                            "type": "array",
                            "description": "Peak list (objects with {ppm, rel_intensity, polarity}; bare numeric ppm values also accepted)",
                            "items": {
                                "type": "object",
                                "required": ["ppm"],
                                "properties": {
                                    "ppm": { "type": "number" },
                                    "rel_intensity": { "type": "number" },
                                    "polarity": { "type": "string" }
                                }
                            }
                        }
                    }
                }),
            },
            ToolSpec {
                name: "draft_experimental_section".to_owned(),
                description: "Draft a copy-ready publication Experimental Section NMR + calculated HRMS paragraph in ACS, RSC, or Nature house style from SMILES, compound name, and NMR peak metadata (or directly from a Bruker folder / live on-screen NMR spectrum).".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "required": ["smiles", "compound_name"],
                    "properties": {
                        "smiles": { "type": "string" },
                        "compound_name": { "type": "string" },
                        "journal": { "type": "string", "enum": ["acs", "rsc", "nature"] },
                        "nucleus": { "type": "string" },
                        "spectrometer_mhz": { "type": "number" },
                        "solvent": { "type": "string" },
                        "bruker_path": { "type": "string", "description": "Optional Bruker 1D folder to extract clustered multiplets from when `peaks` is omitted" },
                        "peaks": {
                            "type": "array",
                            "description": "Peak list (objects with {ppm, multiplicity, integral, j_hz, ppm_range}; bare numeric ppm values also accepted)",
                            "items": {
                                "type": "object",
                                "required": ["ppm"],
                                "properties": {
                                    "ppm": { "type": "number" },
                                    "multiplicity": { "type": "string" },
                                    "integral": { "type": "number" },
                                    "j_hz": { "type": "array", "items": { "type": "number" } },
                                    "ppm_range": { "type": "array", "items": { "type": "number" } }
                                }
                            }
                        },
                        "yield_text": { "type": "string" },
                        "appearance": { "type": "string" }
                    }
                }),
            },
            ToolSpec {
                name: "inspect_study".to_owned(),
                description: "Inspect a .chemz archive, .chem package directory, or the active study session (including live desktop scene, selection IDs, atom topology, and live NMR snapshot over the Live Bridge).".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "path": { "type": "string", "description": "Optional path to .chemz archive or .chem directory" }
                    }
                }),
            },
            ToolSpec {
                name: "lookup_reagent".to_owned(),
                description: "Fuzzy, case-insensitive offline lookup in BondSmith's curated synthetic, medicinal, and photoredox reagent/catalyst/ligand/solvent library (317 entries), returning canonical name, aliases, formula, MW, role, RDKit-parseable SMILES, and journal condition markup.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "required": ["query"],
                    "properties": {
                        "query": { "type": "string", "description": "Reagent name, abbreviation, alias, formula, or role (e.g. HATU, Pd(PPh3)4, 4CzIPN, Dess-Martin, K2CO3, photocatalyst)" },
                        "limit": { "type": "integer", "description": "Maximum matches to return (default 8, max 25)" }
                    }
                }),
            },
            ToolSpec {
                name: "validate_structure".to_owned(),
                description: "Run deterministic scientific chemical structure validation (valence, formal charge, stereochemistry/wedge orientation, aromaticity, 2D drawing geometry, plus RDKit sanitization when loaded) on a SMILES string, a serialized BondSmith SceneGraph JSON, or the live open canvas when both are omitted.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "smiles": { "type": "string", "description": "Optional SMILES string to validate" },
                        "scene_json": { "type": "string", "description": "Optional serialized BondSmith SceneGraph JSON string to validate (omit both `smiles` and `scene_json` to validate the live open canvas)" }
                    }
                }),
            },
        ]
    }

    /// Executes a named tool against `ctx`, returning structured JSON and any mutated [`SceneGraph`].
    pub fn execute(
        &self,
        name: &str,
        args: Value,
        ctx: &mut ToolContext,
    ) -> Result<ToolExecutionOutput, AiError> {
        match name {
            "analyze_molecule" => exec_analyze_molecule(args),
            "add_molecule_to_canvas" => exec_add_molecule(args, ctx),
            "build_reaction_scheme" => exec_build_reaction_scheme(args, ctx),
            "style_and_annotate_scene" => exec_style_and_annotate(args, ctx),
            "export_publication_figure" => exec_export_figure(args, ctx),
            "process_bruker_1d_nmr" => exec_process_bruker(args, ctx),
            "check_nmr_structure_consistency" => exec_check_consistency(args, ctx),
            "draft_experimental_section" => exec_draft_experimental(args, ctx),
            "inspect_study" => exec_inspect_study(args, ctx),
            "lookup_reagent" => exec_lookup_reagent(args),
            "validate_structure" => exec_validate_structure(args, ctx),
            other => Err(AiError::UnknownTool(other.to_owned())),
        }
    }
}

/// Formats a compact, deterministic atom topology table for grounding AI atom-targeted edits
/// (`"Highlight Reactive Site"`, circular badges, ring fills) to exact real atom indices & IDs.
#[must_use]
pub fn format_atom_topology_table(scene: &SceneGraph) -> String {
    let mut id_to_idx: BTreeMap<u64, usize> = BTreeMap::new();
    let mut id_to_elem: BTreeMap<u64, &str> = BTreeMap::new();
    for (idx, a) in scene.atoms.iter().enumerate() {
        id_to_idx.insert(a.id.0, idx);
        id_to_elem.insert(a.id.0, a.element.as_str());
    }
    let mut adj: BTreeMap<u64, Vec<String>> = BTreeMap::new();
    for b in &scene.bonds {
        let ord = format!("{:?}", b.order).to_ascii_lowercase();
        let e_end = id_to_elem.get(&b.end.0).copied().unwrap_or("?");
        let i_end = id_to_idx.get(&b.end.0).copied().unwrap_or(0);
        adj.entry(b.begin.0)
            .or_default()
            .push(format!("idx={i_end}(id={},{}[{ord}])", b.end.0, e_end));

        let e_beg = id_to_elem.get(&b.begin.0).copied().unwrap_or("?");
        let i_beg = id_to_idx.get(&b.begin.0).copied().unwrap_or(0);
        adj.entry(b.end.0)
            .or_default()
            .push(format!("idx={i_beg}(id={},{}[{ord}])", b.begin.0, e_beg));
    }

    let mut lines = Vec::with_capacity(scene.atoms.len() + 1);
    lines.push(format!(
        "Atom Topology ({} atoms, {} bonds; style={}):",
        scene.atoms.len(),
        scene.bonds.len(),
        scene.style_id
    ));
    for (idx, a) in scene.atoms.iter().enumerate() {
        let chg = if a.formal_charge > 0 {
            format!("+{}", a.formal_charge)
        } else if a.formal_charge < 0 {
            format!("{}", a.formal_charge)
        } else {
            "0".to_owned()
        };
        let nbs = adj
            .get(&a.id.0)
            .map(|v| v.join(", "))
            .unwrap_or_default();
        lines.push(format!(
            "idx={idx} id={} {} q={chg} H={} ({:.1}, {:.1}) -> [{nbs}]",
            a.id.0, a.element, a.implicit_h, a.position.x, a.position.y
        ));
    }
    lines.join("\n")
}

// ============================================================================
// Bidirectional Live Bridge GET Client Helpers (1.5s timeout, PID & loopback verified)
// ============================================================================

/// Maximum HTTP response payload accepted from the local desktop Live Bridge (32 MiB).
const MAX_BRIDGE_RESPONSE_BYTES: u64 = 32 * 1024 * 1024;

fn live_bridge_http_client() -> Option<&'static reqwest::blocking::Client> {
    static CLIENT: OnceLock<Option<reqwest::blocking::Client>> = OnceLock::new();
    CLIENT
        .get_or_init(|| {
            reqwest::blocking::Client::builder()
                .timeout(Duration::from_millis(1500))
                .redirect(Policy::none())
                .build()
                .ok()
        })
        .as_ref()
}

pub(crate) fn resolve_live_bridge_info(ctx: &mut ToolContext) -> Option<LiveBridgeInfo> {
    let stale_or_invalid = ctx.live_bridge.as_ref().is_some_and(|b| {
        b.pid.is_some_and(|pid| !is_process_alive(pid))
            || validate_loopback_bridge_url(&b.url).is_err()
    });
    if stale_or_invalid {
        ctx.live_bridge = None;
    }
    if ctx.live_bridge.is_none()
        && let Some(ref cfg) = ctx.live_bridge_discovery
    {
        ctx.live_bridge = discover_live_bridge(
            cfg.url_override.as_deref(),
            cfg.token_override.as_deref(),
            cfg.discovery_file.as_deref(),
        );
    }
    ctx.live_bridge.clone()
}

fn live_bridge_get_json<T: serde::de::DeserializeOwned>(
    bridge: &LiveBridgeInfo,
    path: &str,
) -> Option<T> {
    if let Some(pid) = bridge.pid
        && !is_process_alive(pid)
    {
        return None;
    }
    let base_url = validate_loopback_bridge_url(&bridge.url).ok()?;
    let client = live_bridge_http_client()?;
    let url = format!("{}{path}", base_url.as_str().trim_end_matches('/'));
    let mut req = client.get(&url);
    if !bridge.token.is_empty() {
        req = req
            .header("X-BondSmith-Token", bridge.token.expose())
            .bearer_auth(bridge.token.expose());
    }
    let resp = req.send().ok()?;
    if !resp.status().is_success() {
        return None;
    }
    let mut buf = Vec::new();
    resp.take(MAX_BRIDGE_RESPONSE_BYTES + 1)
        .read_to_end(&mut buf)
        .ok()?;
    if (buf.len() as u64) > MAX_BRIDGE_RESPONSE_BYTES {
        return None;
    }
    serde_json::from_slice::<T>(&buf).ok()
}

#[derive(Deserialize)]
#[serde(untagged)]
enum LiveScenePayload {
    Wrapped { scene: SceneGraph },
    Direct(SceneGraph),
}

#[derive(Deserialize)]
#[serde(untagged)]
enum SelectionIdItem {
    Str(String),
    Num(u64),
}

impl SelectionIdItem {
    fn into_string(self) -> String {
        match self {
            Self::Str(s) => s,
            Self::Num(n) => n.to_string(),
        }
    }
}

#[derive(Deserialize)]
#[serde(untagged)]
enum LiveSelectionPayload {
    Selection { selection: Vec<SelectionIdItem> },
    SelectionIds { selection_ids: Vec<SelectionIdItem> },
    Ids { ids: Vec<SelectionIdItem> },
    Direct(Vec<SelectionIdItem>),
}

#[derive(Deserialize)]
#[serde(untagged)]
enum LiveNmrPayload {
    Nmr { nmr: LiveNmrSnapshot },
    Snapshot { snapshot: LiveNmrSnapshot },
    Direct(LiveNmrSnapshot),
}

/// Fetches `GET /api/study` from a live BondSmith desktop instance (gracefully returning `None`
/// if unavailable, dead PID, non-loopback URL, 404, oversized > 32 MiB, or timeout > 1.5s).
#[must_use]
pub fn fetch_live_study(bridge: &LiveBridgeInfo) -> Option<Value> {
    live_bridge_get_json::<Value>(bridge, "/api/study")
}

/// Fetches `GET /api/scene` from a live BondSmith desktop instance.
#[must_use]
pub fn fetch_live_scene(bridge: &LiveBridgeInfo) -> Option<SceneGraph> {
    match live_bridge_get_json::<LiveScenePayload>(bridge, "/api/scene")? {
        LiveScenePayload::Wrapped { scene } | LiveScenePayload::Direct(scene) => Some(scene),
    }
}

/// Fetches `GET /api/selection` from a live BondSmith desktop instance.
#[must_use]
pub fn fetch_live_selection(bridge: &LiveBridgeInfo) -> Option<Vec<String>> {
    let items = match live_bridge_get_json::<LiveSelectionPayload>(bridge, "/api/selection")? {
        LiveSelectionPayload::Selection { selection } => selection,
        LiveSelectionPayload::SelectionIds { selection_ids } => selection_ids,
        LiveSelectionPayload::Ids { ids } => ids,
        LiveSelectionPayload::Direct(v) => v,
    };
    Some(items.into_iter().map(SelectionIdItem::into_string).collect())
}

/// Fetches `GET /api/nmr` from a live BondSmith desktop instance.
#[must_use]
pub fn fetch_live_nmr(bridge: &LiveBridgeInfo) -> Option<LiveNmrSnapshot> {
    match live_bridge_get_json::<LiveNmrPayload>(bridge, "/api/nmr")? {
        LiveNmrPayload::Nmr { nmr }
        | LiveNmrPayload::Snapshot { snapshot: nmr }
        | LiveNmrPayload::Direct(nmr) => Some(nmr),
    }
}

fn resolve_live_nmr_snapshot(ctx: &mut ToolContext) -> Option<LiveNmrSnapshot> {
    if let Some(bridge) = resolve_live_bridge_info(ctx) {
        if let Some(fetched) = fetch_live_nmr(&bridge) {
            ctx.live_nmr_snapshot = Some(fetched.clone());
            return Some(fetched);
        }
        return None;
    }
    ctx.live_nmr_snapshot.clone()
}

fn exec_lookup_reagent(args: Value) -> Result<ToolExecutionOutput, AiError> {
    let query = args
        .get("query")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "lookup_reagent".to_owned(),
            message: "`query` is required and must be non-empty".to_owned(),
        })?;
    let limit = args
        .get("limit")
        .and_then(Value::as_u64)
        .unwrap_or(8)
        .clamp(1, 25) as usize;
    let all_matches = lookup_reagent(query);
    let total_matches = all_matches.len();
    let shown: Vec<Value> = all_matches
        .into_iter()
        .take(limit)
        .map(|entry| serde_json::to_value(entry).unwrap_or_else(|_| json!({})))
        .collect();

    let summary = if let Some(first) = shown.first() {
        format!(
            "Found {total_matches} reagent match(es) for `{query}` (top: {}, MW {})",
            first
                .get("canonical_name")
                .and_then(Value::as_str)
                .unwrap_or("?"),
            first
                .get("mw")
                .and_then(Value::as_f64)
                .map(|m| format!("{m:.2}"))
                .unwrap_or_else(|| "?".to_owned())
        )
    } else {
        format!("No offline reagent catalog matches for `{query}`")
    };

    Ok(ToolExecutionOutput {
        result: json!({
            "query": query,
            "total_matches": total_matches,
            "matches": shown,
        }),
        mutated_scene: None,
        summary,
    })
}

fn exec_analyze_molecule(args: Value) -> Result<ToolExecutionOutput, AiError> {
    let bridge = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
    let mol = if let Some(smiles) = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        bridge
            .from_smiles(smiles)
            .map_err(|e| AiError::Chemistry(format!("RDKit SMILES parse failed: {e}")))?
    } else if let Some(mb) = args
        .get("molblock")
        .and_then(Value::as_str)
        .filter(|s| !s.trim().is_empty())
    {
        bridge
            .properties_from_molblock(mb)
            .map_err(|e| AiError::Chemistry(format!("RDKit molblock parse failed: {e}")))?
    } else {
        return Err(AiError::InvalidArgs {
            tool: "analyze_molecule".to_owned(),
            message: "expected non-empty `smiles` or `molblock`".to_owned(),
        });
    };

    let props = mol
        .properties()
        .map_err(|e| AiError::Chemistry(e.to_string()))?;

    let heavy_atoms = mol.atoms.iter().filter(|a| a.atomic_num > 1).count();
    let ring_count = mol
        .bonds
        .len()
        .saturating_add(mol.num_fragments as usize)
        .saturating_sub(mol.atoms.len());
    let stereocenters = mol
        .stereo
        .iter()
        .filter(|s| s.kind == chem_rdkit_bridge::StereoKind::Atom)
        .count();

    let adducts = props.adducts.as_ref().map(|a| {
        json!({
            "m_plus_h": round4(a.m_plus_h),
            "m_plus_na": round4(a.m_plus_na),
            "m_plus_k": round4(a.m_plus_k),
            "m_minus_h": round4(a.m_minus_h),
            "m_plus_cl": round4(a.m_plus_cl),
        })
    });

    let result = json!({
        "canonical_smiles": props.canonical_smiles,
        "inchi": props.inchi,
        "inchikey": props.inchikey,
        "hill_formula": props.hill_formula,
        "monoisotopic_mass": props.monoisotopic_mass,
        "average_mw": props.average_mw,
        "net_charge": props.net_charge,
        "hrms_adducts": adducts,
        "heavy_atom_count": heavy_atoms,
        "bond_count": mol.bonds.len(),
        "ring_count_cyclomatic": ring_count,
        "stereocenter_count": stereocenters,
        "num_fragments": mol.num_fragments,
        "cip_labels": props.cip.iter().map(|c| format!("{:?}#{}={}", c.kind, c.index, String::from(c.label.clone()))).collect::<Vec<_>>(),
    });

    let summary = format!(
        "Analyzed {} ({}, exact mass {:.4} Da, InChIKey {})",
        props.hill_formula,
        props.canonical_smiles,
        props.monoisotopic_mass,
        props.inchikey.as_deref().unwrap_or("N/A")
    );
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}

fn exec_add_molecule(args: Value, ctx: &mut ToolContext) -> Result<ToolExecutionOutput, AiError> {
    let smiles = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "add_molecule_to_canvas".to_owned(),
            message: "`smiles` is required".to_owned(),
        })?;
    let style_id = args.get("style_id").and_then(Value::as_str);
    let style = ctx.resolve_style(style_id)?;
    let bridge = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
    let mol = bridge
        .from_smiles(smiles)
        .map_err(|e| AiError::Chemistry(e.to_string()))?;

    let mut scene = if let Some(bridge) = resolve_live_bridge_info(ctx)
        && let Some(live_scene) = fetch_live_scene(&bridge)
    {
        live_scene
    } else if let Some(ref active) = ctx.active_scene {
        active.clone()
    } else {
        SceneGraph::new(&style.id)
    };

    let x_val = args.get("x").filter(|v| !v.is_null());
    let y_val = args.get("y").filter(|v| !v.is_null());
    let pos = match (x_val, y_val) {
        (Some(xv), Some(yv)) => {
            let x = xv.as_f64().filter(|v| v.is_finite()).ok_or_else(|| AiError::InvalidArgs {
                tool: "add_molecule_to_canvas".to_owned(),
                message: "`x` must be a finite number".to_owned(),
            })?;
            let y = yv.as_f64().filter(|v| v.is_finite()).ok_or_else(|| AiError::InvalidArgs {
                tool: "add_molecule_to_canvas".to_owned(),
                message: "`y` must be a finite number".to_owned(),
            })?;
            Some((x, y))
        }
        (None, None) => None,
        _ => {
            return Err(AiError::InvalidArgs {
                tool: "add_molecule_to_canvas".to_owned(),
                message: "provide both `x` and `y`, or omit both for automatic placement".to_owned(),
            });
        }
    };
    let label = args.get("label").and_then(Value::as_str);
    let color = args.get("color").and_then(Value::as_str);

    let (added_ids, center) = add_molecule_to_scene(&mut scene, &mol, pos, label, color, &style)?;
    refresh_context_after_scene_mutation(ctx, &scene);

    let props = mol
        .properties()
        .map_err(|e| AiError::Chemistry(e.to_string()))?;
    let result = json!({
        "added_atom_ids": added_ids,
        "placed_center_pt": { "x": center.x, "y": center.y },
        "formula": props.hill_formula,
        "canonical_smiles": props.canonical_smiles,
        "inchikey": props.inchikey,
        "total_scene_atoms": scene.atoms.len(),
        "total_scene_bonds": scene.bonds.len(),
    });
    let summary = format!(
        "Added {} ({} atoms) at ({:.1}, {:.1}) pt",
        props.hill_formula,
        added_ids.len(),
        center.x,
        center.y
    );
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: Some(scene),
        summary,
    })
}

fn exec_build_reaction_scheme(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let spec: ReactionSchemeSpec = serde_json::from_value(args).map_err(|e| {
        AiError::InvalidArgs {
            tool: "build_reaction_scheme".to_owned(),
            message: e.to_string(),
        }
    })?;
    let style = ctx.resolve_style(spec.style_id.as_deref())?;
    let (scene, summary_dto) = build_reaction_scheme(&spec, &style)?;
    refresh_context_after_scene_mutation(ctx, &scene);

    let summary = format!(
        "Built {}-panel reaction scheme in {} ({} atoms, {} bonds, {} arrows, {} shapes, {:.1}x{:.1} pt)",
        summary_dto.panels,
        summary_dto.style_id,
        summary_dto.atoms,
        summary_dto.bonds,
        summary_dto.arrows,
        summary_dto.shapes,
        summary_dto.width_pt,
        summary_dto.height_pt
    );
    let result = json!({
        "summary": summary_dto,
        "scene": scene,
    });
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: Some(scene),
        summary,
    })
}

fn exec_style_and_annotate(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let spec: StyleAnnotateSpec = serde_json::from_value(args).map_err(|e| {
        AiError::InvalidArgs {
            tool: "style_and_annotate_scene".to_owned(),
            message: e.to_string(),
        }
    })?;
    if let Some(ref sid) = spec.style_id {
        let _ = ctx.resolve_style(Some(sid))?;
    }
    let mut scene = if let Some(bridge) = resolve_live_bridge_info(ctx)
        && let Some(live_scene) = fetch_live_scene(&bridge)
    {
        live_scene
    } else if let Some(ref active) = ctx.active_scene {
        active.clone()
    } else if let Some(ref raw_json) = ctx.live_scene_json
        && let Ok(parsed) = serde_json::from_str::<SceneGraph>(raw_json)
    {
        parsed
    } else {
        SceneGraph::new(DEFAULT_STYLE_ID)
    };

    let changes = style_and_annotate_scene(&mut scene, &spec)?;
    refresh_context_after_scene_mutation(ctx, &scene);

    let result = json!({
        "changes_applied": changes,
        "style_id": scene.style_id,
        "atoms": scene.atoms.len(),
        "bonds": scene.bonds.len(),
        "arrows": scene.arrows.len(),
        "text_boxes": scene.text_boxes.len(),
        "stamps": scene.stamps.len(),
        "shapes": scene.shapes.len(),
        "ring_fills": scene.ring_fills.len(),
    });
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: Some(scene),
        summary: format!("Applied {changes} style/annotation mutation(s) to SceneGraph"),
    })
}

fn exec_export_figure(args: Value, ctx: &mut ToolContext) -> Result<ToolExecutionOutput, AiError> {
    let fmt_str = args
        .get("format")
        .and_then(Value::as_str)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "export_publication_figure".to_owned(),
            message: "`format` is required (svg, pdf, or png_600dpi)".to_owned(),
        })?;
    let format = ExportFormat::parse(fmt_str)?;
    let exporter = ctx.exporter.clone().ok_or_else(|| {
        AiError::NoRenderer(
            "no FigureExporter is attached in this host context; connect chem-render to export vector/raster figures"
                .to_owned(),
        )
    })?;

    let scene = if let Some(scene_val) = args.get("scene") {
        serde_json::from_value::<SceneGraph>(scene_val.clone()).map_err(|e| {
            AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: format!("invalid `scene`: {e}"),
            }
        })?
    } else if let Some(path_str) = args.get("study_path").and_then(Value::as_str) {
        let study = load_study_path(Path::new(path_str))?;
        study
            .compounds
            .into_values()
            .next()
            .map(|c| c.structure)
            .ok_or_else(|| AiError::Scene("study contains no compounds".to_owned()))?
    } else if let Some(bridge) = resolve_live_bridge_info(ctx)
        && let Some(live_scene) = fetch_live_scene(&bridge)
    {
        live_scene
    } else if let Some(ref active) = ctx.active_scene {
        active.clone()
    } else {
        return Err(AiError::InvalidArgs {
            tool: "export_publication_figure".to_owned(),
            message: "no active SceneGraph, `scene`, or `study_path` supplied".to_owned(),
        });
    };

    // An explicit `style_id` argument is validated strictly; a scene's own (possibly custom,
    // user-loaded) `style_id` falls back to the default style instead of failing the export.
    let style = match args
        .get("style_id")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(explicit) => ctx.resolve_style(Some(explicit))?,
        None => match ctx.styles.get(scene.style_id.as_str()) {
            Some(s) => s.clone(),
            None => ctx.resolve_style(None)?,
        },
    };
    let exported = exporter.export(&scene, &style, format)?;

    let overwrite = args
        .get("overwrite")
        .and_then(Value::as_bool)
        .unwrap_or(false);

    let mut written_path: Option<String> = None;
    if let Some(out) = args
        .get("output_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let p = Path::new(out);
        let expected_ext = format.extension();
        let actual_ext = p.extension().and_then(|e| e.to_str()).unwrap_or("");
        if !actual_ext.eq_ignore_ascii_case(expected_ext) {
            return Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: format!(
                    "output_path `{out}` must end with `.{expected_ext}` for format `{}`",
                    fmt_str
                ),
            });
        }
        if let Ok(meta) = std::fs::symlink_metadata(p)
            && meta.file_type().is_symlink()
        {
            return Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: format!("refusing to export through symlink `{out}`"),
            });
        }
        if let Some(ref allowed_dir) = ctx.allowed_export_dir {
            ensure_path_within_dir(p, allowed_dir)?;
        }
        if let Some(parent) = p.parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent)?;
        }
        if overwrite {
            std::fs::write(p, &exported.bytes)?;
        } else {
            match OpenOptions::new().write(true).create_new(true).open(p) {
                Ok(mut f) => {
                    f.write_all(&exported.bytes)?;
                    f.sync_all()?;
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                    return Err(AiError::InvalidArgs {
                        tool: "export_publication_figure".to_owned(),
                        message: format!(
                            "refusing to overwrite existing file `{out}` without explicit `overwrite: true`"
                        ),
                    });
                }
                Err(e) => return Err(AiError::Io(e)),
            }
        }
        written_path = Some(out.to_owned());
    }

    let mut svg_omitted = false;
    let mut result = json!({
        "format": exported.format,
        "mime_type": exported.format.mime_type(),
        "extension": exported.format.extension(),
        "byte_length": exported.bytes.len(),
        "width_pt": exported.width_pt,
        "height_pt": exported.height_pt,
        "output_path": written_path,
    });
    if let Some(obj) = result.as_object_mut() {
        if exported.format == ExportFormat::Svg {
            if exported.bytes.len() > MAX_INLINE_SVG_BYTES {
                svg_omitted = true;
                obj.insert("svg_omitted".to_owned(), Value::Bool(true));
                obj.insert(
                    "svg_omitted_reason".to_owned(),
                    Value::String("exceeds_inline_limit_512kib".to_owned()),
                );
                obj.insert("bytes".to_owned(), json!(exported.bytes.len()));
            } else {
                let svg_val = match String::from_utf8(exported.bytes.clone()) {
                    Ok(s) => Value::String(s),
                    Err(_) => Value::Null,
                };
                obj.insert("svg_text".to_owned(), svg_val);
            }
        } else {
            obj.insert("svg_text".to_owned(), Value::Null);
        }
    }
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary: if svg_omitted {
            format!(
                "Exported SVG figure ({} bytes, {:.1}x{:.1} pt; inline SVG omitted > {} bytes)",
                exported.bytes.len(),
                exported.width_pt,
                exported.height_pt,
                MAX_INLINE_SVG_BYTES
            )
        } else {
            format!(
                "Exported {} figure ({} bytes, {:.1}x{:.1} pt)",
                exported.format.extension().to_uppercase(),
                exported.bytes.len(),
                exported.width_pt,
                exported.height_pt
            )
        },
    })
}

fn exec_process_bruker(args: Value, ctx: &mut ToolContext) -> Result<ToolExecutionOutput, AiError> {
    let max_peaks = args
        .get("max_peaks")
        .and_then(Value::as_u64)
        .unwrap_or(40) as usize;

    let path_opt = args
        .get("bruker_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty());

    let summary_dto = match path_opt {
        Some(p) if !p.eq_ignore_ascii_case("live") => process_bruker_1d(Path::new(p), max_peaks)?,
        _ => {
            if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
                process_live_nmr_snapshot(&snap, max_peaks)?
            } else {
                return Err(AiError::InvalidArgs {
                    tool: "process_bruker_1d_nmr".to_owned(),
                    message: "`bruker_path` is required when no live NMR spectrum is active"
                        .to_owned(),
                });
            }
        }
    };

    let summary = format!(
        "Processed {} {} ({:.1} MHz, {}): {} peaks, {} multiplets, SNR {:.1}, PH0 {:.1}°",
        summary_dto.nucleus,
        summary_dto.pulse_program,
        summary_dto.spectrometer_mhz,
        summary_dto.solvent,
        summary_dto.peaks.len(),
        summary_dto.multiplets.len(),
        summary_dto.snr,
        summary_dto.ph0_deg
    );
    Ok(ToolExecutionOutput {
        result: serde_json::to_value(&summary_dto)?,
        mutated_scene: None,
        summary,
    })
}

fn exec_check_consistency(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let smiles = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "check_nmr_structure_consistency".to_owned(),
            message: "`smiles` is required".to_owned(),
        })?;

    let bridge = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
    let mol = bridge
        .from_smiles(smiles)
        .map_err(|e| AiError::Chemistry(e.to_string()))?;

    let (peaks, inferred_nuc, inferred_solvent, temp_k, pre_excluded) = if let Some(bpath) = args
        .get("bruker_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("live"))
    {
        let proc = process_bruker_1d(Path::new(bpath), 50)?;
        (
            proc.peaks,
            Some(proc.nucleus),
            Some(proc.solvent),
            proc.temperature_k,
            proc.excluded_peaks,
        )
    } else if args.get("peaks").is_some_and(|v| !v.is_null()) {
        let pks = parse_flexible_peaks(args.get("peaks"))?;
        (pks, None, None, None, Vec::new())
    } else if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
        let proc = process_live_nmr_snapshot(&snap, 50)?;
        (
            proc.peaks,
            Some(proc.nucleus),
            Some(proc.solvent),
            proc.temperature_k,
            proc.excluded_peaks,
        )
    } else {
        (Vec::new(), None, None, None, Vec::new())
    };

    let nucleus = args
        .get("nucleus")
        .and_then(Value::as_str)
        .map(ToOwned::to_owned)
        .or(inferred_nuc)
        .unwrap_or_else(|| "1H".to_owned());
    let solvent = args
        .get("solvent")
        .and_then(Value::as_str)
        .map(ToOwned::to_owned)
        .or(inferred_solvent);

    let mut report = check_nmr_structure_consistency_with_temp(
        &mol,
        &peaks,
        &nucleus,
        solvent.as_deref(),
        temp_k,
    )?;
    if !pre_excluded.is_empty() {
        for m in pre_excluded {
            if !report
                .solvent_matches
                .iter()
                .any(|e| (e.ppm - m.ppm).abs() < 1e-4)
            {
                report.solvent_matches.push(m);
            }
        }
    }
    let summary = format!(
        "Heuristic {} consistency check for {}: {} non-solvent peaks, {} solvent matches, {} finding(s)",
        report.nucleus,
        report.formula,
        report.non_solvent_peak_count,
        report.solvent_matches.len(),
        report.findings.len()
    );
    Ok(ToolExecutionOutput {
        result: serde_json::to_value(&report)?,
        mutated_scene: None,
        summary,
    })
}

fn exec_draft_experimental(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    // Allow flexible `peaks` (bare ppm floats or full NmrPeak objects)
    let mut normalized = args.clone();
    let has_explicit_peaks = if let Some(obj) = normalized.as_object_mut()
        && let Some(pks_val) = obj.get("peaks").cloned()
    {
        let parsed = parse_flexible_peaks(Some(&pks_val))?;
        let non_empty = !parsed.is_empty();
        obj.insert("peaks".to_owned(), serde_json::to_value(parsed)?);
        non_empty
    } else {
        false
    };

    if !has_explicit_peaks {
        let maybe_proc = if let Some(bpath) = args
            .get("bruker_path")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("live"))
        {
            Some(process_bruker_1d(Path::new(bpath), 50)?)
        } else if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
            Some(process_live_nmr_snapshot(&snap, 50)?)
        } else {
            None
        };

        if let Some(proc) = maybe_proc
            && let Some(obj) = normalized.as_object_mut()
        {
            let chosen = if !proc.multiplets.is_empty() {
                proc.multiplets
            } else {
                proc.peaks
            };
            obj.insert("peaks".to_owned(), serde_json::to_value(chosen)?);
            if obj.get("nucleus").and_then(Value::as_str).is_none() {
                obj.insert("nucleus".to_owned(), json!(proc.nucleus));
            }
            if obj.get("spectrometer_mhz").and_then(Value::as_f64).is_none()
                && proc.spectrometer_mhz.is_finite()
                && proc.spectrometer_mhz > 0.0
            {
                obj.insert("spectrometer_mhz".to_owned(), json!(proc.spectrometer_mhz));
            }
            if obj.get("solvent").and_then(Value::as_str).is_none()
                && !proc.solvent.trim().is_empty()
            {
                obj.insert("solvent".to_owned(), json!(proc.solvent));
            }
        }
    }

    let req: ExperimentalDraftRequest =
        serde_json::from_value(normalized).map_err(|e| AiError::InvalidArgs {
            tool: "draft_experimental_section".to_owned(),
            message: e.to_string(),
        })?;
    let bridge = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
    let mol = bridge
        .from_smiles(req.smiles.trim())
        .map_err(|e| AiError::Chemistry(e.to_string()))?;
    let draft = draft_experimental_section(&req, &mol)?;
    let summary = format!(
        "Drafted {:?} Experimental Section for {} ({})",
        draft.journal, draft.compound_name, draft.formula
    );
    Ok(ToolExecutionOutput {
        result: serde_json::to_value(&draft)?,
        mutated_scene: None,
        summary,
    })
}

fn exec_inspect_study(args: Value, ctx: &mut ToolContext) -> Result<ToolExecutionOutput, AiError> {
    if let Some(path_str) = args
        .get("path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let study = load_study_path(Path::new(path_str))?;
        let compounds: Vec<Value> = study
            .compounds
            .values()
            .map(|c| {
                json!({
                    "id": c.meta.id,
                    "label": c.meta.display_label,
                    "name": c.meta.name,
                    "smiles": c.meta.smiles,
                    "formula": c.meta.formula,
                    "inchikey": c.meta.inchi_key,
                    "atoms": c.structure.atoms.len(),
                    "bonds": c.structure.bonds.len(),
                    "spectra": c.spectra.values().map(|s| json!({
                        "id": s.meta.id,
                        "nucleus": s.meta.nucleus,
                        "mhz": s.meta.spectrometer_mhz,
                        "solvent": s.meta.solvent,
                        "vendor": s.meta.vendor,
                    })).collect::<Vec<_>>(),
                })
            })
            .collect();
        let result = json!({
            "source": path_str,
            "study_id": study.manifest.study_id,
            "title": study.manifest.title,
            "active_style_id": study.style.active_style_id,
            "compound_count": compounds.len(),
            "compounds": compounds,
        });
        return Ok(ToolExecutionOutput {
            result,
            mutated_scene: None,
            summary: format!(
                "Inspected study `{}` ({} compound(s))",
                study.manifest.title,
                study.compounds.len()
            ),
        });
    }

    // Always re-fetch fresh live state when connected to a desktop Live Bridge (never serve
    // stale cached fields from an earlier tool call, and do NOT call GET /api/nmr here — use
    // `/api/study`'s existing `nmr_experiment` summary instead).
    let live_bridge = resolve_live_bridge_info(ctx);
    if live_bridge.is_none()
        && let Some(ref active_summary) = ctx.active_study_summary
    {
        let mut enriched = active_summary.clone();
        let effective_warnings: Vec<StructureWarning> = if !ctx.live_warnings.is_empty() {
            ctx.live_warnings.clone()
        } else {
            parse_live_study_warnings(active_summary)
        };
        if let Some(obj) = enriched.as_object_mut() {
            if !ctx.live_selection_ids.is_empty() && !obj.contains_key("selection_ids") {
                obj.insert("selection_ids".to_owned(), json!(ctx.live_selection_ids));
            }
            if let Some(topo) = ctx.resolved_atom_topology()
                && !obj.contains_key("atom_topology")
            {
                obj.insert("atom_topology".to_owned(), Value::String(topo));
            }
            if !effective_warnings.is_empty() {
                if !obj.contains_key("warnings") {
                    obj.insert("warnings".to_owned(), json!(effective_warnings));
                }
                if !obj.contains_key("warnings_summary") {
                    obj.insert(
                        "warnings_summary".to_owned(),
                        Value::String(format_structure_warnings_summary(&effective_warnings)),
                    );
                }
            }
            if let Some(ref nmr) = ctx.live_nmr_snapshot
                && !obj.contains_key("live_nmr")
            {
                obj.insert(
                    "live_nmr".to_owned(),
                    json!({
                        "nucleus": nmr.nucleus,
                        "spectrometer_mhz": nmr.spectrometer_mhz,
                        "solvent": nmr.solvent,
                        "points": nmr.intensity.len(),
                        "ph0_deg": nmr.ph0_deg,
                        "ph1_deg": nmr.ph1_deg,
                        "manual_shift_delta_ppm": nmr.manual_shift_delta_ppm,
                        "baseline_applied": nmr.baseline_applied,
                        "experiment_title": nmr.experiment_title,
                    }),
                );
            }
        }
        let summary = if effective_warnings.is_empty() {
            "Returned active study summary".to_owned()
        } else {
            format!(
                "Returned active study summary ({} active structure validation warning(s))",
                effective_warnings.len()
            )
        };
        return Ok(ToolExecutionOutput {
            result: enriched,
            mutated_scene: None,
            summary,
        });
    }

    let mut live_study: Option<Value> = None;
    if let Some(bridge) = live_bridge {
        live_study = fetch_live_study(&bridge);
        if let Some(ref st) = live_study {
            ctx.live_warnings = parse_live_study_warnings(st);
        }
        if let Some(sc) = fetch_live_scene(&bridge) {
            ctx.live_atom_topology = Some(format_atom_topology_table(&sc));
            ctx.active_scene = Some(sc);
        }
        if let Some(sel) = fetch_live_selection(&bridge) {
            ctx.live_selection_ids = sel;
        }
    }

    if ctx.active_scene.is_none()
        && let Some(ref raw) = ctx.live_scene_json
        && let Ok(sc) = serde_json::from_str::<SceneGraph>(raw)
    {
        ctx.live_atom_topology = Some(format_atom_topology_table(&sc));
        ctx.active_scene = Some(sc);
    }

    let scene_summary = ctx.active_scene.as_ref().map(|s| {
        json!({
            "style_id": s.style_id,
            "atoms": s.atoms.len(),
            "bonds": s.bonds.len(),
            "arrows": s.arrows.len(),
            "text_boxes": s.text_boxes.len(),
            "shapes": s.shapes.len(),
            "stamps": s.stamps.len(),
        })
    });
    let nmr_summary = live_study
        .as_ref()
        .and_then(|v| v.get("nmr_experiment"))
        .filter(|v| !v.is_null())
        .cloned()
        .or_else(|| {
            ctx.live_nmr_snapshot.as_ref().map(|nmr| {
                json!({
                    "nucleus": nmr.nucleus,
                    "spectrometer_mhz": nmr.spectrometer_mhz,
                    "solvent": nmr.solvent,
                    "points": nmr.intensity.len(),
                    "ph0_deg": nmr.ph0_deg,
                    "ph1_deg": nmr.ph1_deg,
                    "manual_shift_delta_ppm": nmr.manual_shift_delta_ppm,
                    "baseline_applied": nmr.baseline_applied,
                    "experiment_title": nmr.experiment_title,
                })
            })
        });
    let warnings_summary = (!ctx.live_warnings.is_empty())
        .then(|| format_structure_warnings_summary(&ctx.live_warnings));
    let base_summary = if live_study.is_some() {
        "Inspected live BondSmith desktop study via bidirectional bridge"
    } else {
        "Inspected active session"
    };
    let summary = if ctx.live_warnings.is_empty() {
        base_summary.to_owned()
    } else {
        format!(
            "{base_summary} ({} active structure validation warning(s))",
            ctx.live_warnings.len()
        )
    };
    Ok(ToolExecutionOutput {
        result: json!({
            "source": if live_study.is_some() { "live_desktop_bridge" } else { "active_session" },
            "live_study": live_study,
            "active_scene": scene_summary,
            "selection_ids": ctx.live_selection_ids,
            "atom_topology": ctx.resolved_atom_topology(),
            "live_nmr": nmr_summary,
            "warnings": ctx.live_warnings,
            "warnings_summary": warnings_summary,
        }),
        mutated_scene: None,
        summary,
    })
}

/// Extracts any optional `"warnings"` array from a Live Bridge `GET /api/study` JSON payload,
/// gracefully defaulting to an empty `Vec` when absent or non-array.
#[must_use]
pub fn parse_live_study_warnings(study: &Value) -> Vec<StructureWarning> {
    let Some(arr) = study.get("warnings").and_then(Value::as_array) else {
        return Vec::new();
    };
    arr.iter()
        .filter_map(|item| serde_json::from_value::<StructureWarning>(item.clone()).ok())
        .collect()
}

/// Formats a concise plain-text summary of active [`StructureWarning`] diagnostics for AI
/// system prompts and `inspect_study` outputs.
#[must_use]
pub fn format_structure_warnings_summary(warnings: &[StructureWarning]) -> String {
    if warnings.is_empty() {
        return "No active structure validation warnings.".to_owned();
    }
    let mut errors = 0usize;
    let mut warns = 0usize;
    let mut infos = 0usize;
    for w in warnings {
        match w.severity {
            WarningSeverity::Error => errors += 1,
            WarningSeverity::Warning => warns += 1,
            WarningSeverity::Info => infos += 1,
        }
    }
    const MAX_SHOWN: usize = 20;
    let mut lines = Vec::with_capacity(warnings.len().min(MAX_SHOWN) + 2);
    lines.push(format!(
        "Active structure validation diagnostics ({errors} error(s), {warns} warning(s), {infos} info):"
    ));
    for w in warnings.iter().take(MAX_SHOWN) {
        let sev = match w.severity {
            WarningSeverity::Error => "ERROR",
            WarningSeverity::Warning => "WARNING",
            WarningSeverity::Info => "INFO",
        };
        let cat = match w.category {
            WarningCategory::Valence => "valence",
            WarningCategory::Stereochemistry => "stereochemistry",
            WarningCategory::Geometry => "geometry",
            WarningCategory::Sanitization => "sanitization",
            WarningCategory::Aromaticity => "aromaticity",
            WarningCategory::Charge => "charge",
        };
        let mut target_parts = Vec::new();
        if !w.atom_ids.is_empty() {
            target_parts.push(format!("atoms: {}", w.atom_ids.join(", ")));
        }
        if !w.bond_ids.is_empty() {
            target_parts.push(format!("bonds: {}", w.bond_ids.join(", ")));
        }
        let target_suffix = if target_parts.is_empty() {
            String::new()
        } else {
            format!(" [{}]", target_parts.join("; "))
        };
        let fix_suffix = w
            .fix_hint
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|hint| format!(" (quick-fix: {hint})"))
            .unwrap_or_default();
        lines.push(format!(
            "- [{sev}] {cat}/{}: {} — {}{target_suffix}{fix_suffix}",
            w.code, w.title, w.message
        ));
    }
    if warnings.len() > MAX_SHOWN {
        lines.push(format!(
            "... (+{} additional diagnostic(s))",
            warnings.len() - MAX_SHOWN
        ));
    }
    lines.join("\n")
}

fn scene_centroid(scene: &SceneGraph) -> (f64, f64) {
    if scene.atoms.is_empty() {
        return (0.0, 0.0);
    }
    let mut sx = 0.0;
    let mut sy = 0.0;
    for a in &scene.atoms {
        sx += a.position.x;
        sy += a.position.y;
    }
    let n = scene.atoms.len() as f64;
    (sx / n, sy / n)
}

fn rdkit_sanitization_warning(err_msg: &str, x_pt: f64, y_pt: f64) -> StructureWarning {
    StructureWarning {
        id: "rdkit:sanitization".to_owned(),
        code: "RDKIT_SANITIZATION_ERROR".to_owned(),
        severity: WarningSeverity::Error,
        category: WarningCategory::Sanitization,
        title: "RDKit structure sanitization failed".to_owned(),
        message: err_msg.trim().to_owned(),
        atom_ids: Vec::new(),
        bond_ids: Vec::new(),
        x_pt,
        y_pt,
        can_auto_fix: false,
        fix_hint: None,
    }
}

fn flatten_collapsed_superatoms(g: &SceneGraph) -> SceneGraph {
    let collapsed: BTreeMap<AtomId, &SuperatomGroup> = g
        .superatoms
        .iter()
        .filter(|s| s.collapsed)
        .map(|s| (s.attachment_atom, s))
        .collect();
    if collapsed.is_empty() {
        return g.clone();
    }
    let mut out = SceneGraph::new(&g.style_id);
    let mut next = g.atoms.iter().map(|a| a.id.0).max().unwrap_or(0) + 1;
    let mut remap: BTreeMap<AtomId, AtomId> = BTreeMap::new();
    let mut internal_bonds: Vec<(AtomId, AtomId, BondOrder)> = Vec::new();

    for a in &g.atoms {
        if let Some(sup) = collapsed.get(&a.id) {
            let mut local: BTreeMap<AtomId, AtomId> = BTreeMap::new();
            for ia in &sup.internal_subgraph.atoms {
                let mut na = ia.clone();
                na.id = AtomId(next);
                next += 1;
                na.position.x += a.position.x;
                na.position.y += a.position.y;
                local.insert(ia.id, na.id);
                out.atoms.push(na);
            }
            for ib in &sup.internal_subgraph.bonds {
                if let (Some(&u), Some(&v)) = (local.get(&ib.begin), local.get(&ib.end)) {
                    internal_bonds.push((u, v, ib.order));
                }
            }
            if let Some(&att) = local.get(&sup.internal_subgraph.internal_attachment_atom) {
                remap.insert(a.id, att);
            }
        } else {
            out.atoms.push(a.clone());
        }
    }
    let mut bid = 1u64;
    for b in &g.bonds {
        let mut nb = b.clone();
        nb.id = BondId(bid);
        bid += 1;
        nb.begin = remap.get(&b.begin).copied().unwrap_or(b.begin);
        nb.end = remap.get(&b.end).copied().unwrap_or(b.end);
        out.bonds.push(nb);
    }
    for (u, v, o) in internal_bonds {
        out.bonds.push(SceneBond::new(BondId(bid), u, v, o));
        bid += 1;
    }
    out
}

fn scene_to_v3000_molblock(scene: &SceneGraph) -> String {
    use std::fmt::Write as _;
    let g = flatten_collapsed_superatoms(scene);
    let index: BTreeMap<AtomId, usize> = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id, i + 1))
        .collect();
    let mut s = String::new();
    s.push_str("\n  BondSmith\n\n");
    s.push_str("  0  0  0     0  0            999 V3000\n");
    s.push_str("M  V30 BEGIN CTAB\n");
    let _ = writeln!(s, "M  V30 COUNTS {} {} 0 0 0", g.atoms.len(), g.bonds.len());
    s.push_str("M  V30 BEGIN ATOM\n");
    for (i, a) in g.atoms.iter().enumerate() {
        let (sym, iso) = match a.element.as_str() {
            "D" => ("H", Some(2u16)),
            "T" => ("H", Some(3u16)),
            other => (other, a.isotope),
        };
        let _ = write!(
            s,
            "M  V30 {} {} {:.4} {:.4} 0 0",
            i + 1,
            sym,
            a.position.x / 14.4,
            a.position.y / 14.4
        );
        if a.formal_charge != 0 {
            let _ = write!(s, " CHG={}", a.formal_charge);
        }
        if a.radical_electrons > 0 {
            let rad = if a.radical_electrons == 1 { 2 } else { 3 };
            let _ = write!(s, " RAD={rad}");
        }
        if let Some(m) = iso {
            let _ = write!(s, " MASS={m}");
        }
        s.push('\n');
    }
    s.push_str("M  V30 END ATOM\n");
    s.push_str("M  V30 BEGIN BOND\n");
    for (i, b) in g.bonds.iter().enumerate() {
        let ty = match b.order {
            BondOrder::Single | BondOrder::Quadruple => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Aromatic => 4,
        };
        let (Some(u), Some(v)) = (index.get(&b.begin), index.get(&b.end)) else {
            continue;
        };
        let _ = write!(s, "M  V30 {} {ty} {u} {v}", i + 1);
        match b.stereo {
            BondStereo::SolidWedge if ty == 1 => s.push_str(" CFG=1"),
            BondStereo::HashedWedge if ty == 1 => s.push_str(" CFG=3"),
            BondStereo::Wavy if ty == 1 => s.push_str(" CFG=2"),
            _ => {}
        }
        s.push('\n');
    }
    s.push_str("M  V30 END BOND\n");
    s.push_str("M  V30 END CTAB\n");
    s.push_str("M  END\n");
    s
}

fn exec_validate_structure(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let smiles_opt = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty());

    let scene_json_opt: Option<SceneGraph> = match args.get("scene_json") {
        None | Some(Value::Null) => None,
        Some(Value::String(raw)) => {
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                None
            } else {
                let parsed: SceneGraph = serde_json::from_str(trimmed).map_err(|e| {
                    AiError::InvalidArgs {
                        tool: "validate_structure".to_owned(),
                        message: format!("invalid `scene_json`: {e}"),
                    }
                })?;
                Some(parsed)
            }
        }
        Some(obj) if obj.is_object() => {
            let parsed: SceneGraph = serde_json::from_value(obj.clone()).map_err(|e| {
                AiError::InvalidArgs {
                    tool: "validate_structure".to_owned(),
                    message: format!("invalid `scene_json` object: {e}"),
                }
            })?;
            Some(parsed)
        }
        Some(_) => {
            return Err(AiError::InvalidArgs {
                tool: "validate_structure".to_owned(),
                message: "`scene_json` must be a serialized SceneGraph JSON string".to_owned(),
            });
        }
    };

    let (warnings, atom_count, bond_count) = if let Some(smiles) = smiles_opt {
        let rd = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
        match rd.from_smiles(smiles) {
            Ok(mol) => {
                let style = ctx.resolve_style(None)?;
                let mut next_atom_id = 1u64;
                let mut next_bond_id = 1u64;
                let (atoms, bonds, _) =
                    molecule_to_fragment(&mol, &style, &mut next_atom_id, &mut next_bond_id, None);
                let mut scene = SceneGraph::new(&style.id);
                scene.atoms = atoms;
                scene.bonds = bonds;
                let lint = chem_model::lint::lint_scene(&scene);
                (lint.warnings, scene.atoms.len(), scene.bonds.len())
            }
            Err(err) => (
                vec![rdkit_sanitization_warning(&err.to_string(), 0.0, 0.0)],
                0,
                0,
            ),
        }
    } else if let Some(scene) = scene_json_opt {
        let mut warnings = chem_model::lint::lint_scene(&scene).warnings;
        if !scene.atoms.is_empty()
            && let Ok(rd) = chem_rdkit_bridge::bridge()
        {
            let molblock = scene_to_v3000_molblock(&scene);
            if let Err(err) = rd.properties_from_molblock(&molblock) {
                let (cx, cy) = scene_centroid(&scene);
                if !warnings
                    .iter()
                    .any(|w| w.id == "rdkit:sanitization" || w.code == "RDKIT_SANITIZATION_ERROR")
                {
                    warnings.push(rdkit_sanitization_warning(&err.to_string(), cx, cy));
                }
            }
        }
        (warnings, scene.atoms.len(), scene.bonds.len())
    } else {
        // Validate live open canvas: hydrate fresh scene + live desktop warnings when connected.
        let mut live_scene: Option<SceneGraph> = None;
        if let Some(bridge) = resolve_live_bridge_info(ctx) {
            if let Some(sc) = fetch_live_scene(&bridge) {
                ctx.live_atom_topology = Some(format_atom_topology_table(&sc));
                ctx.active_scene = Some(sc.clone());
                live_scene = Some(sc);
            }
            if let Some(st) = fetch_live_study(&bridge) {
                ctx.live_warnings = parse_live_study_warnings(&st);
            }
        }
        let scene = if let Some(sc) = live_scene {
            sc
        } else if let Some(ref active) = ctx.active_scene {
            active.clone()
        } else if let Some(ref raw) = ctx.live_scene_json
            && let Ok(parsed) = serde_json::from_str::<SceneGraph>(raw)
        {
            ctx.live_atom_topology = Some(format_atom_topology_table(&parsed));
            ctx.active_scene = Some(parsed.clone());
            parsed
        } else {
            return Err(AiError::InvalidArgs {
                tool: "validate_structure".to_owned(),
                message: "no active SceneGraph on canvas; supply `smiles`, `scene_json`, or connect to a live BondSmith canvas".to_owned(),
            });
        };

        let mut warnings = chem_model::lint::lint_scene(&scene).warnings;
        for lw in &ctx.live_warnings {
            if !warnings.iter().any(|w| w.id == lw.id) {
                warnings.push(lw.clone());
            }
        }
        let has_sanitization_warning = warnings
            .iter()
            .any(|w| w.category == WarningCategory::Sanitization || w.code == "RDKIT_SANITIZATION_ERROR");
        if !has_sanitization_warning
            && !scene.atoms.is_empty()
            && let Ok(rd) = chem_rdkit_bridge::bridge()
        {
            let molblock = scene_to_v3000_molblock(&scene);
            if let Err(err) = rd.properties_from_molblock(&molblock) {
                let (cx, cy) = scene_centroid(&scene);
                warnings.push(rdkit_sanitization_warning(&err.to_string(), cx, cy));
            }
        }
        (warnings, scene.atoms.len(), scene.bonds.len())
    };

    let report = LintReport::from_warnings(warnings);
    let valid = report.error_count == 0;
    let summary = if report.warnings.is_empty() {
        format!(
            "Structure valid ({atom_count} atom(s), {bond_count} bond(s)): 0 errors, 0 warnings, 0 info."
        )
    } else {
        let status = if valid {
            "Structure valid with advisories"
        } else {
            "Structure invalid"
        };
        let headline: Vec<&str> = report
            .warnings
            .iter()
            .take(3)
            .map(|w| w.title.as_str())
            .collect();
        format!(
            "{status} ({atom_count} atom(s), {bond_count} bond(s)): {} error(s), {} warning(s), {} info — {}",
            report.error_count,
            report.warning_count,
            report.info_count,
            headline.join("; ")
        )
    };

    let result = json!({
        "valid": valid,
        "error_count": report.error_count,
        "warning_count": report.warning_count,
        "info_count": report.info_count,
        "warnings": report.warnings,
        "atom_count": atom_count,
        "bond_count": bond_count,
        "summary": summary,
    });
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}

fn load_study_path(path: &Path) -> Result<Study, AiError> {
    let is_zip = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("chemz"));
    if is_zip {
        load_chemz(path).map_err(|e| AiError::Scene(format!("load_chemz failed: {e}")))
    } else {
        load_chem_dir(path).map_err(|e| AiError::Scene(format!("load_chem_dir failed: {e}")))
    }
}

fn ensure_path_within_dir(target: &Path, allowed_dir: &Path) -> Result<(), AiError> {
    let canon_allowed = std::fs::canonicalize(allowed_dir).map_err(|e| AiError::InvalidArgs {
        tool: "export_publication_figure".to_owned(),
        message: format!(
            "allowed export directory `{}` is not accessible: {e}",
            allowed_dir.display()
        ),
    })?;

    // Resolve the deepest existing ancestor of `target` so symlinks and `..` cannot escape.
    let abs_target = if target.is_absolute() {
        target.to_path_buf()
    } else {
        std::env::current_dir()?.join(target)
    };

    // `symlink_metadata` (not `exists`) so a dangling symlink counts as existing: canonicalizing
    // it then fails (or resolves outside) instead of letting `overwrite: true` write through it.
    let mut existing = abs_target.as_path();
    let mut tail: Vec<std::ffi::OsString> = Vec::new();
    while existing.symlink_metadata().is_err() {
        let Some(name) = existing.file_name() else {
            break;
        };
        tail.push(name.to_os_string());
        let Some(parent) = existing.parent() else {
            break;
        };
        existing = parent;
    }

    let mut resolved = std::fs::canonicalize(existing).map_err(|e| AiError::InvalidArgs {
        tool: "export_publication_figure".to_owned(),
        message: format!("cannot resolve export path `{}`: {e}", target.display()),
    })?;
    for part in tail.into_iter().rev() {
        let p = Path::new(&part);
        if p.components().any(|c| matches!(c, Component::ParentDir)) {
            return Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: format!(
                    "export path `{}` escapes allowed directory `{}`",
                    target.display(),
                    allowed_dir.display()
                ),
            });
        }
        resolved.push(part);
    }

    if !resolved.starts_with(&canon_allowed) {
        return Err(AiError::InvalidArgs {
            tool: "export_publication_figure".to_owned(),
            message: format!(
                "export path `{}` is outside allowed directory `{}`",
                target.display(),
                allowed_dir.display()
            ),
        });
    }
    Ok(())
}

fn parse_flexible_peaks(val: Option<&Value>) -> Result<Vec<NmrPeak>, AiError> {
    let items = match val {
        None | Some(Value::Null) => return Ok(Vec::new()),
        Some(Value::Array(arr)) => arr,
        Some(other) => {
            return Err(AiError::InvalidArgs {
                tool: "nmr_peaks".to_owned(),
                message: format!("`peaks` must be an array, got {other}"),
            });
        }
    };
    let mut out = Vec::with_capacity(items.len());
    for item in items {
        if let Some(ppm) = item.as_f64().filter(|v| v.is_finite()) {
            out.push(NmrPeak {
                ppm,
                rel_intensity: 1.0,
                polarity: "positive".to_owned(),
                multiplicity: None,
                integral: None,
                j_hz: None,
                ppm_range: None,
            });
        } else if item.is_object() {
            let ppm = item
                .get("ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "nmr_peaks".to_owned(),
                    message: "peak object missing finite numeric `ppm`".to_owned(),
                })?;
            let rel_intensity = item
                .get("rel_intensity")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .unwrap_or(1.0);
            let polarity = item
                .get("polarity")
                .and_then(Value::as_str)
                .unwrap_or("positive")
                .to_owned();
            let multiplicity = item
                .get("multiplicity")
                .and_then(Value::as_str)
                .map(ToOwned::to_owned);
            let integral = item
                .get("integral")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite());
            let j_hz = item.get("j_hz").and_then(Value::as_array).map(|arr| {
                arr.iter()
                    .filter_map(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .collect::<Vec<f64>>()
            });
            let ppm_range = item
                .get("ppm_range")
                .and_then(Value::as_array)
                .and_then(|arr| {
                    if arr.len() == 2 {
                        let a = arr[0].as_f64().filter(|v| v.is_finite())?;
                        let b = arr[1].as_f64().filter(|v| v.is_finite())?;
                        Some([a, b])
                    } else {
                        None
                    }
                });
            out.push(NmrPeak {
                ppm,
                rel_intensity,
                polarity,
                multiplicity,
                integral,
                j_hz,
                ppm_range,
            });
        } else {
            return Err(AiError::InvalidArgs {
                tool: "nmr_peaks".to_owned(),
                message: format!(
                    "invalid peak entry {item}: expected finite number (ppm) or peak object"
                ),
            });
        }
    }
    Ok(out)
}

fn refresh_context_after_scene_mutation(ctx: &mut ToolContext, scene: &SceneGraph) {
    ctx.active_scene = Some(scene.clone());
    if ctx.live_scene_json.is_some()
        && let Ok(serialized) = serde_json::to_string(scene)
    {
        ctx.live_scene_json = Some(serialized);
    }
    ctx.live_atom_topology = Some(format_atom_topology_table(scene));
    // Recompute deterministic warnings immediately and clear any stale pre-repair RDKit errors
    // so a follow-up `validate_structure` call in the same turn reflects the repaired structure.
    ctx.live_warnings = chem_model::lint::lint_scene(scene).warnings;
}

fn round4(v: f64) -> f64 {
    (v * 10_000.0).round() / 10_000.0
}
