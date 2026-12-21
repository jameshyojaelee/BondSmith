//! Shared Chemistry & NMR Tool Engine used identically by in-app BYO AI providers and
//! the `bondsmith-mcp` stdio server.

use std::collections::BTreeMap;
use std::fs::OpenOptions;
use std::io::Write as _;
use std::path::{Component, Path, PathBuf};
use std::sync::{Arc, Mutex};

use chem_layout::{FontRegistry, LayoutOptions, compile_scene};
use chem_model::{
    DEFAULT_STYLE_ID, JournalStyle, SceneGraph, Study, load_chem_dir, load_chemz, load_styles_dir,
};
use chem_render::{SvgOptions, render_pdf_1_4, render_png_600dpi, render_svg};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::config::{LiveBridgeDiscovery, LiveBridgeInfo};
use crate::error::AiError;
use crate::nmr_assist::{
    ExperimentalDraftRequest, NmrPeak, check_nmr_structure_consistency_with_temp,
    draft_experimental_section, process_bruker_1d,
};
use crate::scheme_builder::{
    ReactionSchemeSpec, StyleAnnotateSpec, add_molecule_to_scene, build_reaction_scheme,
    style_and_annotate_scene,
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

    /// Returns the canonical JSON-Schema registry of all 9 BondSmith chemistry & NMR tools.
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
                description: "Read and process a Bruker 1D experiment folder (fid + acqus) using pure-Rust spectra-io and nmr-dsp (digital filter correction, FFT, auto-phase, arPLS baseline, Fulmer solvent referencing) and return metadata, diagnostics, SNR, and picked top peaks (including DEPT-135 sign/polarity).".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "required": ["bruker_path"],
                    "properties": {
                        "bruker_path": { "type": "string", "description": "Filesystem path to Bruker 1D experiment folder containing fid and acqus" },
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
                description: "Draft a copy-ready publication Experimental Section NMR + calculated HRMS paragraph in ACS, RSC, or Nature house style from SMILES, compound name, and NMR peak metadata.".to_owned(),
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
                        "peaks": {
                            "type": "array",
                            "description": "Peak list (objects with {ppm, multiplicity, integral, j_hz}; bare numeric ppm values also accepted)",
                            "items": {
                                "type": "object",
                                "required": ["ppm"],
                                "properties": {
                                    "ppm": { "type": "number" },
                                    "multiplicity": { "type": "string" },
                                    "integral": { "type": "number" },
                                    "j_hz": { "type": "array", "items": { "type": "number" } }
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
                description: "Inspect a .chemz archive, .chem package directory, or the active study session, listing compounds, formulas, InChIKeys, and attached NMR spectra.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "path": { "type": "string", "description": "Optional path to .chemz archive or .chem directory" }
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
            "process_bruker_1d_nmr" => exec_process_bruker(args),
            "check_nmr_structure_consistency" => exec_check_consistency(args),
            "draft_experimental_section" => exec_draft_experimental(args),
            "inspect_study" => exec_inspect_study(args, ctx),
            other => Err(AiError::UnknownTool(other.to_owned())),
        }
    }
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

    let mut scene = ctx
        .active_scene
        .clone()
        .unwrap_or_else(|| SceneGraph::new(&style.id));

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
    ctx.active_scene = Some(scene.clone());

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
    ctx.active_scene = Some(scene.clone());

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
    let mut scene = ctx
        .active_scene
        .clone()
        .unwrap_or_else(|| SceneGraph::new(DEFAULT_STYLE_ID));
    let changes = style_and_annotate_scene(&mut scene, &spec)?;
    ctx.active_scene = Some(scene.clone());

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
    let exporter = ctx.exporter.as_ref().ok_or_else(|| {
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

fn exec_process_bruker(args: Value) -> Result<ToolExecutionOutput, AiError> {
    let path_str = args
        .get("bruker_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "process_bruker_1d_nmr".to_owned(),
            message: "`bruker_path` is required".to_owned(),
        })?;
    let max_peaks = args
        .get("max_peaks")
        .and_then(Value::as_u64)
        .unwrap_or(40) as usize;
    let summary_dto = process_bruker_1d(Path::new(path_str), max_peaks)?;
    let summary = format!(
        "Processed {} {} ({:.1} MHz, {}): {} peaks picked, SNR {:.1}, PH0 {:.1}°",
        summary_dto.nucleus,
        summary_dto.pulse_program,
        summary_dto.spectrometer_mhz,
        summary_dto.solvent,
        summary_dto.peaks.len(),
        summary_dto.snr,
        summary_dto.ph0_deg
    );
    Ok(ToolExecutionOutput {
        result: serde_json::to_value(&summary_dto)?,
        mutated_scene: None,
        summary,
    })
}

fn exec_check_consistency(args: Value) -> Result<ToolExecutionOutput, AiError> {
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

    let (peaks, inferred_nuc, inferred_solvent, temp_k) = if let Some(bpath) = args
        .get("bruker_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let proc = process_bruker_1d(Path::new(bpath), 50)?;
        (
            proc.peaks,
            Some(proc.nucleus),
            Some(proc.solvent),
            proc.temperature_k,
        )
    } else {
        let pks = parse_flexible_peaks(args.get("peaks"))?;
        (pks, None, None, None)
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

    let report =
        check_nmr_structure_consistency_with_temp(&mol, &peaks, &nucleus, solvent.as_deref(), temp_k)?;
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

fn exec_draft_experimental(args: Value) -> Result<ToolExecutionOutput, AiError> {
    // Allow flexible `peaks` (bare ppm floats or full NmrPeak objects)
    let mut normalized = args.clone();
    if let Some(obj) = normalized.as_object_mut()
        && let Some(pks_val) = obj.get("peaks").cloned()
    {
        let parsed = parse_flexible_peaks(Some(&pks_val))?;
        obj.insert("peaks".to_owned(), serde_json::to_value(parsed)?);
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

    if let Some(ref active_summary) = ctx.active_study_summary {
        return Ok(ToolExecutionOutput {
            result: active_summary.clone(),
            mutated_scene: None,
            summary: "Returned active study summary".to_owned(),
        });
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
    Ok(ToolExecutionOutput {
        result: json!({
            "source": "active_session",
            "active_scene": scene_summary,
        }),
        mutated_scene: None,
        summary: "Inspected active session".to_owned(),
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
            out.push(NmrPeak {
                ppm,
                rel_intensity,
                polarity,
                multiplicity,
                integral,
                j_hz,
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

fn round4(v: f64) -> f64 {
    (v * 10_000.0).round() / 10_000.0
}
