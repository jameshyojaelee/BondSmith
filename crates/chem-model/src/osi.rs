//! Canonical OSI provenance sidecar contract (`osi.molecule/1`) shared across
//! BondSmith Desktop, `bondsmith-mcp`, and `tauri-plugin-bondsmith` (iOS/Hub).
//!
//! Because `osi-core::svg_firewall::sanitize_svg` and FigSmith's SVG firewall strip
//! `<metadata><bondsmith:scene>` for security, every BondSmith -> FigSmith handoff pairs
//! the sanitized `osi.panel.svg/1` vector payload with an `osi.molecule/1` JSON sidecar
//! bound to the exact SVG bytes via `raw_svg_sha256`.

use serde::{Deserialize, Serialize};

use crate::scene::SceneGraph;

/// Canonical schema identifier for BondSmith's chemical provenance sidecar.
pub const OSI_MOLECULE_SCHEMA_VERSION: &str = "osi.molecule/1";

/// Canonical OSI v2 panel contract for editable vector SVGs handed off to FigSmith.
pub const OSI_PANEL_SVG_CONTRACT: &str = "osi.panel.svg/1";

/// Compact stoichiometry provenance attached to an `osi.molecule/1` sidecar when a
/// reaction scheme has computed stoichiometry metadata.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OsiStoichiometrySummary {
    pub scale_mmol: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub limiting_reagent: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub yield_pct: Option<f64>,
    pub component_count: usize,
}

/// Canonical `osi.molecule/1` provenance sidecar emitted alongside exported SVGs/PDFs.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OsiMoleculeV1 {
    /// Always `"osi.molecule/1"`.
    pub schema_version: String,
    /// Lowercase hex SHA-256 of the exact rendered SVG/PDF bytes this sidecar accompanies.
    pub raw_svg_sha256: String,
    /// BondSmith crate/app version that emitted the figure.
    pub app_version: String,
    /// Colorblind-safe palette identifier (e.g. `"okabe-ito"`).
    pub palette: String,
    /// Physical scale metadata (`fixed_bond_length_pt` from the active journal style).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bond_length_pt: Option<f64>,
    /// Active journal style identifier (e.g. `"acs_journal_14_4pt"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub style_id: Option<String>,
    /// Active compound identifier inside the study.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub compound_id: Option<String>,
    /// Human-readable display label (e.g. `"4a"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    /// Canonical or live SMILES string, if available.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smiles: Option<String>,
    /// Standard InChIKey, if available.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inchi_key: Option<String>,
    /// Hill-system molecular formula, if available.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    /// Average molecular weight (g/mol), if available and finite.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub molecular_weight: Option<f64>,
    /// Monoisotopic exact mass (Da), if available and finite.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub exact_mass: Option<f64>,
    /// Optional reaction stoichiometry summary.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stoichiometry_summary: Option<OsiStoichiometrySummary>,
    /// Optional journal-formatted 1D/2D NMR experimental text.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nmr_experimental_text: Option<String>,
    /// Lowercase hex SHA-256 digests of raw spectroscopic/input files backing this figure.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub raw_input_sha256s: Vec<String>,
    /// Full lossless [`SceneGraph`] for round-trip re-editing in BondSmith.
    pub scene: SceneGraph,
}

impl OsiMoleculeV1 {
    /// Constructs a canonical `osi.molecule/1` sidecar with required provenance fields.
    #[must_use]
    pub fn new(raw_svg_sha256: String, app_version: impl Into<String>, scene: SceneGraph) -> Self {
        let style_id = (!scene.style_id.trim().is_empty()).then(|| scene.style_id.clone());
        Self {
            schema_version: OSI_MOLECULE_SCHEMA_VERSION.to_owned(),
            raw_svg_sha256,
            app_version: app_version.into(),
            palette: "okabe-ito".to_owned(),
            bond_length_pt: None,
            style_id,
            compound_id: None,
            label: None,
            smiles: None,
            inchi_key: None,
            formula: None,
            molecular_weight: None,
            exact_mass: None,
            stoichiometry_summary: None,
            nmr_experimental_text: None,
            raw_input_sha256s: Vec::new(),
            scene,
        }
    }
}
