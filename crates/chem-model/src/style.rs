//! Canonical journal and presentation style-sheet loader (`styles/*.toml`).

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Errors returned while loading or validating style sheets.
#[derive(Debug, Error)]
pub enum StyleError {
    #[error("I/O error reading style sheet `{path}`: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("TOML parse error in style sheet `{path}`: {source}")]
    Parse {
        path: String,
        #[source]
        source: toml::de::Error,
    },
    #[error("style sheet `{id}` failed validation: {reason}")]
    Validation { id: String, reason: String },
}

/// Canonical font weight for style typography.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FontWeight {
    Regular,
    Medium,
    SemiBold,
    Bold,
}

/// Core chemical drawing geometry constants in typographic points (pt) and degrees.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StyleGeometry {
    pub fixed_bond_length_pt: f64,
    pub plain_line_width_pt: f64,
    pub bold_wedge_width_pt: f64,
    pub hash_spacing_pt: f64,
    pub margin_width_pt: f64,
    pub double_bond_spacing_pct: f64,
    pub chain_angle_deg: f64,
}

/// Font and sizing definitions for atom labels, captions, and math glyphs.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StyleTypography {
    pub atom_font_family: String,
    pub atom_font_size_pt: f64,
    pub atom_font_weight: FontWeight,
    pub caption_font_family: String,
    pub caption_font_size_pt: f64,
    pub caption_font_weight: FontWeight,
    pub math_font_family: String,
}

/// Column or presentation canvas dimensions.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StylePage {
    #[serde(default)]
    pub single_column_width_cm: Option<f64>,
    #[serde(default)]
    pub double_column_width_cm: Option<f64>,
    #[serde(default)]
    pub canvas_width_px: Option<u32>,
    #[serde(default)]
    pub canvas_height_px: Option<u32>,
}

/// Optional standard/alternate geometry & font size variant (e.g., Wiley Standard vs Compact).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StyleVariant {
    pub fixed_bond_length_pt: f64,
    pub plain_line_width_pt: f64,
    pub bold_wedge_width_pt: f64,
    pub hash_spacing_pt: f64,
    pub margin_width_pt: f64,
    pub double_bond_spacing_pct: f64,
    pub chain_angle_deg: f64,
    pub atom_font_size_pt: f64,
    pub caption_font_size_pt: f64,
}

/// A canonical BondSmith publication or slide style sheet.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct JournalStyle {
    pub schema_version: u32,
    pub id: String,
    pub name: String,
    pub publisher: String,
    pub guideline_url: String,
    pub geometry: StyleGeometry,
    pub typography: StyleTypography,
    pub page: StylePage,
    #[serde(default)]
    pub standard_variant: Option<StyleVariant>,
}

const ALLOWED_FONT_FAMILIES: &[&str] = &[
    "Arimo",
    "Liberation Sans",
    "STIX Two Text",
    "STIX Two Math",
    "Inter",
    "JetBrains Mono",
];

impl JournalStyle {
    /// Parses and validates a style sheet from TOML text.
    pub fn from_toml_str(source_name: &str, input: &str) -> Result<Self, StyleError> {
        let style: Self = toml::from_str(input).map_err(|source| StyleError::Parse {
            path: source_name.to_owned(),
            source,
        })?;
        style.validate()?;
        Ok(style)
    }

    /// Loads and validates a style sheet from disk.
    pub fn load_from_path(path: &Path) -> Result<Self, StyleError> {
        let content = fs::read_to_string(path).map_err(|source| StyleError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        Self::from_toml_str(&path.display().to_string(), &content)
    }

    /// Validates physical constants, page dimensions, and permissive font allowlist.
    pub fn validate(&self) -> Result<(), StyleError> {
        let err = |reason: &str| StyleError::Validation {
            id: self.id.clone(),
            reason: reason.to_owned(),
        };

        if self.schema_version != 1 {
            return Err(err("unsupported schema_version (expected 1)"));
        }
        if self.id.trim().is_empty() || self.name.trim().is_empty() {
            return Err(err("id and name must be non-empty"));
        }

        let g = &self.geometry;
        if g.fixed_bond_length_pt <= 0.0
            || g.plain_line_width_pt <= 0.0
            || g.bold_wedge_width_pt <= g.plain_line_width_pt
            || g.hash_spacing_pt <= 0.0
            || g.margin_width_pt <= 0.0
        {
            return Err(err("geometry dimensions must be positive and bold_wedge_width_pt > plain_line_width_pt"));
        }
        if !(5.0..=50.0).contains(&g.double_bond_spacing_pct) {
            return Err(err("double_bond_spacing_pct must be within 5..=50"));
        }
        if !(60.0..=180.0).contains(&g.chain_angle_deg) {
            return Err(err("chain_angle_deg must be within 60..=180"));
        }

        let t = &self.typography;
        if t.atom_font_size_pt <= 0.0 || t.caption_font_size_pt <= 0.0 {
            return Err(err("font sizes must be positive"));
        }
        for family in [&t.atom_font_family, &t.caption_font_family, &t.math_font_family] {
            if !ALLOWED_FONT_FAMILIES.contains(&family.as_str()) {
                return Err(StyleError::Validation {
                    id: self.id.clone(),
                    reason: format!("font family `{family}` is not in the permissive font allowlist"),
                });
            }
        }

        let has_cols = self.page.single_column_width_cm.is_some()
            && self.page.double_column_width_cm.is_some();
        let has_canvas =
            self.page.canvas_width_px.is_some() && self.page.canvas_height_px.is_some();
        if !has_cols && !has_canvas {
            return Err(err("page must define either column widths (cm) or canvas dimensions (px)"));
        }

        if let Some(v) = &self.standard_variant
            && (v.fixed_bond_length_pt <= 0.0
                || v.plain_line_width_pt <= 0.0
                || v.bold_wedge_width_pt <= v.plain_line_width_pt
                || v.hash_spacing_pt <= 0.0
                || v.margin_width_pt <= 0.0
                || v.atom_font_size_pt <= 0.0
                || v.caption_font_size_pt <= 0.0)
        {
            return Err(err("standard_variant dimensions must be positive"));
        }

        Ok(())
    }
}

/// Loads all `.toml` style sheets from a directory, keyed deterministically by style `id`.
pub fn load_styles_dir(dir: &Path) -> Result<BTreeMap<String, JournalStyle>, StyleError> {
    let entries = fs::read_dir(dir).map_err(|source| StyleError::Io {
        path: dir.to_path_buf(),
        source,
    })?;

    let mut styles = BTreeMap::new();
    for entry in entries {
        let entry = entry.map_err(|source| StyleError::Io {
            path: dir.to_path_buf(),
            source,
        })?;
        let path = entry.path();
        if path.extension().and_then(|e| e.to_str()) != Some("toml") {
            continue;
        }
        let style = JournalStyle::load_from_path(&path)?;
        if styles.contains_key(&style.id) {
            return Err(StyleError::Validation {
                id: style.id,
                reason: format!("duplicate style id in `{}`", path.display()),
            });
        }
        styles.insert(style.id.clone(), style);
    }

    Ok(styles)
}
