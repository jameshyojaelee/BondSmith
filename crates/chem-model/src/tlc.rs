//! Thin-layer chromatography (TLC) plate data model, `Rf` validation, stain presets, and
//! clean standalone XML-escaped SVG renderer.

use std::fmt::Write as _;

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Default TLC plate width in typographic points (`pt`).
pub const DEFAULT_TLC_WIDTH_PT: f64 = 140.0;

/// Default TLC plate height in typographic points (`pt`).
pub const DEFAULT_TLC_HEIGHT_PT: f64 = 180.0;

/// Minimum visual spot radius in typographic points (`pt`).
pub const MIN_SPOT_RADIUS_PT: f64 = 1.0;

/// Maximum visual spot radius in typographic points (`pt`).
pub const MAX_SPOT_RADIUS_PT: f64 = 24.0;

/// Maximum number of sample lanes permitted on a single [`TlcPlate`].
pub const MAX_TLC_LANES: usize = 32;

/// Maximum number of chromatographic spots permitted in a single [`TlcLane`].
pub const MAX_SPOTS_PER_LANE: usize = 32;

/// Alias for [`TlcStainPreset`] for ergonomic external API usage.
pub type TlcStain = TlcStainPreset;

/// Color palette and label metadata associated with a [`TlcStainPreset`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct TlcStainPalette {
    pub display_name: &'static str,
    pub background_hex: &'static str,
    pub default_spot_hex: &'static str,
    pub border_hex: &'static str,
}

/// Errors returned by [`TlcPlate::validate`].
#[derive(Debug, Clone, PartialEq, Error, Serialize, Deserialize)]
pub enum TlcValidationError {
    #[error("TLC plate dimensions ({width_pt}, {height_pt}) must be finite and positive")]
    InvalidDimensions { width_pt: f64, height_pt: f64 },
    #[error("TLC plate has {count} lanes, exceeding maximum {max}")]
    TooManyLanes { count: usize, max: usize },
    #[error("lane {lane_index} has {count} spots, exceeding maximum {max}")]
    TooManySpots {
        lane_index: usize,
        count: usize,
        max: usize,
    },
    #[error("lane {lane_index} spot {spot_index} has out-of-range Rf {rf} (must be in [0.0, 1.0])")]
    RfOutOfBounds {
        lane_index: usize,
        spot_index: usize,
        rf: f64,
    },
    #[error("lane {lane_index} spot {spot_index} has invalid radius {radius_pt} pt (must be finite and > 0)")]
    InvalidRadius {
        lane_index: usize,
        spot_index: usize,
        radius_pt: f64,
    },
}

/// Visual morphology of a developed TLC spot.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TlcSpotShape {
    /// Well-resolved circular/elliptical spot.
    #[default]
    Round,
    /// Vertically elongated streak (overloaded or slowly equilibrating analyte).
    Streak,
    /// Comet-like tailing spot tapering toward the baseline (e.g., polar amine/acid on silica).
    Tailing,
}

/// Standard laboratory TLC visualization method / staining dip preset.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TlcStainPreset {
    /// Short-wave UV (254 nm) fluorescence quenching on F254 silica.
    #[default]
    Uv254,
    /// Potassium permanganate dip (`KMnO4`).
    Kmno4,
    /// Ninhydrin dip for primary/secondary amines and amino acids.
    Ninhydrin,
    /// Phosphomolybdic acid (`PMA`) universal stain.
    Pma,
    /// *p*-Anisaldehyde / sulfuric acid stain.
    Anisaldehyde,
    /// Iodine chamber (`I2`) vapor staining.
    Iodine,
}

impl TlcStainPreset {
    /// All built-in laboratory stain presets in canonical order.
    pub const ALL: &'static [Self] = &[
        Self::Uv254,
        Self::Kmno4,
        Self::Ninhydrin,
        Self::Pma,
        Self::Anisaldehyde,
        Self::Iodine,
    ];

    /// Human-readable stain label for plate annotations.
    #[must_use]
    pub const fn display_name(self) -> &'static str {
        match self {
            Self::Uv254 => "UV 254 nm",
            Self::Kmno4 => "KMnO4",
            Self::Ninhydrin => "Ninhydrin",
            Self::Pma => "PMA",
            Self::Anisaldehyde => "p-Anisaldehyde",
            Self::Iodine => "I2",
        }
    }

    /// Background silica fill hex color characteristic of the stain.
    #[must_use]
    pub const fn plate_background_hex(self) -> &'static str {
        match self {
            Self::Uv254 => "#d9f2d0",
            Self::Kmno4 => "#e8c5dc",
            Self::Ninhydrin => "#f6f0e4",
            Self::Pma => "#e9edc9",
            Self::Anisaldehyde => "#f5ebe0",
            Self::Iodine => "#f7f3e3",
        }
    }

    /// Characteristic spot color hex for this stain when no valid custom color is supplied.
    #[must_use]
    pub const fn default_spot_color_hex(self) -> &'static str {
        match self {
            Self::Uv254 => "#2d2438",
            Self::Kmno4 => "#d99b26",
            Self::Ninhydrin => "#7b2cbf",
            Self::Pma => "#1d3557",
            Self::Anisaldehyde => "#9b2226",
            Self::Iodine => "#8c5a2b",
        }
    }

    /// Full color palette and label descriptor for this stain preset.
    #[must_use]
    pub const fn palette(self) -> TlcStainPalette {
        TlcStainPalette {
            display_name: self.display_name(),
            background_hex: self.plate_background_hex(),
            default_spot_hex: self.default_spot_color_hex(),
            border_hex: "#334155",
        }
    }
}

/// Clamps a retention factor (`Rf`) safely into `[0.0, 1.0]`, mapping `NaN` and `-0.0` to `+0.0`.
#[must_use]
pub fn clamp_rf(rf: f64) -> f64 {
    if rf.is_nan() {
        0.0
    } else {
        let clamped = rf.clamp(0.0, 1.0);
        if clamped == 0.0 { 0.0 } else { clamped }
    }
}

/// A single chromatographic spot within a [`TlcLane`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TlcSpot {
    /// Retention factor (`Rf`) in `[0.0, 1.0]`.
    pub rf: f64,
    /// Visual spot radius in typographic points (`pt`).
    pub radius_pt: f64,
    #[serde(default)]
    pub shape: TlcSpotShape,
    /// Hex fill color (e.g., `"#2d2438"`).
    pub color_hex: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
}

impl TlcSpot {
    /// Creates a [`TlcSpot`] with `rf` clamped to `[0.0, 1.0]` and `radius_pt` clamped to
    /// `[MIN_SPOT_RADIUS_PT, MAX_SPOT_RADIUS_PT]`.
    #[must_use]
    pub fn new(
        rf: f64,
        radius_pt: f64,
        shape: TlcSpotShape,
        color_hex: impl Into<String>,
        label: Option<String>,
    ) -> Self {
        Self {
            rf: clamp_rf(rf),
            radius_pt: clamp_radius(radius_pt),
            shape,
            color_hex: color_hex.into(),
            label,
        }
    }

    /// Returns a copy with `rf` clamped to `[0.0, 1.0]` and `radius_pt` clamped to safe bounds.
    #[must_use]
    pub fn normalized(&self) -> Self {
        Self {
            rf: clamp_rf(self.rf),
            radius_pt: clamp_radius(self.radius_pt),
            shape: self.shape,
            color_hex: self.color_hex.clone(),
            label: self.label.clone(),
        }
    }
}

/// One vertical sample lane on a [`TlcPlate`] (e.g., `"SM"`, `"Co"`, `"Rxn"`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TlcLane {
    pub label: String,
    #[serde(default)]
    pub spots: Vec<TlcSpot>,
}

impl TlcLane {
    #[must_use]
    pub fn new(label: impl Into<String>, spots: Vec<TlcSpot>) -> Self {
        Self {
            label: label.into(),
            spots,
        }
    }
}

const fn default_plate_width_pt() -> f64 {
    DEFAULT_TLC_WIDTH_PT
}

const fn default_plate_height_pt() -> f64 {
    DEFAULT_TLC_HEIGHT_PT
}

const fn default_true() -> bool {
    true
}

/// Complete thin-layer chromatography plate specification.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TlcPlate {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub title: Option<String>,
    /// Mobile phase / eluent description (e.g., `"30% EtOAc / Hexanes"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub eluent: Option<String>,
    #[serde(default)]
    pub stain: TlcStainPreset,
    #[serde(default = "default_plate_width_pt")]
    pub width_pt: f64,
    #[serde(default = "default_plate_height_pt")]
    pub height_pt: f64,
    #[serde(default = "default_true")]
    pub show_rf_values: bool,
    #[serde(default)]
    pub lanes: Vec<TlcLane>,
}

impl Default for TlcPlate {
    fn default() -> Self {
        Self {
            title: None,
            eluent: None,
            stain: TlcStainPreset::Uv254,
            width_pt: DEFAULT_TLC_WIDTH_PT,
            height_pt: DEFAULT_TLC_HEIGHT_PT,
            show_rf_values: true,
            lanes: Vec::new(),
        }
    }
}

impl TlcPlate {
    /// Creates a new TLC plate with the chosen stain preset and lanes.
    #[must_use]
    pub fn new(stain: TlcStainPreset, lanes: Vec<TlcLane>) -> Self {
        Self {
            stain,
            lanes,
            ..Self::default()
        }
    }

    /// Strictly validates plate dimensions, lane/spot caps, and every spot's `rf` (`[0.0, 1.0]`)
    /// and `radius_pt`.
    ///
    /// # Errors
    /// Returns [`TlcValidationError`] if dimensions are non-positive/non-finite, lane or spot
    /// counts exceed [`MAX_TLC_LANES`] / [`MAX_SPOTS_PER_LANE`], any `rf` is outside `[0.0, 1.0]`,
    /// or any spot radius is non-positive/non-finite.
    pub fn validate(&self) -> Result<(), TlcValidationError> {
        if !self.width_pt.is_finite()
            || !self.height_pt.is_finite()
            || self.width_pt <= 0.0
            || self.height_pt <= 0.0
        {
            return Err(TlcValidationError::InvalidDimensions {
                width_pt: self.width_pt,
                height_pt: self.height_pt,
            });
        }

        if self.lanes.len() > MAX_TLC_LANES {
            return Err(TlcValidationError::TooManyLanes {
                count: self.lanes.len(),
                max: MAX_TLC_LANES,
            });
        }

        for (lane_index, lane) in self.lanes.iter().enumerate() {
            if lane.spots.len() > MAX_SPOTS_PER_LANE {
                return Err(TlcValidationError::TooManySpots {
                    lane_index,
                    count: lane.spots.len(),
                    max: MAX_SPOTS_PER_LANE,
                });
            }
            for (spot_index, spot) in lane.spots.iter().enumerate() {
                if !spot.rf.is_finite() || !(0.0..=1.0).contains(&spot.rf) {
                    return Err(TlcValidationError::RfOutOfBounds {
                        lane_index,
                        spot_index,
                        rf: spot.rf,
                    });
                }
                if !spot.radius_pt.is_finite() || spot.radius_pt <= 0.0 {
                    return Err(TlcValidationError::InvalidRadius {
                        lane_index,
                        spot_index,
                        radius_pt: spot.radius_pt,
                    });
                }
            }
        }
        Ok(())
    }

    /// Clamps dimensions/radii/spot `rf` values into safe bounds and truncates lanes/spots to
    /// [`MAX_TLC_LANES`] and [`MAX_SPOTS_PER_LANE`] in-place so the resulting plate always passes
    /// [`TlcPlate::validate`].
    pub fn normalize(&mut self) {
        self.width_pt = clamp_dimension(self.width_pt, DEFAULT_TLC_WIDTH_PT);
        self.height_pt = clamp_dimension(self.height_pt, DEFAULT_TLC_HEIGHT_PT);
        self.lanes.truncate(MAX_TLC_LANES);
        for lane in &mut self.lanes {
            lane.spots.truncate(MAX_SPOTS_PER_LANE);
            for spot in &mut lane.spots {
                spot.rf = clamp_rf(spot.rf);
                spot.radius_pt = clamp_radius(spot.radius_pt);
            }
        }
    }

    /// Returns a normalized clone of this plate with all `rf` values clamped to `[0.0, 1.0]`.
    #[must_use]
    pub fn normalized(&self) -> Self {
        let mut copy = self.clone();
        copy.normalize();
        copy
    }
}

/// Renders a [`TlcPlate`] into a self-contained, XML-escaped standalone SVG document.
///
/// Spot `rf` values are automatically clamped into `[0.0, 1.0]`, invalid color hex strings fall
/// back to the active [`TlcStainPreset`]'s default color, and all text fields are XML-escaped.
#[must_use]
pub fn render_tlc_svg(plate: &TlcPlate) -> String {
    let norm = plate.normalized();

    let pad_left = 28.0_f64;
    let pad_right = 24.0_f64;
    let has_title = norm
        .title
        .as_deref()
        .is_some_and(|s| !s.trim().is_empty());
    let has_footer = norm
        .eluent
        .as_deref()
        .is_some_and(|s| !s.trim().is_empty());
    let pad_top = if has_title { 26.0 } else { 14.0 };
    let pad_bottom = if has_footer { 42.0 } else { 28.0 };

    let min_width_for_lanes = (norm.lanes.len() as f64 * 34.0).max(80.0);
    let plate_w = norm.width_pt.max(min_width_for_lanes);
    let plate_h = norm.height_pt;

    let svg_w = pad_left + plate_w + pad_right;
    let svg_h = pad_top + plate_h + pad_bottom;

    let plate_x = pad_left;
    let plate_y = pad_top;

    let y_front = plate_y + plate_h * 0.12;
    let y_origin = plate_y + plate_h * 0.86;
    let dev_span = (y_origin - y_front).max(1.0);

    let bg_hex = norm.stain.plate_background_hex();
    let default_spot_hex = norm.stain.default_spot_color_hex();

    let mut svg = String::with_capacity(2048);
    let _ = writeln!(
        svg,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {svg_w:.2} {svg_h:.2}\" width=\"{svg_w:.2}\" height=\"{svg_h:.2}\" role=\"img\" aria-label=\"TLC Plate\">"
    );
    svg.push_str(
        "  <style>\n    text { font-family: 'Arimo', 'Liberation Sans', sans-serif; fill: #1e293b; }\n  </style>\n",
    );

    // Optional plate title.
    if let Some(ref title) = norm.title
        && !title.trim().is_empty()
    {
        let escaped = escape_xml(title.trim());
        let cx = plate_x + plate_w * 0.5;
        let _ = writeln!(
            svg,
            "  <text x=\"{cx:.2}\" y=\"16.00\" text-anchor=\"middle\" font-size=\"10.5\" font-weight=\"700\">{escaped}</text>"
        );
    }

    // Silica plate background & border.
    let _ = writeln!(
        svg,
        "  <rect class=\"tlc-plate\" x=\"{plate_x:.2}\" y=\"{plate_y:.2}\" width=\"{plate_w:.2}\" height=\"{plate_h:.2}\" rx=\"3\" fill=\"{bg_hex}\" stroke=\"#334155\" stroke-width=\"1.0\" />"
    );

    // Solvent front (Rf = 1.0) and origin baseline (Rf = 0.0).
    let x_end = plate_x + plate_w;
    let _ = writeln!(
        svg,
        "  <line class=\"tlc-solvent-front\" x1=\"{plate_x:.2}\" y1=\"{y_front:.2}\" x2=\"{x_end:.2}\" y2=\"{y_front:.2}\" stroke=\"#475569\" stroke-width=\"0.75\" stroke-dasharray=\"3,2\" />"
    );
    let _ = writeln!(
        svg,
        "  <line class=\"tlc-baseline\" x1=\"{plate_x:.2}\" y1=\"{y_origin:.2}\" x2=\"{x_end:.2}\" y2=\"{y_origin:.2}\" stroke=\"#475569\" stroke-width=\"0.75\" />"
    );

    // Left-hand Rf reference ticks (1.0, 0.5, 0.0).
    for (rf_tick, label) in [(1.0, "1.0"), (0.5, "0.5"), (0.0, "0.0")] {
        let ty = y_origin - rf_tick * dev_span;
        let tick_x1 = plate_x - 3.5;
        let text_x = plate_x - 5.5;
        let _ = writeln!(
            svg,
            "  <line x1=\"{tick_x1:.2}\" y1=\"{ty:.2}\" x2=\"{plate_x:.2}\" y2=\"{ty:.2}\" stroke=\"#64748b\" stroke-width=\"0.65\" />"
        );
        let _ = writeln!(
            svg,
            "  <text x=\"{text_x:.2}\" y=\"{:.2}\" text-anchor=\"end\" font-size=\"6.5\" fill=\"#475569\">{label}</text>",
            ty + 2.2
        );
    }
    let _ = writeln!(
        svg,
        "  <text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"start\" font-size=\"6.5\" fill=\"#475569\">SF</text>",
        x_end + 3.5,
        y_front + 2.2
    );

    // Render lanes and spots.
    let lane_count = norm.lanes.len();
    if lane_count > 0 {
        let step = plate_w / (lane_count as f64 + 1.0);
        for (i, lane) in norm.lanes.iter().enumerate() {
            let lx = plate_x + step * (i as f64 + 1.0);
            // Small origin tick mark on the baseline.
            let _ = writeln!(
                svg,
                "  <line x1=\"{lx:.2}\" y1=\"{:.2}\" x2=\"{lx:.2}\" y2=\"{:.2}\" stroke=\"#334155\" stroke-width=\"0.75\" />",
                y_origin - 2.0,
                y_origin + 2.0
            );

            for spot in &lane.spots {
                let rf = clamp_rf(spot.rf);
                let r = clamp_radius(spot.radius_pt);
                let cy = y_origin - rf * dev_span;
                let fill = sanitize_svg_color(&spot.color_hex, default_spot_hex);

                match spot.shape {
                    TlcSpotShape::Round => {
                        let rx = r * 1.15;
                        let _ = writeln!(
                            svg,
                            "  <ellipse class=\"tlc-spot\" cx=\"{lx:.2}\" cy=\"{cy:.2}\" rx=\"{rx:.2}\" ry=\"{r:.2}\" fill=\"{fill}\" fill-opacity=\"0.88\" />"
                        );
                    }
                    TlcSpotShape::Streak => {
                        let rx = r * 0.72;
                        let half_h = (r * 2.4).min(dev_span * 0.45);
                        let top = (cy - half_h * 0.4).max(y_front);
                        let bottom = (cy + half_h * 1.1).min(y_origin);
                        let ry = ((bottom - top) * 0.5).max(r);
                        let mid_y = (top + bottom) * 0.5;
                        let _ = writeln!(
                            svg,
                            "  <ellipse class=\"tlc-spot\" cx=\"{lx:.2}\" cy=\"{mid_y:.2}\" rx=\"{rx:.2}\" ry=\"{ry:.2}\" fill=\"{fill}\" fill-opacity=\"0.78\" />"
                        );
                    }
                    TlcSpotShape::Tailing => {
                        let rx = r * 1.1;
                        let tail_y = (cy + r * 3.6).min(y_origin);
                        let top_y = (cy - r).max(y_front);
                        let _ = writeln!(
                            svg,
                            "  <path class=\"tlc-spot\" d=\"M {:.2} {top_y:.2} C {:.2} {top_y:.2} {:.2} {:.2} {:.2} {cy:.2} C {:.2} {:.2} {:.2} {tail_y:.2} {lx:.2} {tail_y:.2} C {:.2} {tail_y:.2} {:.2} {:.2} {:.2} {cy:.2} C {:.2} {:.2} {:.2} {top_y:.2} {lx:.2} {top_y:.2} Z\" fill=\"{fill}\" fill-opacity=\"0.82\" />",
                            lx,
                            lx + rx * 0.65,
                            lx + rx,
                            cy - r * 0.55,
                            lx + rx,
                            lx + rx * 0.85,
                            cy + r * 1.25,
                            lx + rx * 0.25,
                            lx - rx * 0.25,
                            lx - rx * 0.85,
                            cy + r * 1.25,
                            lx - rx,
                            lx - rx,
                            cy - r * 0.55,
                            lx - rx * 0.65,
                        );
                    }
                }

                // Spot annotation (custom label and/or numeric Rf).
                let annotation = match (&spot.label, norm.show_rf_values) {
                    (Some(lbl), true) if !lbl.trim().is_empty() => {
                        Some(format!("{} ({rf:.2})", lbl.trim()))
                    }
                    (Some(lbl), false) if !lbl.trim().is_empty() => Some(lbl.trim().to_owned()),
                    (_, true) => Some(format!("{rf:.2}")),
                    _ => None,
                };
                if let Some(text) = annotation {
                    let escaped = escape_xml(&text);
                    let _ = writeln!(
                        svg,
                        "  <text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"start\" font-size=\"6.5\" fill=\"#0f172a\">{escaped}</text>",
                        lx + r * 1.35 + 2.0,
                        cy + 2.2
                    );
                }
            }

            // Lane label below plate.
            let escaped_lane = escape_xml(lane.label.trim());
            if !escaped_lane.is_empty() {
                let _ = writeln!(
                    svg,
                    "  <text x=\"{lx:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-size=\"8.0\" font-weight=\"600\">{escaped_lane}</text>",
                    plate_y + plate_h + 12.5
                );
            }
        }
    }

    // Footer: eluent & stain badge.
    let stain_text = escape_xml(norm.stain.display_name());
    if let Some(ref eluent) = norm.eluent
        && !eluent.trim().is_empty()
    {
        let escaped_eluent = escape_xml(eluent.trim());
        let cx = plate_x + plate_w * 0.5;
        let _ = writeln!(
            svg,
            "  <text class=\"tlc-eluent\" x=\"{cx:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-size=\"7.5\" fill=\"#475569\">{escaped_eluent} · {stain_text}</text>",
            plate_y + plate_h + 28.0
        );
    } else {
        let cx = plate_x + plate_w * 0.5;
        let _ = writeln!(
            svg,
            "  <text class=\"tlc-stain\" x=\"{cx:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-size=\"7.0\" fill=\"#475569\">{stain_text}</text>",
            plate_y + plate_h + 23.0
        );
    }

    svg.push_str("</svg>\n");
    svg
}

fn clamp_radius(radius_pt: f64) -> f64 {
    if !radius_pt.is_finite() {
        4.0
    } else {
        radius_pt.clamp(MIN_SPOT_RADIUS_PT, MAX_SPOT_RADIUS_PT)
    }
}

fn clamp_dimension(val: f64, default: f64) -> f64 {
    if !val.is_finite() || val <= 0.0 {
        default
    } else {
        val.clamp(40.0, 2_000.0)
    }
}

fn sanitize_svg_color<'a>(candidate: &'a str, fallback: &'a str) -> &'a str {
    let trimmed = candidate.trim();
    let Some(hex) = trimmed.strip_prefix('#') else {
        return fallback;
    };
    if matches!(hex.len(), 3 | 6 | 8) && hex.bytes().all(|b| b.is_ascii_hexdigit()) {
        trimmed
    } else {
        fallback
    }
}

fn escape_xml(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for ch in input.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c if matches!(
                c as u32,
                0x00..=0x08 | 0x0B | 0x0C | 0x0E..=0x1F | 0xFFFE | 0xFFFF
            ) => {}
            other => out.push(other),
        }
    }
    out
}
