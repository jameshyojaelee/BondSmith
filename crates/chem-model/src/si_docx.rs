//! Pure-Rust Microsoft Word **`.docx` (OOXML)** Supporting Information Experimental compiler.
//!
//! Produces a standards-compliant Office Open XML (ECMA-376) `.docx` package in memory using
//! `zip::ZipWriter` with `[Content_Types].xml`, `_rels/.rels`, `word/_rels/document.xml.rels`,
//! `word/document.xml`, and `word/styles.xml`.
//!
//! Formats bold compound headers, italic *J* and *m*/*z*, true OOXML superscripts
//! (`<w:vertAlign w:val="superscript"/>` for `1H`, `13C`, `19F`, `31P`, `[M + H]+`, `cm-1`,
//! optical rotation temperatures), true OOXML subscripts (`<w:vertAlign w:val="subscript"/>`
//! for `CDCl3`, `C13H12O`, `DMSO-d6`, `Rf`, `[α]D`), full physical characterization fields, and
//! an optional booktabs-styled HRMS Summary Table (`<w:tbl>`).
//!
//! All user-supplied text is strictly XML-escaped (`& < > " '`) with illegal XML 1.0 control
//! characters stripped.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::io::{Cursor, Read as _, Write as _};

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use thiserror::Error;
use zip::write::SimpleFileOptions;
use zip::{CompressionMethod, DateTime, ZipArchive, ZipWriter};

use crate::nmredata::{NmreDataExperiment2D, NmreDataNucleus, NmreDataRecord};

const fn default_true() -> bool {
    true
}

fn default_d_line() -> String {
    "D".to_owned()
}

/// Target journal house style for Supporting Information `.docx` generation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ExperimentalDocxJournal {
    /// Journal of the American Chemical Society / ACS publication style.
    #[default]
    JacsAcs,
    /// Organic Letters compact ACS style.
    OrgLett,
    /// Angewandte Chemie International Edition / Wiley-VCH style.
    AngewWiley,
    /// Royal Society of Chemistry style (*Chem. Sci.*, *Chem. Commun.*, *OBC*).
    Rsc,
    /// Nature Chemistry / Nature Portfolio style.
    NatureChem,
}

impl ExperimentalDocxJournal {
    /// Human-readable journal profile name.
    #[must_use]
    pub const fn display_name(self) -> &'static str {
        match self {
            Self::JacsAcs => "JACS / ACS",
            Self::OrgLett => "Organic Letters",
            Self::AngewWiley => "Angewandte Chemie / Wiley",
            Self::Rsc => "Royal Society of Chemistry",
            Self::NatureChem => "Nature Chemistry",
        }
    }

    /// Default body font family hint in `word/styles.xml`.
    const fn font_family(self) -> &'static str {
        match self {
            Self::JacsAcs | Self::OrgLett | Self::Rsc => "Times New Roman",
            Self::AngewWiley | Self::NatureChem => "Arial",
        }
    }

    /// Body font size in OOXML half-points (e.g., `22` = 11 pt).
    const fn body_half_pt(self) -> u32 {
        match self {
            Self::JacsAcs | Self::Rsc => 22,
            Self::OrgLett | Self::AngewWiley => 21,
            Self::NatureChem => 20,
        }
    }

    /// Whether characterization field labels (`mp`, `IR`, `1H NMR`, `HRMS`, etc.) are bolded.
    const fn bold_field_labels(self) -> bool {
        matches!(self, Self::AngewWiley | Self::NatureChem)
    }

    /// Whether a space separates proton count and `H` (`2 H` in Angewandte vs `2H` in ACS/RSC).
    const fn space_before_integral_unit(self) -> bool {
        matches!(self, Self::AngewWiley)
    }
}

/// Top-level specification for generating a Supporting Information `.docx` document.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExperimentalDocxSpec {
    /// Document title (e.g., `"Supporting Information — Experimental Section"`).
    pub title: String,
    /// Optional author / manuscript identifier subtitle.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subtitle: Option<String>,
    /// Optional general experimental methods / instrumentation section.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub general_methods: Option<String>,
    /// Journal typography and NMR/HRMS reporting profile.
    #[serde(default)]
    pub journal: ExperimentalDocxJournal,
    /// Ordered compound characterization entries.
    pub compounds: Vec<CompoundExperimentalEntry>,
    /// When `true` and at least one compound has HRMS data, appends an HRMS Summary Table.
    #[serde(default = "default_true")]
    pub include_hrms_summary_table: bool,
}

/// TLC retention factor (`Rf`) characterization datum.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RfSpec {
    /// Retention factor (typically `0.0..=1.0`).
    pub value: f64,
    /// Optional mobile phase / eluent description (e.g., `"20% EtOAc/hexanes"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub eluent: Option<String>,
}

/// Infrared (IR) spectroscopic characterization datum.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct IrSpec {
    /// Sampling technique (e.g., `"neat"`, `"ATR"`, `"KBr"`, `"thin film"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub medium: Option<String>,
    /// Absorption peak wavenumbers in `cm^-1` (e.g., `["2956", "1605", "1487", "1248"]`).
    #[serde(default)]
    pub wavenumbers_cm1: Vec<String>,
}

/// Specific optical rotation (`[alpha]_D^T`) characterization datum.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OpticalRotationSpec {
    /// Measurement temperature in degrees Celsius (e.g., `25.0`).
    pub temperature_c: f64,
    /// Specific rotation value (e.g., `+42.3` or `-18.5`).
    pub value: f64,
    /// Concentration *c* in g / 100 mL (e.g., `1.0`).
    pub concentration: f64,
    /// Solvent (e.g., `"CHCl3"`, `"MeOH"`).
    pub solvent: String,
    /// Wavelength line (defaults to `"D"` for sodium 589 nm).
    #[serde(default = "default_d_line")]
    pub line: String,
}

/// Single 1D NMR peak or multiplet for experimental text compilation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NmrPeakSpec {
    /// Center chemical shift in ppm.
    pub shift_ppm: f64,
    /// Optional `(high_ppm, low_ppm)` range for multiplets (e.g., `7.56–7.53`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shift_range_ppm: Option<(f64, f64)>,
    /// Multiplicity string (`"s"`, `"d"`, `"dd"`, `"t"`, `"q"`, `"m"`, `"br s"`, etc.).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub multiplicity: Option<String>,
    /// Scalar coupling constants in Hz (sorted descending when rendered).
    #[serde(default)]
    pub j_hz: Vec<f64>,
    /// Integral / nucleus count (e.g., `2.0` -> `2H`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub integral: Option<f64>,
    /// Optional atom assignment label (e.g., `"H-4"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub assignment: Option<String>,
}

/// 1D NMR spectrum section (`1H`, `13C`, `19F`, or `31P`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Nmr1DSpec {
    /// Spectrometer frequency in MHz (e.g., `500.0`, `126.0`, `471.0`, `202.0`).
    pub frequency_mhz: f64,
    /// Deuterated solvent (e.g., `"CDCl3"`, `"DMSO-d6"`, `"CD3OD"`).
    pub solvent: String,
    /// Emit proton-decoupled header notation (`13C{1H}`, `19F{1H}`, `31P{1H}`) when `true`.
    #[serde(default)]
    pub proton_decoupled: bool,
    /// Structured peaks / multiplets.
    #[serde(default)]
    pub peaks: Vec<NmrPeakSpec>,
    /// Optional pre-formatted peak text used when `peaks` is empty (still formatted with
    /// chemistry-aware italic *J* and chemical subscripts/superscripts).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub raw_text: Option<String>,
}

/// High-resolution mass spectrometry (HRMS) characterization datum.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HrmsSpec {
    /// Ionization / mass analyzer method (e.g., `"ESI-TOF"`, `"ESI+"`, `"APCI"`).
    pub method: String,
    /// Molecular ion formula (e.g., `"C13H13O"` or `"C13H12ONa"`).
    pub formula: String,
    /// Ion adduct notation (e.g., `"[M + H]+"`, `"[M + Na]+"`, `"[M - H]-"`).
    pub adduct: String,
    /// Theoretical exact *m*/*z*.
    pub calculated_mz: f64,
    /// Experimental observed *m*/*z*.
    pub found_mz: f64,
}

impl HrmsSpec {
    /// Relative mass error in parts per million: `(found - calculated) / calculated * 1e6`.
    #[must_use]
    pub fn error_ppm(&self) -> f64 {
        if self.calculated_mz == 0.0 || !self.calculated_mz.is_finite() || !self.found_mz.is_finite()
        {
            return 0.0;
        }
        ((self.found_mz - self.calculated_mz) / self.calculated_mz) * 1.0e6
    }
}

/// Complete experimental & characterization entry for one compound.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CompoundExperimentalEntry {
    /// Short compound identifier (e.g., `"4a"`, `"1"`, `"S2"`).
    pub label: String,
    /// Full compound name (e.g., `"4-Methoxy-1,1'-biphenyl"`).
    pub name: String,
    /// Optional molecular formula (e.g., `"C13H12O"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    /// Optional physical appearance and isolated yield (e.g., `"white solid, 165 mg, 90%"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub appearance_and_yield: Option<String>,
    /// Optional synthetic procedure narrative.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub procedure: Option<String>,
    /// Melting point (e.g., `"88–90 °C"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub melting_point: Option<String>,
    /// TLC retention factor.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rf: Option<RfSpec>,
    /// Infrared (IR) spectrum bands.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ir: Option<IrSpec>,
    /// Specific optical rotation `[alpha]D`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub optical_rotation: Option<OpticalRotationSpec>,
    /// 1H NMR spectrum.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nmr_1h: Option<Nmr1DSpec>,
    /// 13C NMR spectrum.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nmr_13c: Option<Nmr1DSpec>,
    /// 19F NMR spectrum.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nmr_19f: Option<Nmr1DSpec>,
    /// 31P NMR spectrum.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nmr_31p: Option<Nmr1DSpec>,
    /// 2D NMR summary (COSY, HSQC, HMBC, NOESY key correlations).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nmr_2d_summary: Option<String>,
    /// High-resolution mass spectrometry data.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hrms: Option<HrmsSpec>,
}

impl CompoundExperimentalEntry {
    /// Creates an empty characterization entry with compound `label` and `name`.
    #[must_use]
    pub fn new(label: impl Into<String>, name: impl Into<String>) -> Self {
        Self {
            label: label.into(),
            name: name.into(),
            formula: None,
            appearance_and_yield: None,
            procedure: None,
            melting_point: None,
            rf: None,
            ir: None,
            optical_rotation: None,
            nmr_1h: None,
            nmr_13c: None,
            nmr_19f: None,
            nmr_31p: None,
            nmr_2d_summary: None,
            hrms: None,
        }
    }

    /// Populates NMR fields (`1H`, `13C`, `19F`, `31P`, and `2D summary`) from an
    /// [`NmreDataRecord`].
    #[must_use]
    pub fn from_nmredata(record: &NmreDataRecord, label: impl Into<String>) -> Self {
        let mut entry = Self::new(
            label,
            if record.title.trim().is_empty() {
                "Unnamed Compound".to_owned()
            } else {
                record.title.clone()
            },
        );
        entry.formula = record.formula.clone();
        let solvent = record
            .solvent
            .clone()
            .unwrap_or_else(|| "CDCl3".to_owned());

        let convert_1d = |nuc: NmreDataNucleus, default_mhz: f64, decoupled: bool| {
            record.spectra_1d.get(&nuc).map(|spec| Nmr1DSpec {
                frequency_mhz: spec.larmor_mhz.unwrap_or(default_mhz),
                solvent: solvent.clone(),
                proton_decoupled: decoupled,
                peaks: spec
                    .peaks
                    .iter()
                    .map(|p| NmrPeakSpec {
                        shift_ppm: p.shift_ppm,
                        shift_range_ppm: p.shift_range_ppm,
                        multiplicity: p.multiplicity.clone(),
                        j_hz: p.couplings_hz.iter().map(|c| c.j_hz).collect(),
                        integral: p.integral,
                        assignment: p.label.clone(),
                    })
                    .collect(),
                raw_text: None,
            })
        };

        entry.nmr_1h = convert_1d(NmreDataNucleus::H1, 500.0, false);
        entry.nmr_13c = convert_1d(NmreDataNucleus::C13, 126.0, true);
        entry.nmr_19f = convert_1d(NmreDataNucleus::F19, 471.0, false);
        entry.nmr_31p = convert_1d(NmreDataNucleus::P31, 202.0, true);

        if !record.spectra_2d.is_empty() {
            let mut parts = Vec::new();
            for (exp, spec) in &record.spectra_2d {
                let name = match exp {
                    NmreDataExperiment2D::Cosy => "COSY",
                    NmreDataExperiment2D::Hsqc => "HSQC",
                    NmreDataExperiment2D::Hmbc => "HMBC",
                    NmreDataExperiment2D::Noesy => "NOESY",
                };
                let corrs: Vec<String> = spec
                    .correlations
                    .iter()
                    .map(|c| match (&c.label_f2, &c.label_f1) {
                        (Some(l2), Some(l1)) => format!(
                            "{l2} ({:.2} ppm) / {l1} ({:.1} ppm)",
                            c.shift_f2_ppm, c.shift_f1_ppm
                        ),
                        _ => format!("{:.2}/{:.1} ppm", c.shift_f2_ppm, c.shift_f1_ppm),
                    })
                    .collect();
                if !corrs.is_empty() {
                    parts.push(format!("{name} ({solvent}): {}", corrs.join(", ")));
                }
            }
            if !parts.is_empty() {
                entry.nmr_2d_summary = Some(parts.join("; "));
            }
        }

        entry
    }
}

// =================================================================================================
// Embedded Media, Manifest & Track-Changes-Safe In-Place Patcher Types
// =================================================================================================

/// Image format for figures embedded under `word/media/` inside an OOXML `.docx` archive.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DocxMediaFormat {
    /// High-resolution raster PNG (`image/png`).
    Png,
    /// Vector SVG figure (`image/svg+xml`).
    Svg,
}

impl DocxMediaFormat {
    /// Lowercase file extension without a leading dot.
    #[must_use]
    pub const fn extension(self) -> &'static str {
        match self {
            Self::Png => "png",
            Self::Svg => "svg",
        }
    }

    /// MIME content type registered in `[Content_Types].xml`.
    #[must_use]
    pub const fn content_type(self) -> &'static str {
        match self {
            Self::Png => "image/png",
            Self::Svg => "image/svg+xml",
        }
    }
}

/// Embedded compound figure stored in `word/media/` and anchored via
/// `<wp:docPr descr="bs:<cmpd_id>:<kind>"/>`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DocxEmbeddedFigure {
    /// Symbolic or manuscript compound identifier matching `bs_exp_<cmpd_id>`.
    pub compound_id: String,
    /// Semantic figure slot (e.g., `"structure"`, `"nmr_1h"`, `"nmr_13c"`, `"nmr_2d"`).
    pub kind: String,
    /// Media payload format (`Png` or `Svg`).
    pub format: DocxMediaFormat,
    /// Raw PNG or UTF-8 SVG bytes written to `word/media/`.
    pub data: Vec<u8>,
    /// Display width on the Word page in typographic points (`1 pt = 12,700 EMU`).
    pub width_pt: f64,
    /// Display height on the Word page in typographic points (`1 pt = 12,700 EMU`).
    pub height_pt: f64,
}

impl DocxEmbeddedFigure {
    /// Creates a new embedded `.docx` figure specification.
    #[must_use]
    pub fn new(
        compound_id: impl Into<String>,
        kind: impl Into<String>,
        format: DocxMediaFormat,
        data: Vec<u8>,
        width_pt: f64,
        height_pt: f64,
    ) -> Self {
        Self {
            compound_id: compound_id.into(),
            kind: kind.into(),
            format,
            data,
            width_pt,
            height_pt,
        }
    }

    /// Anchor tag placed on `<wp:docPr descr="..."/>`: `"bs:<cmpd_id>:<kind>"`.
    #[must_use]
    pub fn anchor_descr(&self) -> String {
        format!(
            "bs:{}:{}",
            normalize_docx_anchor_token(&self.compound_id),
            normalize_docx_anchor_token(&self.kind)
        )
    }
}

/// Extended options for generating a `.docx` with explicit symbolic compound IDs and embedded
/// `word/media/` figures.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ExperimentalDocxOptions {
    /// Optional explicit compound IDs parallel to `ExperimentalDocxSpec::compounds` (e.g.
    /// `["cmpd_001", "cmpd_002"]`). Entries without an explicit ID derive their ID from `label`.
    #[serde(default)]
    pub compound_ids: Vec<String>,
    /// Embedded PNG/SVG figures anchored with `<wp:docPr descr="bs:<cmpd_id>:<kind>"/>`.
    #[serde(default)]
    pub figures: Vec<DocxEmbeddedFigure>,
}

/// Per-compound update instruction for [`patch_docx_in_place`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DocxCompoundPatch {
    /// Symbolic or label-derived compound ID matching `bs_exp_<compound_id>` and
    /// `bs:<compound_id>:<kind>`.
    pub compound_id: String,
    /// Updated experimental block (when `None`, only `figures` are updated).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub entry: Option<CompoundExperimentalEntry>,
    /// Optional house style override; defaults to the journal recorded in
    /// `customXml/bondsmith_manifest.xml` (or `JacsAcs`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub journal: Option<ExperimentalDocxJournal>,
    /// Updated or newly added `word/media/` figures for this compound.
    #[serde(default)]
    pub figures: Vec<DocxEmbeddedFigure>,
}

impl DocxCompoundPatch {
    /// Creates an experimental-block + media patch for `compound_id`.
    #[must_use]
    pub fn new(compound_id: impl Into<String>, entry: CompoundExperimentalEntry) -> Self {
        Self {
            compound_id: compound_id.into(),
            entry: Some(entry),
            journal: None,
            figures: Vec::new(),
        }
    }
}

/// How [`patch_docx_in_place`] applied a compound update.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DocxBlockPatchOutcome {
    /// Block SHA-256 matched `customXml/bondsmith_manifest.xml` with zero human edits; replaced cleanly.
    CleanReplaced,
    /// Block was edited by a human/PI (or contained revisions/comments); native OOXML `<w:del>` /
    /// `<w:ins>` Track Changes (`w:author="BondSmith"`) were emitted without overwriting prose.
    TrackChangesDiffEmitted,
    /// Compound bookmark did not exist in `word/document.xml` and was appended before `<w:sectPr>`.
    InsertedNew,
    /// Only `word/media/` figures were patched for this compound (`entry` was `None`).
    FiguresOnly,
}

/// Result returned by [`patch_docx_in_place`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DocxPatchResult {
    /// Updated `.docx` OOXML ZIP archive bytes.
    pub docx_bytes: Vec<u8>,
    /// Per-compound patch outcome keyed by normalized `compound_id`.
    pub outcomes: BTreeMap<String, DocxBlockPatchOutcome>,
    /// ZIP paths of updated or added `word/media/*` entries.
    pub updated_media_paths: Vec<String>,
    /// `true` when `word/comments.xml` (and all inline comment anchors) were preserved intact.
    pub preserved_comments: bool,
    /// Count of pre-existing `<w:ins>` and `<w:del>` revision elements preserved untouched.
    pub preserved_existing_revisions: usize,
}

/// Errors returned by [`patch_docx_in_place`].
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum DocxPatchError {
    /// Archive could not be opened as a valid ZIP container.
    #[error("invalid DOCX ZIP archive: {0}")]
    InvalidZip(String),
    /// Required OOXML part (`word/document.xml`, `[Content_Types].xml`, etc.) is missing or invalid UTF-8.
    #[error("missing or malformed OOXML part `{part}`: {reason}")]
    MalformedPart { part: String, reason: String },
    /// Patch payload failed chemistry/XML validation.
    #[error("invalid compound patch `{compound_id}`: {reason}")]
    InvalidPatch { compound_id: String, reason: String },
}

const OOXML_EMU_PER_PT: f64 = 12_700.0;
const BONDSMITH_MANIFEST_PATH: &str = "customXml/bondsmith_manifest.xml";
const BONDSMITH_TRACK_AUTHOR: &str = "BondSmith";
const BONDSMITH_TRACK_DATE: &str = "2026-01-01T00:00:00Z";
const IMAGE_REL_TYPE: &str =
    "http://schemas.openxmlformats.org/officeDocument/2006/relationships/image";

#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct ManifestMediaRecord {
    kind: String,
    part: String,
    rel_id: String,
    format: String,
    sha256: String,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct ManifestCompoundRecord {
    id: String,
    label: String,
    bookmark: String,
    xml_sha256: String,
    text_sha256: String,
    media: Vec<ManifestMediaRecord>,
}

#[derive(Clone, Debug)]
struct BondsmithDocxManifest {
    journal: ExperimentalDocxJournal,
    compounds: BTreeMap<String, ManifestCompoundRecord>,
}

impl Default for BondsmithDocxManifest {
    fn default() -> Self {
        Self {
            journal: ExperimentalDocxJournal::JacsAcs,
            compounds: BTreeMap::new(),
        }
    }
}

#[derive(Clone, Debug)]
struct PreparedMediaEntry {
    compound_id: String,
    kind: String,
    rel_id: String,
    filename: String,
    zip_path: String,
    format: DocxMediaFormat,
    data: Vec<u8>,
    sha256: String,
    cx_emu: i64,
    cy_emu: i64,
    doc_pr_id: u32,
}

// =================================================================================================
// Public generator entry points
// =================================================================================================

/// Generates a pure-Rust Microsoft Word `.docx` (OOXML) Supporting Information package in memory.
///
/// Produces deterministic ZIP bytes containing `[Content_Types].xml`, `_rels/.rels`,
/// `word/_rels/document.xml.rels`, `word/document.xml`, `word/styles.xml`, and
/// `customXml/bondsmith_manifest.xml` (with `<w:bookmarkStart w:name="bs_exp_<cmpd_id>"/>`
/// SHA-256 content-digest anchors on every compound block).
pub fn generate_experimental_docx(doc: &ExperimentalDocxSpec) -> Result<Vec<u8>, String> {
    generate_experimental_docx_with_options(doc, &ExperimentalDocxOptions::default())
}

/// Generates a pure-Rust Microsoft Word `.docx` (OOXML) Supporting Information package with
/// explicit symbolic compound IDs and embedded PNG/SVG figures under `word/media/`.
pub fn generate_experimental_docx_with_options(
    doc: &ExperimentalDocxSpec,
    options: &ExperimentalDocxOptions,
) -> Result<Vec<u8>, String> {
    validate_spec(doc)?;
    for (idx, fig) in options.figures.iter().enumerate() {
        validate_embedded_figure(&format!("options.figures[{idx}]"), fig)?;
    }

    let compound_ids = resolve_compound_ids(&doc.compounds, &options.compound_ids);

    // Assign deterministic rIds (`rId2`, `rId3`, ...) and `docPr` IDs (`1`, `2`, ...) to figures.
    let mut prepared_media = Vec::with_capacity(options.figures.len());
    let mut used_filenames = BTreeSet::new();
    for (idx, fig) in options.figures.iter().enumerate() {
        let cid = normalize_docx_anchor_token(&fig.compound_id);
        let kind = normalize_docx_anchor_token(&fig.kind);
        let ext = fig.format.extension();
        let mut filename = format!("bs_{cid}_{kind}.{ext}");
        if !used_filenames.insert(filename.clone()) {
            filename = format!("bs_{cid}_{kind}_{}.{ext}", idx + 1);
            used_filenames.insert(filename.clone());
        }
        let zip_path = format!("word/media/{filename}");
        let rel_id = format!("rId{}", idx + 2);
        let sha256 = sha256_hex_bytes(&fig.data);
        let cx_emu = points_to_emu(fig.width_pt);
        let cy_emu = points_to_emu(fig.height_pt);
        prepared_media.push(PreparedMediaEntry {
            compound_id: cid,
            kind,
            rel_id,
            filename,
            zip_path,
            format: fig.format,
            data: fig.data.clone(),
            sha256,
            cx_emu,
            cy_emu,
            doc_pr_id: (idx + 1) as u32,
        });
    }

    let has_png = prepared_media
        .iter()
        .any(|m| m.format == DocxMediaFormat::Png);
    let has_svg = prepared_media
        .iter()
        .any(|m| m.format == DocxMediaFormat::Svg);
    let content_types_xml = build_content_types_xml_ext(has_png, has_svg, true);
    let root_rels_xml = build_root_rels_xml();
    let doc_rels_xml = build_document_rels_xml_ext(&prepared_media);
    let styles_xml = build_styles_xml(doc.journal);
    let (document_xml, manifest) =
        build_document_xml_and_manifest(doc, &compound_ids, &prepared_media);
    let manifest_xml = serialize_manifest_xml(&manifest);

    let mut cursor = Cursor::new(Vec::new());
    {
        let mut writer = ZipWriter::new(&mut cursor);
        let zip_opts = SimpleFileOptions::default()
            .compression_method(CompressionMethod::Deflated)
            .last_modified_time(DateTime::default())
            .unix_permissions(0o644);

        let xml_entries: [(&str, &str); 6] = [
            ("[Content_Types].xml", &content_types_xml),
            ("_rels/.rels", &root_rels_xml),
            ("word/_rels/document.xml.rels", &doc_rels_xml),
            ("word/document.xml", &document_xml),
            ("word/styles.xml", &styles_xml),
            (BONDSMITH_MANIFEST_PATH, &manifest_xml),
        ];

        for (path, xml) in xml_entries {
            writer
                .start_file(path, zip_opts)
                .map_err(|e| format!("failed to start DOCX ZIP entry `{path}`: {e}"))?;
            writer
                .write_all(xml.as_bytes())
                .map_err(|e| format!("failed to write DOCX ZIP entry `{path}`: {e}"))?;
        }

        for media in &prepared_media {
            writer
                .start_file(&media.zip_path, zip_opts)
                .map_err(|e| format!("failed to start DOCX media `{}`: {e}", media.zip_path))?;
            writer
                .write_all(&media.data)
                .map_err(|e| format!("failed to write DOCX media `{}`: {e}", media.zip_path))?;
        }

        writer
            .finish()
            .map_err(|e| format!("failed to finalize DOCX ZIP archive: {e}"))?;
    }

    Ok(cursor.into_inner())
}

// =================================================================================================
// Validation
// =================================================================================================

fn validate_spec(doc: &ExperimentalDocxSpec) -> Result<(), String> {
    if strip_illegal_xml_chars(&doc.title).trim().is_empty() {
        return Err("ExperimentalDocxSpec.title must not be empty".to_owned());
    }
    for (idx, cmpd) in doc.compounds.iter().enumerate() {
        validate_compound_entry(&format!("compounds[{idx}]"), cmpd)?;
    }
    Ok(())
}

fn validate_compound_entry(prefix: &str, cmpd: &CompoundExperimentalEntry) -> Result<(), String> {
    if strip_illegal_xml_chars(&cmpd.label).trim().is_empty()
        && strip_illegal_xml_chars(&cmpd.name).trim().is_empty()
    {
        return Err(format!("{prefix}: both `label` and `name` are empty"));
    }
    if let Some(ref rf) = cmpd.rf
        && (!rf.value.is_finite() || rf.value < 0.0 || rf.value > 1.0)
    {
        return Err(format!(
            "{prefix}.rf.value ({}) must be finite and within 0.0..=1.0",
            rf.value
        ));
    }
    if let Some(ref opt) = cmpd.optical_rotation {
        if !opt.temperature_c.is_finite() {
            return Err(format!("{prefix}.optical_rotation.temperature_c must be finite"));
        }
        if !opt.value.is_finite() {
            return Err(format!("{prefix}.optical_rotation.value must be finite"));
        }
        if !opt.concentration.is_finite() || opt.concentration <= 0.0 {
            return Err(format!(
                "{prefix}.optical_rotation.concentration must be finite and > 0"
            ));
        }
    }
    for (nuc_name, nmr) in [
        ("nmr_1h", &cmpd.nmr_1h),
        ("nmr_13c", &cmpd.nmr_13c),
        ("nmr_19f", &cmpd.nmr_19f),
        ("nmr_31p", &cmpd.nmr_31p),
    ] {
        if let Some(spec) = nmr {
            validate_nmr_1d(&format!("{prefix}.{nuc_name}"), spec)?;
        }
    }
    if let Some(ref hrms) = cmpd.hrms {
        if !hrms.calculated_mz.is_finite() || hrms.calculated_mz <= 0.0 {
            return Err(format!("{prefix}.hrms.calculated_mz must be finite and > 0"));
        }
        if !hrms.found_mz.is_finite() || hrms.found_mz <= 0.0 {
            return Err(format!("{prefix}.hrms.found_mz must be finite and > 0"));
        }
    }
    Ok(())
}

fn validate_embedded_figure(prefix: &str, fig: &DocxEmbeddedFigure) -> Result<(), String> {
    if strip_illegal_xml_chars(&fig.compound_id).trim().is_empty() {
        return Err(format!("{prefix}.compound_id must not be empty"));
    }
    if strip_illegal_xml_chars(&fig.kind).trim().is_empty() {
        return Err(format!("{prefix}.kind must not be empty"));
    }
    if fig.data.is_empty() {
        return Err(format!("{prefix}.data must not be empty"));
    }
    if !fig.width_pt.is_finite()
        || !fig.height_pt.is_finite()
        || !(8.0..=2_000.0).contains(&fig.width_pt)
        || !(8.0..=2_000.0).contains(&fig.height_pt)
    {
        return Err(format!(
            "{prefix}: width_pt ({}) and height_pt ({}) must be finite and within 8..=2000 pt",
            fig.width_pt, fig.height_pt
        ));
    }
    Ok(())
}

fn validate_nmr_1d(prefix: &str, spec: &Nmr1DSpec) -> Result<(), String> {
    if !spec.frequency_mhz.is_finite() || spec.frequency_mhz <= 0.0 {
        return Err(format!("{prefix}.frequency_mhz must be finite and > 0"));
    }
    for (p_idx, peak) in spec.peaks.iter().enumerate() {
        if !peak.shift_ppm.is_finite() {
            return Err(format!("{prefix}.peaks[{p_idx}].shift_ppm must be finite"));
        }
        if let Some((hi, lo)) = peak.shift_range_ppm
            && (!hi.is_finite() || !lo.is_finite())
        {
            return Err(format!(
                "{prefix}.peaks[{p_idx}].shift_range_ppm must be finite"
            ));
        }
        for (j_idx, &j) in peak.j_hz.iter().enumerate() {
            if !j.is_finite() || j < 0.0 {
                return Err(format!(
                    "{prefix}.peaks[{p_idx}].j_hz[{j_idx}] must be finite and >= 0"
                ));
            }
        }
        if let Some(n) = peak.integral
            && (!n.is_finite() || n < 0.0)
        {
            return Err(format!(
                "{prefix}.peaks[{p_idx}].integral must be finite and >= 0"
            ));
        }
    }
    Ok(())
}

// =================================================================================================
// XML 1.0 Sanitization & Escaping
// =================================================================================================

/// Strips illegal XML 1.0 characters (control codes outside `#x9 | #xA | #xD` plus `U+007F`,
/// `U+FFFE`, `U+FFFF`).
#[must_use]
pub fn strip_illegal_xml_chars(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for ch in input.chars() {
        if is_legal_xml_1_0_char(ch) {
            out.push(ch);
        }
    }
    out
}

/// Returns `true` iff `ch` is permitted in XML 1.0 character data (excluding C0/DEL controls
/// other than tab/LF/CR and non-characters `U+FFFE`/`U+FFFF`).
#[must_use]
const fn is_legal_xml_1_0_char(ch: char) -> bool {
    let code = ch as u32;
    matches!(
        code,
        0x09 | 0x0A | 0x0D | 0x20..=0x7E | 0x80..=0xD7FF | 0xE000..=0xFFFD | 0x10000..=0x10FFFF
    )
}

/// Strictly XML-escapes all special characters (`&`, `<`, `>`, `"`, `'`) and strips illegal
/// XML 1.0 control characters. Line breaks and tabs inside inline run text are normalized to
/// spaces so `<w:t>` elements remain clean.
#[must_use]
pub fn sanitize_xml_text(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for ch in input.chars() {
        if !is_legal_xml_1_0_char(ch) {
            continue;
        }
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            '\t' | '\n' | '\r' => out.push(' '),
            other => out.push(other),
        }
    }
    out
}

// =================================================================================================
// OOXML Package Boilerplate Parts
// =================================================================================================

fn build_content_types_xml_ext(has_png: bool, has_svg: bool, has_manifest: bool) -> String {
    let mut out = String::from(concat!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n",
        "<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\">\n",
        "  <Default Extension=\"rels\" ContentType=\"application/vnd.openxmlformats-package.relationships+xml\"/>\n",
        "  <Default Extension=\"xml\" ContentType=\"application/xml\"/>\n",
    ));
    if has_png {
        out.push_str("  <Default Extension=\"png\" ContentType=\"image/png\"/>\n");
    }
    if has_svg {
        out.push_str("  <Default Extension=\"svg\" ContentType=\"image/svg+xml\"/>\n");
    }
    out.push_str(concat!(
        "  <Override PartName=\"/word/document.xml\" ContentType=\"application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml\"/>\n",
        "  <Override PartName=\"/word/styles.xml\" ContentType=\"application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml\"/>\n",
    ));
    if has_manifest {
        out.push_str(
            "  <Override PartName=\"/customXml/bondsmith_manifest.xml\" ContentType=\"application/xml\"/>\n",
        );
    }
    out.push_str("</Types>\n");
    out
}

fn build_root_rels_xml() -> String {
    concat!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n",
        "<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\">\n",
        "  <Relationship Id=\"rId1\" Type=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument\" Target=\"word/document.xml\"/>\n",
        "</Relationships>\n",
    )
    .to_owned()
}

fn build_document_rels_xml_ext(media: &[PreparedMediaEntry]) -> String {
    let mut out = String::from(concat!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n",
        "<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\">\n",
        "  <Relationship Id=\"rId1\" Type=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles\" Target=\"styles.xml\"/>\n",
    ));
    for m in media {
        let _ = writeln!(
            out,
            "  <Relationship Id=\"{}\" Type=\"{IMAGE_REL_TYPE}\" Target=\"media/{}\"/>",
            sanitize_xml_text(&m.rel_id),
            sanitize_xml_text(&m.filename)
        );
    }
    out.push_str("</Relationships>\n");
    out
}

fn build_styles_xml(journal: ExperimentalDocxJournal) -> String {
    let font = journal.font_family();
    let sz = journal.body_half_pt();
    let heading_sz = sz + 4;
    let title_sz = sz + 10;
    format!(
        concat!(
            "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n",
            "<w:styles xmlns:w=\"http://schemas.openxmlformats.org/wordprocessingml/2006/main\">\n",
            "  <w:docDefaults>\n",
            "    <w:rPrDefault>\n",
            "      <w:rPr>\n",
            "        <w:rFonts w:ascii=\"{font}\" w:hAnsi=\"{font}\" w:cs=\"{font}\"/>\n",
            "        <w:sz w:val=\"{sz}\"/>\n",
            "        <w:szCs w:val=\"{sz}\"/>\n",
            "      </w:rPr>\n",
            "    </w:rPrDefault>\n",
            "    <w:pPrDefault>\n",
            "      <w:pPr>\n",
            "        <w:spacing w:after=\"120\" w:line=\"276\" w:lineRule=\"auto\"/>\n",
            "      </w:pPr>\n",
            "    </w:pPrDefault>\n",
            "  </w:docDefaults>\n",
            "  <w:style w:type=\"paragraph\" w:default=\"1\" w:styleId=\"Normal\">\n",
            "    <w:name w:val=\"Normal\"/>\n",
            "    <w:qFormat/>\n",
            "  </w:style>\n",
            "  <w:style w:type=\"paragraph\" w:styleId=\"DocTitle\">\n",
            "    <w:name w:val=\"Title\"/>\n",
            "    <w:basedOn w:val=\"Normal\"/>\n",
            "    <w:pPr><w:spacing w:before=\"0\" w:after=\"160\"/></w:pPr>\n",
            "    <w:rPr><w:b/><w:sz w:val=\"{title_sz}\"/><w:szCs w:val=\"{title_sz}\"/></w:rPr>\n",
            "  </w:style>\n",
            "  <w:style w:type=\"paragraph\" w:styleId=\"SectionHeading\">\n",
            "    <w:name w:val=\"Heading 1\"/>\n",
            "    <w:basedOn w:val=\"Normal\"/>\n",
            "    <w:pPr><w:keepNext/><w:spacing w:before=\"240\" w:after=\"100\"/></w:pPr>\n",
            "    <w:rPr><w:b/><w:sz w:val=\"{heading_sz}\"/><w:szCs w:val=\"{heading_sz}\"/></w:rPr>\n",
            "  </w:style>\n",
            "  <w:style w:type=\"paragraph\" w:styleId=\"CompoundTitle\">\n",
            "    <w:name w:val=\"Heading 2\"/>\n",
            "    <w:basedOn w:val=\"Normal\"/>\n",
            "    <w:pPr><w:keepNext/><w:spacing w:before=\"200\" w:after=\"60\"/></w:pPr>\n",
            "    <w:rPr><w:b/></w:rPr>\n",
            "  </w:style>\n",
            "  <w:style w:type=\"table\" w:styleId=\"HrmsTable\">\n",
            "    <w:name w:val=\"HRMS Summary Table\"/>\n",
            "    <w:tblPr>\n",
            "      <w:tblBorders>\n",
            "        <w:top w:val=\"single\" w:sz=\"8\" w:space=\"0\" w:color=\"111111\"/>\n",
            "        <w:left w:val=\"none\"/>\n",
            "        <w:bottom w:val=\"single\" w:sz=\"8\" w:space=\"0\" w:color=\"111111\"/>\n",
            "        <w:right w:val=\"none\"/>\n",
            "        <w:insideH w:val=\"single\" w:sz=\"4\" w:space=\"0\" w:color=\"CCCCCC\"/>\n",
            "        <w:insideV w:val=\"none\"/>\n",
            "      </w:tblBorders>\n",
            "    </w:tblPr>\n",
            "  </w:style>\n",
            "</w:styles>\n",
        ),
        font = font,
        sz = sz,
        heading_sz = heading_sz,
        title_sz = title_sz,
    )
}

// =================================================================================================
// WordprocessingML Run Primitives & Chemistry Formatters
// =================================================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Script {
    Baseline,
    Superscript,
    Subscript,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct RunStyle {
    bold: bool,
    italic: bool,
    script: Script,
}

impl RunStyle {
    const PLAIN: Self = Self {
        bold: false,
        italic: false,
        script: Script::Baseline,
    };
    const BOLD: Self = Self {
        bold: true,
        italic: false,
        script: Script::Baseline,
    };
    const ITALIC: Self = Self {
        bold: false,
        italic: true,
        script: Script::Baseline,
    };
    const SUP: Self = Self {
        bold: false,
        italic: false,
        script: Script::Superscript,
    };
    const SUB: Self = Self {
        bold: false,
        italic: false,
        script: Script::Subscript,
    };

    const fn with_bold(mut self, bold: bool) -> Self {
        self.bold = bold;
        self
    }

    const fn with_italic(mut self, italic: bool) -> Self {
        self.italic = italic;
        self
    }

    const fn with_script(mut self, script: Script) -> Self {
        self.script = script;
        self
    }
}

fn write_run(out: &mut String, text: &str, style: RunStyle) {
    let clean = sanitize_xml_text(text);
    if clean.is_empty() {
        return;
    }
    out.push_str("<w:r>");
    if style.bold || style.italic || style.script != Script::Baseline {
        out.push_str("<w:rPr>");
        if style.bold {
            out.push_str("<w:b/>");
        }
        if style.italic {
            out.push_str("<w:i/>");
        }
        match style.script {
            Script::Baseline => {}
            Script::Superscript => out.push_str("<w:vertAlign w:val=\"superscript\"/>"),
            Script::Subscript => out.push_str("<w:vertAlign w:val=\"subscript\"/>"),
        }
        out.push_str("</w:rPr>");
    }
    let needs_preserve = clean.starts_with(' ') || clean.ends_with(' ') || clean.contains("  ");
    if needs_preserve {
        out.push_str("<w:t xml:space=\"preserve\">");
    } else {
        out.push_str("<w:t>");
    }
    out.push_str(&clean);
    out.push_str("</w:t></w:r>");
}

fn write_paragraph(out: &mut String, style_id: Option<&str>, content: impl FnOnce(&mut String)) {
    out.push_str("<w:p>");
    if let Some(sid) = style_id {
        let _ = write!(out, "<w:pPr><w:pStyle w:val=\"{sid}\"/></w:pPr>");
    }
    content(out);
    out.push_str("</w:p>\n");
}

/// Emits an italic `*J*` run.
fn write_italic_j(out: &mut String) {
    write_run(out, "J", RunStyle::ITALIC);
}

/// Emits italic `*m*/*z*` (italic `m`, plain `/`, italic `z`).
fn write_italic_mz(out: &mut String, bold: bool) {
    write_run(out, "m", RunStyle::ITALIC.with_bold(bold));
    write_run(out, "/", RunStyle::PLAIN.with_bold(bold));
    write_run(out, "z", RunStyle::ITALIC.with_bold(bold));
}

/// Emits a nucleus label with true superscript mass number (`1H`, `13C`, `19F`, `31P`, `13C{1H}`).
fn write_nucleus_runs(out: &mut String, mass: &str, symbol: &str, proton_decoupled: bool, bold: bool) {
    let base = RunStyle::PLAIN.with_bold(bold);
    write_run(out, mass, base.with_script(Script::Superscript));
    write_run(out, symbol, base);
    if proton_decoupled && symbol != "H" {
        write_run(out, "{", base);
        write_run(out, "1", base.with_script(Script::Superscript));
        write_run(out, "H}", base);
    }
}

/// Emits a chemical formula with true subscripts for stoichiometric counts (`C13H12O`, `CDCl3`)
/// and true superscripts for trailing ionic charges (`C13H13O+`).
fn write_formula_runs(out: &mut String, formula: &str, base: RunStyle) {
    let stripped = strip_illegal_xml_chars(formula);
    let chars: Vec<char> = stripped.chars().collect();
    let len = chars.len();
    let mut i = 0usize;
    let mut plain_buf = String::new();
    let mut prev_was_atom = false;

    let flush_plain = |out: &mut String, buf: &mut String| {
        if !buf.is_empty() {
            write_run(out, buf, base);
            buf.clear();
        }
    };

    while i < len {
        let ch = chars[i];
        if ch.is_ascii_digit() && prev_was_atom {
            flush_plain(out, &mut plain_buf);
            let start = i;
            while i < len && chars[i].is_ascii_digit() {
                i += 1;
            }
            let digits: String = chars[start..i].iter().collect();
            write_run(out, &digits, base.with_script(Script::Subscript));
            prev_was_atom = false;
            continue;
        }
        // Trailing ionic charge (`+` or `-`) at end of formula.
        if (ch == '+' || ch == '-') && i + 1 == len && (prev_was_atom || chars.get(i.saturating_sub(1)) == Some(&']') || chars.get(i.saturating_sub(1)).is_some_and(char::is_ascii_digit)) {
            flush_plain(out, &mut plain_buf);
            write_run(out, &ch.to_string(), base.with_script(Script::Superscript));
            i += 1;
            prev_was_atom = false;
            continue;
        }
        plain_buf.push(ch);
        prev_was_atom = ch.is_ascii_alphabetic() || ch == ')';
        i += 1;
    }
    flush_plain(out, &mut plain_buf);
}

/// Emits a deuterated or organic solvent string with true subscripts (e.g., `CDCl3`, `DMSO-d6`,
/// `CD2Cl2`, `CD3OD`, `D2O`, `THF-d8`, `acetone-d6`, `CHCl3`) while keeping non-formula ratios
/// like `20% EtOAc/hexanes` or `(9:1)` on the baseline.
fn write_solvent_runs(out: &mut String, solvent: &str, base: RunStyle) {
    let clean = strip_illegal_xml_chars(solvent);
    let bytes = clean.as_bytes();
    let mut i = 0usize;
    let mut plain_buf = String::new();

    let flush_plain = |out: &mut String, buf: &mut String| {
        if !buf.is_empty() {
            write_run(out, buf, base);
            buf.clear();
        }
    };

    while i < bytes.len() {
        // Detect `-d<digits>` deuterated suffix (e.g., `DMSO-d6`, `THF-d8`, `acetone-d6`).
        if bytes[i] == b'-'
            && i + 2 < bytes.len()
            && (bytes[i + 1] == b'd' || bytes[i + 1] == b'D')
            && bytes[i + 2].is_ascii_digit()
        {
            plain_buf.push('-');
            flush_plain(out, &mut plain_buf);
            let d_str = &clean[i + 1..i + 2];
            write_run(out, d_str, base.with_italic(true));
            let d_start = i + 2;
            let mut d_end = d_start;
            while d_end < bytes.len() && bytes[d_end].is_ascii_digit() {
                d_end += 1;
            }
            write_run(out, &clean[d_start..d_end], base.with_script(Script::Subscript));
            i = d_end;
            continue;
        }

        // Detect stoichiometric digit immediately following a chemical element/isotope letter
        // (e.g., `CDCl3`, `CD3OD`, `D2O`, `C6D6`, `CH2Cl2`, `Et2O`).
        if bytes[i].is_ascii_digit()
            && i > 0
            && bytes[i - 1].is_ascii_alphabetic()
        {
            flush_plain(out, &mut plain_buf);
            let start = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            write_run(out, &clean[start..i], base.with_script(Script::Subscript));
            continue;
        }

        // Advance one UTF-8 char.
        let ch = clean[i..].chars().next().unwrap_or(' ');
        plain_buf.push(ch);
        i += ch.len_utf8();
    }
    flush_plain(out, &mut plain_buf);
}

/// Emits an HRMS adduct ion such as `[M + H]+`, `[M + Na]+`, `[M - H]-`, `[M + NH4]+`, or
/// `[M + 2H]2+` with true subscripts for internal formula digits and true superscripts for the
/// ion charge outside `]`.
fn write_adduct_runs(out: &mut String, adduct: &str, base: RunStyle) {
    let clean = strip_illegal_xml_chars(adduct);
    if let Some(close_idx) = clean.rfind(']') {
        let inside = &clean[..=close_idx];
        let after = clean[close_idx + 1..].trim();
        write_formula_runs(out, inside, base);
        if !after.is_empty() {
            write_run(out, after, base.with_script(Script::Superscript));
        }
    } else {
        write_formula_runs(out, &clean, base);
    }
}

/// Formats freeform chemistry text (such as 2D NMR summaries, raw peak lists, or general methods)
/// with true superscripts (`1H NMR`, `13C`, `19F`, `31P`, `cm-1`, `[M + H]+`), true subscripts
/// (known deuterated/organic solvents `CDCl3`, `DMSO-d6`, etc., `Rf`), italic `*J*`, and italic
/// `*m*/*z*`.
fn write_chem_rich_text(out: &mut String, text: &str, base: RunStyle) {
    let clean = strip_illegal_xml_chars(text);
    let mut i = 0usize;
    let mut plain_buf = String::new();

    let flush_plain = |out: &mut String, buf: &mut String| {
        if !buf.is_empty() {
            write_run(out, buf, base);
            buf.clear();
        }
    };

    const SOLVENTS: &[&str] = &[
        "DMSO-d6",
        "acetone-d6",
        "toluene-d8",
        "methanol-d4",
        "benzene-d6",
        "CD3COCD3",
        "CD3NO2",
        "CD2Cl2",
        "THF-d8",
        "DMF-d7",
        "CDCl3",
        "CD3OD",
        "CD3CN",
        "CH2Cl2",
        "CHCl3",
        "C6D6",
        "Et2O",
        "D2O",
    ];

    while i < clean.len() {
        let rest = &clean[i..];
        let prev_char = clean[..i].chars().next_back();
        let prev_boundary = prev_char.is_none_or(|c| !c.is_ascii_alphanumeric());

        // 1. `[M ...]+` / `[M ...]-` / `[2M + Na]+` ion adduct.
        if rest.starts_with('[')
            && let Some(end_bracket) = rest.find(']')
            && end_bracket > 1
            && end_bracket < 32
        {
            let after_bracket = &rest[end_bracket + 1..];
            let charge_len = match_trailing_charge(after_bracket);
            if charge_len > 0 {
                let total_len = end_bracket + 1 + charge_len;
                flush_plain(out, &mut plain_buf);
                write_adduct_runs(out, &rest[..total_len], base);
                i += total_len;
                continue;
            }
        }

        if prev_boundary {
            // 2. Known deuterated / common organic solvents.
            if let Some(&solv) = SOLVENTS.iter().find(|&&s| {
                rest.starts_with(s)
                    && rest[s.len()..]
                        .chars()
                        .next()
                        .is_none_or(|c| !c.is_ascii_alphanumeric())
            }) {
                flush_plain(out, &mut plain_buf);
                write_solvent_runs(out, solv, base);
                i += solv.len();
                continue;
            }

            // 3. `m/z`.
            if rest.starts_with("m/z")
                && rest[3..]
                    .chars()
                    .next()
                    .is_none_or(|c| !c.is_ascii_alphanumeric())
            {
                flush_plain(out, &mut plain_buf);
                write_italic_mz(out, base.bold);
                i += 3;
                continue;
            }

            // 4. `cm-1` or `cm^-1`.
            if rest.starts_with("cm-1") || rest.starts_with("cm^-1") {
                let matched_len = if rest.starts_with("cm^-1") { 5 } else { 4 };
                if rest[matched_len..]
                    .chars()
                    .next()
                    .is_none_or(|c| !c.is_ascii_alphanumeric())
                {
                    flush_plain(out, &mut plain_buf);
                    write_run(out, "cm", base);
                    write_run(out, "-1", base.with_script(Script::Superscript));
                    i += matched_len;
                    continue;
                }
            }

            // 5. Isotope symbols (`13C{1H}`, `13C`, `19F`, `31P`, `15N`, and `1H` in NMR/correlation context).
            if let Some((mass, sym, decoupled, consumed)) = match_isotope_token(rest) {
                flush_plain(out, &mut plain_buf);
                write_nucleus_runs(out, mass, sym, decoupled, base.bold);
                i += consumed;
                continue;
            }

            // 6. Standalone coupling constant `J` (followed by `=`, ` =`, or ` ` + digit).
            if rest.starts_with('J')
                && (rest.starts_with("J =")
                    || rest.starts_with("J=")
                    || (rest.starts_with("J ")
                        && rest[2..].chars().next().is_some_and(|c| c.is_ascii_digit())))
            {
                flush_plain(out, &mut plain_buf);
                write_run(out, "J", base.with_italic(true));
                i += 1;
                continue;
            }

            // 7. Standalone `Rf` (followed by `=`, ` =`, or space + digit).
            if rest.starts_with("Rf")
                && (rest.starts_with("Rf =")
                    || rest.starts_with("Rf=")
                    || (rest.starts_with("Rf ")
                        && rest[3..].chars().next().is_some_and(|c| c.is_ascii_digit())))
            {
                flush_plain(out, &mut plain_buf);
                write_run(out, "R", base.with_italic(true));
                write_run(out, "f", base.with_script(Script::Subscript));
                i += 2;
                continue;
            }
        }

        let ch = rest.chars().next().unwrap_or(' ');
        plain_buf.push(ch);
        i += ch.len_utf8();
    }
    flush_plain(out, &mut plain_buf);
}

fn match_trailing_charge(after_bracket: &str) -> usize {
    let bytes = after_bracket.as_bytes();
    let mut k = 0usize;
    while k < bytes.len() && bytes[k].is_ascii_digit() {
        k += 1;
    }
    if k < bytes.len() && (bytes[k] == b'+' || bytes[k] == b'-') {
        k + 1
    } else {
        0
    }
}

fn match_isotope_token(rest: &str) -> Option<(&'static str, &'static str, bool, usize)> {
    // Proton-decoupled forms first.
    for (pat, mass, sym) in [
        ("13C{1H}", "13", "C"),
        ("19F{1H}", "19", "F"),
        ("31P{1H}", "31", "P"),
    ] {
        if rest.starts_with(pat)
            && rest[pat.len()..]
                .chars()
                .next()
                .is_none_or(|c| !c.is_ascii_alphanumeric())
        {
            return Some((mass, sym, true, pat.len()));
        }
    }
    // Unambiguous heteronuclei.
    for (pat, mass, sym) in [
        ("13C", "13", "C"),
        ("19F", "19", "F"),
        ("31P", "31", "P"),
        ("15N", "15", "N"),
    ] {
        if rest.starts_with(pat)
            && rest[pat.len()..]
                .chars()
                .next()
                .is_none_or(|c| !c.is_ascii_alphanumeric())
        {
            return Some((mass, sym, false, pat.len()));
        }
    }
    // `1H` in NMR / 2D correlation context (avoids matching proton integrals like `(s, 1H)`).
    if let Some(tail) = rest.strip_prefix("1H") {
        let is_nmr_context = tail.starts_with(" NMR")
            || tail.starts_with('-')
            || tail.starts_with('\u{2013}')
            || tail.starts_with('/')
            || tail.starts_with('{')
            || tail.starts_with(" (");
        if is_nmr_context {
            return Some(("1", "H", false, 2));
        }
    }
    None
}

// =================================================================================================
// Document Body Builder
// =================================================================================================

fn build_document_xml_and_manifest(
    doc: &ExperimentalDocxSpec,
    compound_ids: &[String],
    media: &[PreparedMediaEntry],
) -> (String, BondsmithDocxManifest) {
    let mut out = String::with_capacity(4096);
    out.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n");
    if media.is_empty() {
        out.push_str(
            "<w:document xmlns:w=\"http://schemas.openxmlformats.org/wordprocessingml/2006/main\">\n",
        );
    } else {
        out.push_str(concat!(
            "<w:document",
            " xmlns:w=\"http://schemas.openxmlformats.org/wordprocessingml/2006/main\"",
            " xmlns:r=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships\"",
            " xmlns:wp=\"http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing\"",
            " xmlns:a=\"http://schemas.openxmlformats.org/drawingml/2006/main\"",
            " xmlns:pic=\"http://schemas.openxmlformats.org/drawingml/2006/picture\"",
            ">\n",
        ));
    }
    out.push_str("<w:body>\n");

    let mut manifest = BondsmithDocxManifest {
        journal: doc.journal,
        compounds: BTreeMap::new(),
    };

    // 1. Document title & optional subtitle.
    write_paragraph(&mut out, Some("DocTitle"), |p| {
        write_run(p, &doc.title, RunStyle::BOLD);
    });
    if let Some(ref sub) = doc.subtitle
        && !strip_illegal_xml_chars(sub).trim().is_empty()
    {
        write_paragraph(&mut out, Some("Normal"), |p| {
            write_chem_rich_text(p, sub, RunStyle::ITALIC);
        });
    }

    // 2. General experimental methods (if provided).
    if let Some(ref methods) = doc.general_methods
        && !strip_illegal_xml_chars(methods).trim().is_empty()
    {
        write_paragraph(&mut out, Some("SectionHeading"), |p| {
            write_run(p, "General Experimental Methods", RunStyle::BOLD);
        });
        write_paragraph(&mut out, Some("Normal"), |p| {
            write_chem_rich_text(p, methods, RunStyle::PLAIN);
        });
    }

    // 3. Compound experimental procedures & characterization data (+ media & SHA-256 bookmarks).
    if !doc.compounds.is_empty() {
        write_paragraph(&mut out, Some("SectionHeading"), |p| {
            write_run(
                p,
                "Experimental Procedures and Characterization Data",
                RunStyle::BOLD,
            );
        });
        for (idx, cmpd) in doc.compounds.iter().enumerate() {
            let cid = &compound_ids[idx];
            let bm_name = format!("bs_exp_{cid}");
            let bm_id = (idx + 1) as u32;

            let mut cmpd_media_records = Vec::new();
            for m in media.iter().filter(|m| m.compound_id == *cid) {
                write_drawing_paragraph(&mut out, m);
                cmpd_media_records.push(ManifestMediaRecord {
                    kind: m.kind.clone(),
                    part: m.zip_path.clone(),
                    rel_id: m.rel_id.clone(),
                    format: m.format.extension().to_owned(),
                    sha256: m.sha256.clone(),
                });
            }

            let mut block_xml = String::new();
            write_compound_section(&mut block_xml, cmpd, doc.journal);
            let xml_sha256 = sha256_hex_bytes(normalize_block_xml(&block_xml).as_bytes());
            let text_sha256 = sha256_hex_bytes(extract_visible_block_text(&block_xml).as_bytes());

            let _ = writeln!(
                out,
                "<w:bookmarkStart w:id=\"{bm_id}\" w:name=\"{}\"/>",
                sanitize_xml_text(&bm_name)
            );
            out.push_str(&block_xml);
            let _ = writeln!(out, "<w:bookmarkEnd w:id=\"{bm_id}\"/>");

            manifest.compounds.insert(
                cid.clone(),
                ManifestCompoundRecord {
                    id: cid.clone(),
                    label: strip_illegal_xml_chars(&cmpd.label).trim().to_owned(),
                    bookmark: bm_name,
                    xml_sha256,
                    text_sha256,
                    media: cmpd_media_records,
                },
            );
        }
    }

    // Emit any orphan figures whose compound_id was not in `doc.compounds`.
    for m in media {
        if !manifest.compounds.contains_key(&m.compound_id) {
            write_drawing_paragraph(&mut out, m);
            let rec = manifest
                .compounds
                .entry(m.compound_id.clone())
                .or_insert_with(|| ManifestCompoundRecord {
                    id: m.compound_id.clone(),
                    label: m.compound_id.clone(),
                    bookmark: format!("bs_exp_{}", m.compound_id),
                    xml_sha256: String::new(),
                    text_sha256: String::new(),
                    media: Vec::new(),
                });
            rec.media.push(ManifestMediaRecord {
                kind: m.kind.clone(),
                part: m.zip_path.clone(),
                rel_id: m.rel_id.clone(),
                format: m.format.extension().to_owned(),
                sha256: m.sha256.clone(),
            });
        }
    }

    // 4. Optional HRMS Summary Table (`<w:tbl>`).
    if doc.include_hrms_summary_table {
        let hrms_rows: Vec<(&CompoundExperimentalEntry, &HrmsSpec)> = doc
            .compounds
            .iter()
            .filter_map(|c| c.hrms.as_ref().map(|h| (c, h)))
            .collect();
        if !hrms_rows.is_empty() {
            write_paragraph(&mut out, Some("SectionHeading"), |p| {
                write_run(p, "HRMS Summary Table", RunStyle::BOLD);
            });
            write_hrms_summary_table(&mut out, &hrms_rows);
        }
    }

    // Standard US Letter page geometry with 1-inch (1440 dxa) margins.
    out.push_str(concat!(
        "<w:sectPr>",
        "<w:pgSz w:w=\"12240\" w:h=\"15840\"/>",
        "<w:pgMar w:top=\"1440\" w:right=\"1440\" w:bottom=\"1440\" w:left=\"1440\" w:header=\"720\" w:footer=\"720\" w:gutter=\"0\"/>",
        "</w:sectPr>\n",
    ));
    out.push_str("</w:body>\n</w:document>\n");
    (out, manifest)
}

fn write_compound_section(
    out: &mut String,
    cmpd: &CompoundExperimentalEntry,
    journal: ExperimentalDocxJournal,
) {
    // Bold compound title paragraph: e.g. `4-Methoxy-1,1'-biphenyl (4a).` (+ optional formula).
    write_paragraph(out, Some("CompoundTitle"), |p| {
        let has_name = !strip_illegal_xml_chars(&cmpd.name).trim().is_empty();
        let has_label = !strip_illegal_xml_chars(&cmpd.label).trim().is_empty();
        if has_name && has_label {
            write_run(p, &cmpd.name, RunStyle::BOLD);
            write_run(p, " (", RunStyle::BOLD);
            write_run(p, &cmpd.label, RunStyle::BOLD);
            write_run(p, ").", RunStyle::BOLD);
        } else if has_name {
            write_run(p, &cmpd.name, RunStyle::BOLD);
            write_run(p, ".", RunStyle::BOLD);
        } else {
            write_run(p, &cmpd.label, RunStyle::BOLD);
            write_run(p, ".", RunStyle::BOLD);
        }
        if let Some(ref formula) = cmpd.formula
            && !strip_illegal_xml_chars(formula).trim().is_empty()
        {
            write_run(p, " ", RunStyle::PLAIN);
            write_formula_runs(p, formula, RunStyle::PLAIN);
        }
    });

    // Optional synthetic procedure & appearance/yield paragraph.
    let has_proc = cmpd
        .procedure
        .as_deref()
        .is_some_and(|s| !strip_illegal_xml_chars(s).trim().is_empty());
    let has_yield = cmpd
        .appearance_and_yield
        .as_deref()
        .is_some_and(|s| !strip_illegal_xml_chars(s).trim().is_empty());
    if has_proc || has_yield {
        write_paragraph(out, Some("Normal"), |p| {
            if let Some(ref proc_text) = cmpd.procedure
                && !strip_illegal_xml_chars(proc_text).trim().is_empty()
            {
                write_chem_rich_text(p, proc_text, RunStyle::PLAIN);
                if has_yield {
                    write_run(p, " ", RunStyle::PLAIN);
                }
            }
            if let Some(ref app) = cmpd.appearance_and_yield
                && !strip_illegal_xml_chars(app).trim().is_empty()
            {
                write_chem_rich_text(p, app, RunStyle::PLAIN);
                if !app.trim_end().ends_with('.') {
                    write_run(p, ".", RunStyle::PLAIN);
                }
            }
        });
    }

    // Characterization data paragraph(s).
    let has_char_data = cmpd.melting_point.is_some()
        || cmpd.rf.is_some()
        || cmpd.ir.is_some()
        || cmpd.optical_rotation.is_some()
        || cmpd.nmr_1h.is_some()
        || cmpd.nmr_13c.is_some()
        || cmpd.nmr_19f.is_some()
        || cmpd.nmr_31p.is_some()
        || cmpd.nmr_2d_summary.is_some()
        || cmpd.hrms.is_some();

    if !has_char_data {
        return;
    }

    let bold_labels = journal.bold_field_labels();
    let label_style = RunStyle::PLAIN.with_bold(bold_labels);

    write_paragraph(out, Some("Normal"), |p| {
        let mut need_sep = false;
        let mut push_sep = |p: &mut String| {
            if need_sep {
                let sep = match journal {
                    ExperimentalDocxJournal::OrgLett => "; ",
                    _ => " ",
                };
                write_run(p, sep, RunStyle::PLAIN);
            }
            need_sep = true;
        };

        // Melting point.
        if let Some(ref mp) = cmpd.melting_point
            && !strip_illegal_xml_chars(mp).trim().is_empty()
        {
            push_sep(p);
            write_run(p, "mp", label_style);
            write_run(p, " ", RunStyle::PLAIN);
            write_run(p, mp.trim(), RunStyle::PLAIN);
            if journal != ExperimentalDocxJournal::OrgLett {
                write_run(p, ".", RunStyle::PLAIN);
            }
        }

        // TLC Rf.
        if let Some(ref rf) = cmpd.rf {
            push_sep(p);
            write_run(p, "R", RunStyle::ITALIC.with_bold(bold_labels));
            write_run(
                p,
                "f",
                RunStyle::SUB.with_bold(bold_labels),
            );
            write_run(p, &format!(" = {:.2}", rf.value), RunStyle::PLAIN);
            if let Some(ref eluent) = rf.eluent
                && !strip_illegal_xml_chars(eluent).trim().is_empty()
            {
                write_run(p, " (", RunStyle::PLAIN);
                write_chem_rich_text(p, eluent.trim(), RunStyle::PLAIN);
                write_run(p, ")", RunStyle::PLAIN);
            }
            if journal != ExperimentalDocxJournal::OrgLett {
                write_run(p, ".", RunStyle::PLAIN);
            }
        }

        // Specific optical rotation `[alpha]D`.
        if let Some(ref opt) = cmpd.optical_rotation {
            push_sep(p);
            write_run(p, "[\u{03B1}]", label_style);
            let line_lbl = if opt.line.trim().is_empty() {
                "D"
            } else {
                opt.line.trim()
            };
            write_run(p, line_lbl, RunStyle::SUB.with_bold(bold_labels));
            write_run(
                p,
                &format!("{:.0}", opt.temperature_c),
                RunStyle::SUP.with_bold(bold_labels),
            );
            let sign = if opt.value >= 0.0 { "+" } else { "" };
            write_run(p, &format!(" {sign}{:.1} (", opt.value), RunStyle::PLAIN);
            write_run(p, "c", RunStyle::ITALIC);
            write_run(p, &format!(" {:.2}, ", opt.concentration), RunStyle::PLAIN);
            write_solvent_runs(p, opt.solvent.trim(), RunStyle::PLAIN);
            write_run(p, ")", RunStyle::PLAIN);
            if journal != ExperimentalDocxJournal::OrgLett {
                write_run(p, ".", RunStyle::PLAIN);
            }
        }

        // Infrared (IR).
        if let Some(ref ir) = cmpd.ir
            && !ir.wavenumbers_cm1.is_empty()
        {
            push_sep(p);
            write_run(p, "IR", label_style);
            write_run(p, " (", RunStyle::PLAIN);
            if let Some(ref med) = ir.medium
                && !strip_illegal_xml_chars(med).trim().is_empty()
            {
                write_run(p, med.trim(), RunStyle::PLAIN);
                write_run(p, ", ", RunStyle::PLAIN);
            }
            if journal == ExperimentalDocxJournal::Rsc {
                write_run(p, "\u{03BD}", RunStyle::ITALIC);
                write_run(p, "max", RunStyle::SUB);
                write_run(p, "/cm", RunStyle::PLAIN);
            } else {
                write_run(p, "cm", RunStyle::PLAIN);
            }
            write_run(p, "-1", RunStyle::SUP);
            write_run(p, "): ", RunStyle::PLAIN);
            let bands = ir
                .wavenumbers_cm1
                .iter()
                .map(|s| s.trim())
                .filter(|s| !s.is_empty())
                .collect::<Vec<_>>()
                .join(", ");
            write_run(p, &bands, RunStyle::PLAIN);
            if journal != ExperimentalDocxJournal::OrgLett {
                write_run(p, ".", RunStyle::PLAIN);
            }
        }

        // 1H, 13C, 19F, 31P NMR spectra.
        if let Some(ref nmr) = cmpd.nmr_1h {
            push_sep(p);
            write_nmr_1d_section(p, "1", "H", nmr, journal, 2);
        }
        if let Some(ref nmr) = cmpd.nmr_13c {
            push_sep(p);
            write_nmr_1d_section(p, "13", "C", nmr, journal, 1);
        }
        if let Some(ref nmr) = cmpd.nmr_19f {
            push_sep(p);
            write_nmr_1d_section(p, "19", "F", nmr, journal, 1);
        }
        if let Some(ref nmr) = cmpd.nmr_31p {
            push_sep(p);
            write_nmr_1d_section(p, "31", "P", nmr, journal, 1);
        }

        // 2D NMR correlation summary.
        if let Some(ref summary_2d) = cmpd.nmr_2d_summary
            && !strip_illegal_xml_chars(summary_2d).trim().is_empty()
        {
            push_sep(p);
            write_run(p, "2D NMR", label_style);
            write_run(p, ": ", RunStyle::PLAIN);
            write_chem_rich_text(p, summary_2d.trim(), RunStyle::PLAIN);
            if journal != ExperimentalDocxJournal::OrgLett && !summary_2d.trim_end().ends_with('.')
            {
                write_run(p, ".", RunStyle::PLAIN);
            }
        }

        // HRMS.
        if let Some(ref hrms) = cmpd.hrms {
            push_sep(p);
            write_hrms_inline(p, hrms, journal);
        }

        // Ensure OrgLett compact semicolon-delimited characterization ends with a period.
        if journal == ExperimentalDocxJournal::OrgLett && need_sep {
            write_run(p, ".", RunStyle::PLAIN);
        }
    });
}

fn write_nmr_1d_section(
    p: &mut String,
    mass: &str,
    symbol: &str,
    spec: &Nmr1DSpec,
    journal: ExperimentalDocxJournal,
    shift_decimals: usize,
) {
    let bold_lbl = journal.bold_field_labels();
    write_nucleus_runs(p, mass, symbol, spec.proton_decoupled, bold_lbl);
    write_run(p, " NMR", RunStyle::PLAIN.with_bold(bold_lbl));
    write_run(
        p,
        &format!(" ({:.0} MHz, ", spec.frequency_mhz.round()),
        RunStyle::PLAIN,
    );
    write_solvent_runs(p, spec.solvent.trim(), RunStyle::PLAIN);

    match journal {
        ExperimentalDocxJournal::JacsAcs | ExperimentalDocxJournal::NatureChem => {
            write_run(p, "): \u{03B4} ", RunStyle::PLAIN);
        }
        ExperimentalDocxJournal::OrgLett => {
            write_run(p, ") \u{03B4} ", RunStyle::PLAIN);
        }
        ExperimentalDocxJournal::AngewWiley => {
            write_run(p, "): \u{03B4} = ", RunStyle::PLAIN);
        }
        ExperimentalDocxJournal::Rsc => {
            write_run(p, "): ", RunStyle::PLAIN);
            write_run(p, "\u{03B4}", RunStyle::ITALIC);
            write_run(p, symbol, RunStyle::SUB);
            write_run(p, " ", RunStyle::PLAIN);
        }
    }

    if spec.peaks.is_empty() {
        if let Some(ref raw) = spec.raw_text
            && !strip_illegal_xml_chars(raw).trim().is_empty()
        {
            write_chem_rich_text(p, raw.trim(), RunStyle::PLAIN);
        } else {
            write_run(p, "no signals reported", RunStyle::PLAIN);
        }
    } else {
        for (idx, peak) in spec.peaks.iter().enumerate() {
            if idx > 0 {
                write_run(p, ", ", RunStyle::PLAIN);
            }
            write_nmr_peak(p, peak, symbol, journal, shift_decimals);
        }
    }

    if journal == ExperimentalDocxJournal::AngewWiley && !spec.peaks.is_empty() {
        write_run(p, " ppm", RunStyle::PLAIN);
    }
    if journal != ExperimentalDocxJournal::OrgLett {
        write_run(p, ".", RunStyle::PLAIN);
    }
}

fn write_nmr_peak(
    p: &mut String,
    peak: &NmrPeakSpec,
    nucleus_symbol: &str,
    journal: ExperimentalDocxJournal,
    shift_decimals: usize,
) {
    // Shift or shift range (high–low).
    let shift_str = if let Some((hi, lo)) = peak.shift_range_ppm {
        let (high, low) = if hi >= lo { (hi, lo) } else { (lo, hi) };
        format!(
            "{high:.shift_decimals$}\u{2013}{low:.shift_decimals$}"
        )
    } else {
        format!("{:.shift_decimals$}", peak.shift_ppm)
    };
    write_run(p, &shift_str, RunStyle::PLAIN);

    let mult = peak
        .multiplicity
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty());
    let mut j_sorted: Vec<f64> = peak.j_hz.iter().copied().filter(|v| *v > 0.0).collect();
    j_sorted.sort_by(|a, b| b.total_cmp(a));
    let integral_str = peak.integral.map(|n| {
        let space = if journal.space_before_integral_unit() {
            " "
        } else {
            ""
        };
        if (n - n.round()).abs() < 0.05 {
            format!("{:.0}{space}{nucleus_symbol}", n.round())
        } else {
            format!("{n:.1}{space}{nucleus_symbol}")
        }
    });
    let assign = peak
        .assignment
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty());

    // For decoupled 13C singlets with no J, no integral, and no assignment, omit empty parens.
    let show_mult = if nucleus_symbol == "C"
        && mult.is_some_and(|m| m.eq_ignore_ascii_case("s"))
        && j_sorted.is_empty()
    {
        None
    } else {
        mult
    };

    if show_mult.is_none()
        && j_sorted.is_empty()
        && integral_str.is_none()
        && assign.is_none()
    {
        return;
    }

    write_run(p, " (", RunStyle::PLAIN);
    let mut first = true;
    let push_comma = |p: &mut String, first: &mut bool| {
        if !*first {
            write_run(p, ", ", RunStyle::PLAIN);
        }
        *first = false;
    };

    // RSC reports integral before multiplicity: `(2H, d, J 8.4 Hz)`.
    if journal == ExperimentalDocxJournal::Rsc
        && let Some(ref int_s) = integral_str
    {
        push_comma(p, &mut first);
        write_run(p, int_s, RunStyle::PLAIN);
    }

    if let Some(m) = show_mult {
        push_comma(p, &mut first);
        write_run(p, m, RunStyle::PLAIN);
    }

    if !j_sorted.is_empty() {
        push_comma(p, &mut first);
        write_italic_j(p);
        let j_vals = j_sorted
            .iter()
            .map(|j| format!("{j:.1}"))
            .collect::<Vec<_>>()
            .join(", ");
        if journal == ExperimentalDocxJournal::Rsc {
            write_run(p, &format!(" {j_vals} Hz"), RunStyle::PLAIN);
        } else {
            write_run(p, &format!(" = {j_vals} Hz"), RunStyle::PLAIN);
        }
    }

    if journal != ExperimentalDocxJournal::Rsc
        && let Some(ref int_s) = integral_str
    {
        push_comma(p, &mut first);
        write_run(p, int_s, RunStyle::PLAIN);
    }

    if let Some(a) = assign {
        push_comma(p, &mut first);
        write_run(p, a, RunStyle::PLAIN);
    }

    write_run(p, ")", RunStyle::PLAIN);
}

fn write_hrms_inline(p: &mut String, hrms: &HrmsSpec, journal: ExperimentalDocxJournal) {
    let bold_lbl = journal.bold_field_labels();
    write_run(p, "HRMS", RunStyle::PLAIN.with_bold(bold_lbl));
    if !strip_illegal_xml_chars(&hrms.method).trim().is_empty() {
        write_run(p, " (", RunStyle::PLAIN);
        write_run(p, hrms.method.trim(), RunStyle::PLAIN);
        write_run(p, ") ", RunStyle::PLAIN);
    } else {
        write_run(p, " ", RunStyle::PLAIN);
    }

    write_italic_mz(p, false);

    match journal {
        ExperimentalDocxJournal::JacsAcs => {
            write_run(p, ": ", RunStyle::PLAIN);
            write_adduct_runs(p, hrms.adduct.trim(), RunStyle::PLAIN);
            write_run(p, " Calcd for ", RunStyle::PLAIN);
            write_formula_runs(p, hrms.formula.trim(), RunStyle::PLAIN);
            write_run(
                p,
                &format!(" {:.4}; Found {:.4}.", hrms.calculated_mz, hrms.found_mz),
                RunStyle::PLAIN,
            );
        }
        ExperimentalDocxJournal::OrgLett => {
            write_run(p, ": ", RunStyle::PLAIN);
            write_adduct_runs(p, hrms.adduct.trim(), RunStyle::PLAIN);
            write_run(p, " calcd for ", RunStyle::PLAIN);
            write_formula_runs(p, hrms.formula.trim(), RunStyle::PLAIN);
            write_run(
                p,
                &format!(" {:.4}, found {:.4}", hrms.calculated_mz, hrms.found_mz),
                RunStyle::PLAIN,
            );
        }
        ExperimentalDocxJournal::AngewWiley => {
            write_run(p, " calcd for ", RunStyle::PLAIN);
            write_formula_runs(p, hrms.formula.trim(), RunStyle::PLAIN);
            write_run(p, " ", RunStyle::PLAIN);
            write_adduct_runs(p, hrms.adduct.trim(), RunStyle::PLAIN);
            write_run(
                p,
                &format!(": {:.4}; found: {:.4}.", hrms.calculated_mz, hrms.found_mz),
                RunStyle::PLAIN,
            );
        }
        ExperimentalDocxJournal::Rsc => {
            write_run(p, " ", RunStyle::PLAIN);
            write_adduct_runs(p, hrms.adduct.trim(), RunStyle::PLAIN);
            write_run(p, " calcd for ", RunStyle::PLAIN);
            write_formula_runs(p, hrms.formula.trim(), RunStyle::PLAIN);
            write_run(
                p,
                &format!(" {:.4}, found {:.4}.", hrms.calculated_mz, hrms.found_mz),
                RunStyle::PLAIN,
            );
        }
        ExperimentalDocxJournal::NatureChem => {
            write_run(p, " calculated for ", RunStyle::PLAIN);
            write_formula_runs(p, hrms.formula.trim(), RunStyle::PLAIN);
            write_run(p, " ", RunStyle::PLAIN);
            write_adduct_runs(p, hrms.adduct.trim(), RunStyle::PLAIN);
            write_run(
                p,
                &format!(": {:.4}; found: {:.4}.", hrms.calculated_mz, hrms.found_mz),
                RunStyle::PLAIN,
            );
        }
    }
}

// =================================================================================================
// HRMS Summary Table (`<w:tbl>`)
// =================================================================================================

fn write_hrms_summary_table(out: &mut String, rows: &[(&CompoundExperimentalEntry, &HrmsSpec)]) {
    // 6 columns summing to 9360 dxa (6.5 in printable width on US Letter with 1 in margins).
    const COL_WIDTHS: [u32; 6] = [1400, 1600, 1560, 1600, 1600, 1600];

    out.push_str("<w:tbl>\n");
    out.push_str(concat!(
        "  <w:tblPr>\n",
        "    <w:tblStyle w:val=\"HrmsTable\"/>\n",
        "    <w:tblW w:w=\"9360\" w:type=\"dxa\"/>\n",
        "    <w:tblBorders>\n",
        "      <w:top w:val=\"single\" w:sz=\"8\" w:space=\"0\" w:color=\"111111\"/>\n",
        "      <w:left w:val=\"none\"/>\n",
        "      <w:bottom w:val=\"single\" w:sz=\"8\" w:space=\"0\" w:color=\"111111\"/>\n",
        "      <w:right w:val=\"none\"/>\n",
        "      <w:insideH w:val=\"single\" w:sz=\"4\" w:space=\"0\" w:color=\"CCCCCC\"/>\n",
        "      <w:insideV w:val=\"none\"/>\n",
        "    </w:tblBorders>\n",
        "    <w:tblCellMar>\n",
        "      <w:top w:w=\"60\" w:type=\"dxa\"/>\n",
        "      <w:left w:w=\"100\" w:type=\"dxa\"/>\n",
        "      <w:bottom w:w=\"60\" w:type=\"dxa\"/>\n",
        "      <w:right w:w=\"100\" w:type=\"dxa\"/>\n",
        "    </w:tblCellMar>\n",
        "  </w:tblPr>\n",
    ));
    out.push_str("  <w:tblGrid>\n");
    for w in COL_WIDTHS {
        let _ = writeln!(out, "    <w:gridCol w:w=\"{w}\"/>");
    }
    out.push_str("  </w:tblGrid>\n");

    // Header row.
    out.push_str("  <w:tr><w:trPr><w:tblHeader/></w:trPr>\n");
    write_table_cell(out, COL_WIDTHS[0], true, |p| {
        write_run(p, "Compound", RunStyle::BOLD);
    });
    write_table_cell(out, COL_WIDTHS[1], true, |p| {
        write_run(p, "Formula", RunStyle::BOLD);
    });
    write_table_cell(out, COL_WIDTHS[2], true, |p| {
        write_run(p, "Ion", RunStyle::BOLD);
    });
    write_table_cell(out, COL_WIDTHS[3], true, |p| {
        write_run(p, "Calcd ", RunStyle::BOLD);
        write_italic_mz(p, true);
    });
    write_table_cell(out, COL_WIDTHS[4], true, |p| {
        write_run(p, "Found ", RunStyle::BOLD);
        write_italic_mz(p, true);
    });
    write_table_cell(out, COL_WIDTHS[5], true, |p| {
        write_run(p, "\u{0394} (ppm)", RunStyle::BOLD);
    });
    out.push_str("  </w:tr>\n");

    // Data rows.
    for &(cmpd, hrms) in rows {
        out.push_str("  <w:tr>\n");
        write_table_cell(out, COL_WIDTHS[0], false, |p| {
            let id_text = if !strip_illegal_xml_chars(&cmpd.label).trim().is_empty() {
                cmpd.label.as_str()
            } else {
                cmpd.name.as_str()
            };
            write_run(p, id_text, RunStyle::BOLD);
        });
        write_table_cell(out, COL_WIDTHS[1], false, |p| {
            write_formula_runs(p, hrms.formula.trim(), RunStyle::PLAIN);
        });
        write_table_cell(out, COL_WIDTHS[2], false, |p| {
            write_adduct_runs(p, hrms.adduct.trim(), RunStyle::PLAIN);
            if !strip_illegal_xml_chars(&hrms.method).trim().is_empty() {
                write_run(p, " (", RunStyle::PLAIN);
                write_run(p, hrms.method.trim(), RunStyle::PLAIN);
                write_run(p, ")", RunStyle::PLAIN);
            }
        });
        write_table_cell(out, COL_WIDTHS[3], false, |p| {
            write_run(p, &format!("{:.4}", hrms.calculated_mz), RunStyle::PLAIN);
        });
        write_table_cell(out, COL_WIDTHS[4], false, |p| {
            write_run(p, &format!("{:.4}", hrms.found_mz), RunStyle::PLAIN);
        });
        write_table_cell(out, COL_WIDTHS[5], false, |p| {
            let err = hrms.error_ppm();
            let sign = if err >= 0.0 { "+" } else { "" };
            write_run(p, &format!("{sign}{err:.2}"), RunStyle::PLAIN);
        });
        out.push_str("  </w:tr>\n");
    }

    out.push_str("</w:tbl>\n");
}

fn write_table_cell(
    out: &mut String,
    width_dxa: u32,
    header_bottom_border: bool,
    content: impl FnOnce(&mut String),
) {
    out.push_str("    <w:tc><w:tcPr>");
    let _ = write!(out, "<w:tcW w:w=\"{width_dxa}\" w:type=\"dxa\"/>");
    if header_bottom_border {
        out.push_str(
            "<w:tcBorders><w:bottom w:val=\"single\" w:sz=\"6\" w:space=\"0\" w:color=\"111111\"/></w:tcBorders>",
        );
    }
    out.push_str("</w:tcPr><w:p><w:pPr><w:spacing w:before=\"20\" w:after=\"20\"/></w:pPr>");
    content(out);
    out.push_str("</w:p></w:tc>\n");
}

// =================================================================================================
// DrawingML Figures, Manifest I/O & Track-Changes-Safe In-Place OOXML Patcher
// =================================================================================================

fn sha256_hex_bytes(bytes: &[u8]) -> String {
    let digest = Sha256::digest(bytes);
    let mut out = String::with_capacity(64);
    for b in digest {
        let _ = write!(out, "{b:02x}");
    }
    out
}

fn points_to_emu(pt: f64) -> i64 {
    (pt * OOXML_EMU_PER_PT).round().clamp(100_000.0, 25_400_000.0) as i64
}

/// Normalizes an anchor identifier token (`cmpd_id` or `kind`) to safe bookmark/filename chars
/// (`A-Za-z0-9_-`) while keeping standard IDs like `"cmpd_001"` or `"4a"` unchanged.
#[must_use]
pub fn normalize_docx_anchor_token(raw: &str) -> String {
    let stripped = strip_illegal_xml_chars(raw);
    let mut out = String::with_capacity(stripped.len());
    let mut prev_underscore = false;
    for ch in stripped.trim().chars() {
        if ch.is_ascii_alphanumeric() || ch == '_' || ch == '-' {
            out.push(ch);
            prev_underscore = false;
        } else if !prev_underscore && !out.is_empty() {
            out.push('_');
            prev_underscore = true;
        }
    }
    let trimmed = out.trim_matches('_');
    if trimmed.is_empty() {
        "item".to_owned()
    } else {
        trimmed.to_owned()
    }
}

fn resolve_compound_ids(
    compounds: &[CompoundExperimentalEntry],
    explicit: &[String],
) -> Vec<String> {
    let mut used = BTreeSet::new();
    compounds
        .iter()
        .enumerate()
        .map(|(idx, cmpd)| {
            let candidate = explicit
                .get(idx)
                .map(|s| s.trim())
                .filter(|s| !s.is_empty())
                .map_or_else(
                    || {
                        let lbl = strip_illegal_xml_chars(&cmpd.label);
                        if lbl.trim().is_empty() {
                            format!("cmpd_{:03}", idx + 1)
                        } else {
                            normalize_docx_anchor_token(&lbl)
                        }
                    },
                    normalize_docx_anchor_token,
                );
            if used.insert(candidate.clone()) {
                candidate
            } else {
                let mut suffix = 2usize;
                loop {
                    let dedup = format!("{candidate}_{suffix}");
                    if used.insert(dedup.clone()) {
                        break dedup;
                    }
                    suffix += 1;
                }
            }
        })
        .collect()
}

fn write_drawing_paragraph(out: &mut String, m: &PreparedMediaEntry) {
    let descr = format!("bs:{}:{}", m.compound_id, m.kind);
    let descr_esc = sanitize_xml_text(&descr);
    let name_esc = sanitize_xml_text(&m.filename);
    let rel_esc = sanitize_xml_text(&m.rel_id);
    let cx = m.cx_emu;
    let cy = m.cy_emu;
    let id = m.doc_pr_id;
    let _ = writeln!(
        out,
        concat!(
            "<w:p><w:r><w:drawing>",
            "<wp:inline distT=\"0\" distB=\"0\" distL=\"0\" distR=\"0\">",
            "<wp:extent cx=\"{cx}\" cy=\"{cy}\"/>",
            "<wp:docPr id=\"{id}\" name=\"{name_esc}\" descr=\"{descr_esc}\"/>",
            "<wp:cNvGraphicFramePr><a:graphicFrameLocks noChangeAspect=\"1\"/></wp:cNvGraphicFramePr>",
            "<a:graphic><a:graphicData uri=\"http://schemas.openxmlformats.org/drawingml/2006/picture\">",
            "<pic:pic>",
            "<pic:nvPicPr><pic:cNvPr id=\"{id}\" name=\"{name_esc}\" descr=\"{descr_esc}\"/><pic:cNvPicPr/></pic:nvPicPr>",
            "<pic:blipFill><a:blip r:embed=\"{rel_esc}\"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>",
            "<pic:spPr><a:xfrm><a:off x=\"0\" y=\"0\"/><a:ext cx=\"{cx}\" cy=\"{cy}\"/></a:xfrm>",
            "<a:prstGeom prst=\"rect\"><a:avLst/></a:prstGeom></pic:spPr>",
            "</pic:pic>",
            "</a:graphicData></a:graphic>",
            "</wp:inline>",
            "</w:drawing></w:r></w:p>",
        ),
        cx = cx,
        cy = cy,
        id = id,
        name_esc = name_esc,
        descr_esc = descr_esc,
        rel_esc = rel_esc,
    );
}

fn journal_slug(j: ExperimentalDocxJournal) -> &'static str {
    match j {
        ExperimentalDocxJournal::JacsAcs => "JacsAcs",
        ExperimentalDocxJournal::OrgLett => "OrgLett",
        ExperimentalDocxJournal::AngewWiley => "AngewWiley",
        ExperimentalDocxJournal::Rsc => "Rsc",
        ExperimentalDocxJournal::NatureChem => "NatureChem",
    }
}

fn parse_journal_slug(s: &str) -> ExperimentalDocxJournal {
    match s.trim() {
        "OrgLett" => ExperimentalDocxJournal::OrgLett,
        "AngewWiley" => ExperimentalDocxJournal::AngewWiley,
        "Rsc" => ExperimentalDocxJournal::Rsc,
        "NatureChem" => ExperimentalDocxJournal::NatureChem,
        _ => ExperimentalDocxJournal::JacsAcs,
    }
}

fn serialize_manifest_xml(manifest: &BondsmithDocxManifest) -> String {
    let mut out = String::with_capacity(1024);
    out.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n");
    let _ = writeln!(
        out,
        "<bondsmithManifest xmlns=\"https://bondsmith.org/schemas/manifest/v1\" version=\"1\" journal=\"{}\">",
        journal_slug(manifest.journal)
    );
    for cmpd in manifest.compounds.values() {
        if cmpd.media.is_empty() {
            let _ = writeln!(
                out,
                "  <compound id=\"{}\" label=\"{}\" bookmark=\"{}\" xmlSha256=\"{}\" textSha256=\"{}\"/>",
                sanitize_xml_text(&cmpd.id),
                sanitize_xml_text(&cmpd.label),
                sanitize_xml_text(&cmpd.bookmark),
                sanitize_xml_text(&cmpd.xml_sha256),
                sanitize_xml_text(&cmpd.text_sha256),
            );
        } else {
            let _ = writeln!(
                out,
                "  <compound id=\"{}\" label=\"{}\" bookmark=\"{}\" xmlSha256=\"{}\" textSha256=\"{}\">",
                sanitize_xml_text(&cmpd.id),
                sanitize_xml_text(&cmpd.label),
                sanitize_xml_text(&cmpd.bookmark),
                sanitize_xml_text(&cmpd.xml_sha256),
                sanitize_xml_text(&cmpd.text_sha256),
            );
            for m in &cmpd.media {
                let _ = writeln!(
                    out,
                    "    <media kind=\"{}\" part=\"{}\" relId=\"{}\" format=\"{}\" sha256=\"{}\"/>",
                    sanitize_xml_text(&m.kind),
                    sanitize_xml_text(&m.part),
                    sanitize_xml_text(&m.rel_id),
                    sanitize_xml_text(&m.format),
                    sanitize_xml_text(&m.sha256),
                );
            }
            out.push_str("  </compound>\n");
        }
    }
    out.push_str("</bondsmithManifest>\n");
    out
}

fn parse_manifest_xml(xml: &str) -> BondsmithDocxManifest {
    let mut manifest = BondsmithDocxManifest::default();
    if let Some(tag_end) = xml.find("<bondsmithManifest").and_then(|s| {
        xml[s..].find('>').map(|e| (s, s + e + 1))
    }) {
        let header_tag = &xml[tag_end.0..tag_end.1];
        if let Some(j) = extract_xml_attr(header_tag, "journal") {
            manifest.journal = parse_journal_slug(&j);
        }
    }

    let mut pos = 0usize;
    while let Some(rel) = xml[pos..].find("<compound ") {
        let start = pos + rel;
        let Some(open_end_rel) = xml[start..].find('>') else {
            break;
        };
        let open_end = start + open_end_rel;
        let open_tag = &xml[start..=open_end];
        let self_closing = open_tag.ends_with("/>");

        let id = extract_xml_attr(open_tag, "id").unwrap_or_default();
        let label = extract_xml_attr(open_tag, "label").unwrap_or_default();
        let bookmark = extract_xml_attr(open_tag, "bookmark")
            .unwrap_or_else(|| format!("bs_exp_{id}"));
        let xml_sha256 = extract_xml_attr(open_tag, "xmlSha256")
            .or_else(|| extract_xml_attr(open_tag, "sha256"))
            .unwrap_or_default();
        let text_sha256 = extract_xml_attr(open_tag, "textSha256").unwrap_or_default();

        let mut media = Vec::new();
        if self_closing {
            pos = open_end + 1;
        } else if let Some(close_rel) = xml[open_end + 1..].find("</compound>") {
            let body = &xml[open_end + 1..open_end + 1 + close_rel];
            let mut mpos = 0usize;
            while let Some(mrel) = body[mpos..].find("<media ") {
                let ms = mpos + mrel;
                let Some(me_rel) = body[ms..].find('>') else {
                    break;
                };
                let mtag = &body[ms..=ms + me_rel];
                media.push(ManifestMediaRecord {
                    kind: extract_xml_attr(mtag, "kind").unwrap_or_default(),
                    part: extract_xml_attr(mtag, "part").unwrap_or_default(),
                    rel_id: extract_xml_attr(mtag, "relId").unwrap_or_default(),
                    format: extract_xml_attr(mtag, "format").unwrap_or_default(),
                    sha256: extract_xml_attr(mtag, "sha256").unwrap_or_default(),
                });
                mpos = ms + me_rel + 1;
            }
            pos = open_end + 1 + close_rel + "</compound>".len();
        } else {
            break;
        }

        if !id.is_empty() {
            manifest.compounds.insert(
                id.clone(),
                ManifestCompoundRecord {
                    id,
                    label,
                    bookmark,
                    xml_sha256,
                    text_sha256,
                    media,
                },
            );
        }
    }

    manifest
}

fn unescape_xml_entities(s: &str) -> String {
    s.replace("&quot;", "\"")
        .replace("&apos;", "'")
        .replace("&lt;", "<")
        .replace("&gt;", ">")
        .replace("&amp;", "&")
}

/// Extracts an XML attribute value `attr="value"` from a single start/self-closing tag slice.
fn extract_xml_attr(tag: &str, attr_name: &str) -> Option<String> {
    let bytes = tag.as_bytes();
    let needle = format!("{attr_name}=");
    let mut pos = 0usize;
    while let Some(rel) = tag[pos..].find(&needle) {
        let idx = pos + rel;
        let boundary = idx == 0 || bytes[idx - 1].is_ascii_whitespace();
        let val_start = idx + needle.len();
        if boundary && val_start < bytes.len() {
            let quote = bytes[val_start];
            if (quote == b'"' || quote == b'\'')
                && let Some(end_rel) = tag[val_start + 1..].find(quote as char)
            {
                let raw = &tag[val_start + 1..val_start + 1 + end_rel];
                return Some(unescape_xml_entities(raw));
            }
        }
        pos = val_start;
    }
    None
}

/// Checks whether `xml[pos..]` starts with `<tag>` / `<tag ...>` / `<tag/>` (enforcing an exact
/// tag-name boundary so `<w:p>` never matches `<w:pPr>` and `<w:del>` never matches `<w:delText>`).
fn is_xml_tag_at(xml: &str, pos: usize, tag_prefix: &str) -> bool {
    if !xml[pos..].starts_with(tag_prefix) {
        return false;
    }
    matches!(
        xml.as_bytes().get(pos + tag_prefix.len()).copied(),
        Some(b'>' | b'/' | b' ' | b'\t' | b'\n' | b'\r')
    )
}

fn count_xml_elements(xml: &str, tag_prefix: &str) -> usize {
    let mut count = 0usize;
    let mut pos = 0usize;
    while let Some(rel) = xml[pos..].find(tag_prefix) {
        let at = pos + rel;
        if is_xml_tag_at(xml, at, tag_prefix) {
            count += 1;
        }
        pos = at + tag_prefix.len();
    }
    count
}

fn normalize_block_xml(block_xml: &str) -> String {
    // Strip inter-tag newlines/indentation outside `<w:t>`/`<w:delText>` so pretty-printing alone
    // does not trigger false SHA-256 conflicts while any run/text/attribute edit DOES change the hash.
    let mut out = String::with_capacity(block_xml.len());
    let mut i = 0usize;
    let trimmed = block_xml.trim();
    while i < trimmed.len() {
        if is_xml_tag_at(trimmed, i, "<w:t")
            && let Some(end_rel) = trimmed[i..].find("</w:t>")
        {
            let end = i + end_rel + "</w:t>".len();
            out.push_str(&trimmed[i..end]);
            i = end;
            continue;
        }
        if is_xml_tag_at(trimmed, i, "<w:delText")
            && let Some(end_rel) = trimmed[i..].find("</w:delText>")
        {
            let end = i + end_rel + "</w:delText>".len();
            out.push_str(&trimmed[i..end]);
            i = end;
            continue;
        }
        let ch = trimmed[i..].chars().next().unwrap_or(' ');
        if !matches!(ch, '\n' | '\r') {
            out.push(ch);
        }
        i += ch.len_utf8();
    }
    out
}

/// Extracts visible non-deleted plain text from a WordprocessingML fragment (concatenating `<w:t>`
/// runs per `<w:p>` separated by `\n`, ignoring `<w:delText>`).
fn extract_visible_block_text(xml: &str) -> String {
    let paras = split_top_level_paragraphs(xml);
    if paras.is_empty() {
        return extract_paragraph_visible_text(xml);
    }
    paras
        .iter()
        .map(|p| extract_paragraph_visible_text(p))
        .collect::<Vec<_>>()
        .join("\n")
}

fn extract_paragraph_visible_text(para_xml: &str) -> String {
    let mut out = String::new();
    let mut i = 0usize;
    while i < para_xml.len() {
        // Skip `<w:del ...>...</w:del>` blocks when extracting active visible text.
        if is_xml_tag_at(para_xml, i, "<w:del")
            && let Some(gt) = para_xml[i..].find('>')
        {
            if para_xml[i..=i + gt].ends_with("/>") {
                i += gt + 1;
                continue;
            }
            if let Some(end_del) = para_xml[i + gt + 1..].find("</w:del>") {
                i = i + gt + 1 + end_del + "</w:del>".len();
                continue;
            }
        }
        if is_xml_tag_at(para_xml, i, "<w:t")
            && let Some(gt) = para_xml[i..].find('>')
        {
            if para_xml[i..=i + gt].ends_with("/>") {
                i += gt + 1;
                continue;
            }
            let text_start = i + gt + 1;
            if let Some(close_rel) = para_xml[text_start..].find("</w:t>") {
                let raw = &para_xml[text_start..text_start + close_rel];
                out.push_str(&unescape_xml_entities(raw));
                i = text_start + close_rel + "</w:t>".len();
                continue;
            }
        }
        let ch = para_xml[i..].chars().next().unwrap_or(' ');
        i += ch.len_utf8();
    }
    out
}

fn split_top_level_paragraphs(xml: &str) -> Vec<String> {
    let mut paras = Vec::new();
    let mut i = 0usize;
    while i < xml.len() {
        if let Some(rel) = xml[i..].find("<w:p") {
            let at = i + rel;
            if is_xml_tag_at(xml, at, "<w:p")
                && let Some(gt) = xml[at..].find('>')
            {
                if xml[at..=at + gt].ends_with("/>") {
                    paras.push(xml[at..=at + gt].to_owned());
                    i = at + gt + 1;
                    continue;
                }
                if let Some(close_rel) = xml[at + gt + 1..].find("</w:p>") {
                    let end = at + gt + 1 + close_rel + "</w:p>".len();
                    paras.push(xml[at..end].to_owned());
                    i = end;
                    continue;
                }
            }
            i = at + 4;
        } else {
            break;
        }
    }
    paras
}

fn extract_paragraph_ppr(para_xml: &str) -> Option<String> {
    let start = para_xml.find("<w:pPr")?;
    if !is_xml_tag_at(para_xml, start, "<w:pPr") {
        return None;
    }
    let gt = para_xml[start..].find('>')?;
    if para_xml[start..=start + gt].ends_with("/>") {
        return Some(para_xml[start..=start + gt].to_owned());
    }
    let end_rel = para_xml[start + gt + 1..].find("</w:pPr>")?;
    let end = start + gt + 1 + end_rel + "</w:pPr>".len();
    Some(para_xml[start..end].to_owned())
}

fn strip_paragraph_outer_and_ppr(para_xml: &str) -> String {
    let Some(open_gt) = para_xml.find('>') else {
        return String::new();
    };
    if para_xml[..=open_gt].ends_with("/>") {
        return String::new();
    }
    let Some(close_p) = para_xml.rfind("</w:p>") else {
        return String::new();
    };
    let inner = &para_xml[open_gt + 1..close_p];
    if let Some(ppr) = extract_paragraph_ppr(para_xml)
        && let Some(pos) = inner.find(&ppr)
    {
        let mut rest = String::with_capacity(inner.len() - ppr.len());
        rest.push_str(&inner[..pos]);
        rest.push_str(&inner[pos + ppr.len()..]);
        return rest;
    }
    inner.to_owned()
}

fn paragraph_has_existing_revisions_or_comments(para_xml: &str) -> bool {
    count_xml_elements(para_xml, "<w:ins") > 0
        || count_xml_elements(para_xml, "<w:del") > 0
        || count_xml_elements(para_xml, "<w:commentRangeStart") > 0
        || count_xml_elements(para_xml, "<w:commentEnd") > 0
        || count_xml_elements(para_xml, "<w:commentReference") > 0
}

/// Converts plain `<w:r>` runs inside `para_inner` into `<w:del w:author="BondSmith">` runs
/// (rewriting `<w:t` to `<w:delText`) while leaving existing `<w:ins>`, `<w:del>`, and comment
/// markers 100% untouched.
fn mark_untracked_runs_deleted_preserving_existing_revisions(
    para_inner: &str,
    next_rev_id: &mut u32,
) -> String {
    let mut out = String::with_capacity(para_inner.len() + 128);
    let mut i = 0usize;
    while i < para_inner.len() {
        // Keep existing `<w:ins ...>...</w:ins>` and `<w:del ...>...</w:del>` untouched.
        for rev_tag in ["<w:ins", "<w:del"] {
            if is_xml_tag_at(para_inner, i, rev_tag)
                && let Some(gt) = para_inner[i..].find('>')
            {
                if para_inner[i..=i + gt].ends_with("/>") {
                    out.push_str(&para_inner[i..=i + gt]);
                    i += gt + 1;
                    break;
                }
                let close_tag = if rev_tag == "<w:ins" {
                    "</w:ins>"
                } else {
                    "</w:del>"
                };
                if let Some(close_rel) = para_inner[i + gt + 1..].find(close_tag) {
                    let end = i + gt + 1 + close_rel + close_tag.len();
                    out.push_str(&para_inner[i..end]);
                    i = end;
                    break;
                }
            }
        }
        if i >= para_inner.len() {
            break;
        }
        if is_xml_tag_at(para_inner, i, "<w:ins") || is_xml_tag_at(para_inner, i, "<w:del") {
            // Malformed unclosed tag fallback: advance 1 char safely.
            let ch = para_inner[i..].chars().next().unwrap_or(' ');
            out.push(ch);
            i += ch.len_utf8();
            continue;
        }

        // Plain `<w:r>...</w:r>` outside existing `<w:ins>`/`<w:del>`:
        if is_xml_tag_at(para_inner, i, "<w:r")
            && let Some(gt) = para_inner[i..].find('>')
            && !para_inner[i..=i + gt].ends_with("/>")
            && let Some(close_rel) = para_inner[i + gt + 1..].find("</w:r>")
        {
            let end = i + gt + 1 + close_rel + "</w:r>".len();
            let run_xml = &para_inner[i..end];
            if count_xml_elements(run_xml, "<w:commentReference") > 0
                || count_xml_elements(run_xml, "<w:drawing") > 0
                || count_xml_elements(run_xml, "<w:t") == 0
            {
                out.push_str(run_xml);
            } else {
                let del_run = convert_wt_to_wdeltext(run_xml);
                let rev_id = *next_rev_id;
                *next_rev_id += 1;
                let _ = write!(
                    out,
                    "<w:del w:id=\"{rev_id}\" w:author=\"{BONDSMITH_TRACK_AUTHOR}\" w:date=\"{BONDSMITH_TRACK_DATE}\">{del_run}</w:del>"
                );
            }
            i = end;
            continue;
        }

        let ch = para_inner[i..].chars().next().unwrap_or(' ');
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

fn convert_wt_to_wdeltext(run_xml: &str) -> String {
    let mut out = String::with_capacity(run_xml.len() + 16);
    let mut i = 0usize;
    while i < run_xml.len() {
        if is_xml_tag_at(run_xml, i, "<w:t") {
            out.push_str("<w:delText");
            i += "<w:t".len();
            continue;
        }
        if run_xml[i..].starts_with("</w:t>") {
            out.push_str("</w:delText>");
            i += "</w:t>".len();
            continue;
        }
        let ch = run_xml[i..].chars().next().unwrap_or(' ');
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

/// Splits text into whitespace-preserving word tokens so word-level LCS produces crisp, readable
/// `<w:del>` / `<w:ins>` Track Changes spans in Microsoft Word.
fn tokenize_words_preserving_spaces(text: &str) -> Vec<String> {
    let mut tokens = Vec::new();
    let mut current = String::new();
    let mut seen_space = false;
    for ch in text.chars() {
        if ch.is_whitespace() {
            current.push(' ');
            seen_space = true;
        } else {
            if seen_space && !current.is_empty() {
                tokens.push(std::mem::take(&mut current));
                seen_space = false;
            }
            current.push(ch);
        }
    }
    if !current.is_empty() {
        tokens.push(current);
    }
    tokens
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum DiffOp {
    Equal(String),
    Delete(String),
    Insert(String),
}

fn word_diff_ops(old_text: &str, new_text: &str) -> Vec<DiffOp> {
    let a = tokenize_words_preserving_spaces(old_text);
    let b = tokenize_words_preserving_spaces(new_text);
    // Cap DP table size to stay fast even on very long paragraphs.
    if a.len().saturating_mul(b.len()) > 250_000 {
        let mut fallback = Vec::new();
        if !old_text.is_empty() {
            fallback.push(DiffOp::Delete(old_text.to_owned()));
        }
        if !new_text.is_empty() {
            fallback.push(DiffOp::Insert(new_text.to_owned()));
        }
        return fallback;
    }

    let n = a.len();
    let m = b.len();
    let cols = m + 1;
    let mut dp = vec![0u32; (n + 1) * cols];
    for i in (0..n).rev() {
        for j in (0..m).rev() {
            dp[i * cols + j] = if a[i] == b[j] {
                dp[(i + 1) * cols + (j + 1)] + 1
            } else {
                dp[(i + 1) * cols + j].max(dp[i * cols + (j + 1)])
            };
        }
    }

    let mut raw_ops: Vec<DiffOp> = Vec::new();
    let (mut i, mut j) = (0usize, 0usize);
    while i < n && j < m {
        if a[i] == b[j] {
            raw_ops.push(DiffOp::Equal(a[i].clone()));
            i += 1;
            j += 1;
        } else if dp[(i + 1) * cols + j] >= dp[i * cols + (j + 1)] {
            raw_ops.push(DiffOp::Delete(a[i].clone()));
            i += 1;
        } else {
            raw_ops.push(DiffOp::Insert(b[j].clone()));
            j += 1;
        }
    }
    while i < n {
        raw_ops.push(DiffOp::Delete(a[i].clone()));
        i += 1;
    }
    while j < m {
        raw_ops.push(DiffOp::Insert(b[j].clone()));
        j += 1;
    }

    // Coalesce adjacent operations of the same variant.
    let mut merged: Vec<DiffOp> = Vec::new();
    for op in raw_ops {
        match (merged.last_mut(), op) {
            (Some(DiffOp::Equal(acc)), DiffOp::Equal(s))
            | (Some(DiffOp::Delete(acc)), DiffOp::Delete(s))
            | (Some(DiffOp::Insert(acc)), DiffOp::Insert(s)) => acc.push_str(&s),
            (_, next) => merged.push(next),
        }
    }
    merged
}

fn write_tracked_run(out: &mut String, text: &str, bold: bool, deleted: bool) {
    let clean = sanitize_xml_text(text);
    if clean.is_empty() {
        return;
    }
    out.push_str("<w:r>");
    if bold {
        out.push_str("<w:rPr><w:b/></w:rPr>");
    }
    let tag = if deleted { "w:delText" } else { "w:t" };
    let _ = write!(out, "<{tag} xml:space=\"preserve\">{clean}</{tag}></w:r>");
}

fn build_track_changes_diff_paragraph(
    old_p: &str,
    new_p: &str,
    next_rev_id: &mut u32,
) -> String {
    if normalize_block_xml(old_p) == normalize_block_xml(new_p) {
        return format!("{}\n", old_p.trim_end());
    }

    let ppr = extract_paragraph_ppr(new_p)
        .or_else(|| extract_paragraph_ppr(old_p))
        .unwrap_or_default();

    // If the existing paragraph already contains co-author `<w:ins>`/`<w:del>` or comment ranges,
    // preserve every existing revision & comment tag verbatim and append BondSmith's `<w:ins>`.
    if paragraph_has_existing_revisions_or_comments(old_p) {
        let old_inner = strip_paragraph_outer_and_ppr(old_p);
        let new_inner = strip_paragraph_outer_and_ppr(new_p);
        let preserved_and_deleted =
            mark_untracked_runs_deleted_preserving_existing_revisions(&old_inner, next_rev_id);
        let ins_id = *next_rev_id;
        *next_rev_id += 1;
        let mut out = String::from("<w:p>");
        out.push_str(&ppr);
        out.push_str(&preserved_and_deleted);
        if !new_inner.trim().is_empty() {
            let _ = write!(
                out,
                "<w:ins w:id=\"{ins_id}\" w:author=\"{BONDSMITH_TRACK_AUTHOR}\" w:date=\"{BONDSMITH_TRACK_DATE}\"><w:r><w:t xml:space=\"preserve\"> </w:t></w:r>{new_inner}</w:ins>"
            );
        }
        out.push_str("</w:p>\n");
        return out;
    }

    // Standard PI-edited paragraph: emit clean word-level `<w:del>` / `<w:ins>` markup.
    let is_bold_heading = ppr.contains("CompoundTitle");
    let old_text = extract_paragraph_visible_text(old_p);
    let new_text = extract_paragraph_visible_text(new_p);
    if old_text == new_text {
        // Formatting-only update: keep new rich formatting directly.
        return format!("{}\n", new_p.trim_end());
    }

    let ops = word_diff_ops(&old_text, &new_text);
    let mut out = String::from("<w:p>");
    out.push_str(&ppr);
    for op in ops {
        match op {
            DiffOp::Equal(s) => {
                write_tracked_run(&mut out, &s, is_bold_heading, false);
            }
            DiffOp::Delete(s) => {
                let rev_id = *next_rev_id;
                *next_rev_id += 1;
                let _ = write!(
                    out,
                    "<w:del w:id=\"{rev_id}\" w:author=\"{BONDSMITH_TRACK_AUTHOR}\" w:date=\"{BONDSMITH_TRACK_DATE}\">"
                );
                write_tracked_run(&mut out, &s, is_bold_heading, true);
                out.push_str("</w:del>");
            }
            DiffOp::Insert(s) => {
                let rev_id = *next_rev_id;
                *next_rev_id += 1;
                let _ = write!(
                    out,
                    "<w:ins w:id=\"{rev_id}\" w:author=\"{BONDSMITH_TRACK_AUTHOR}\" w:date=\"{BONDSMITH_TRACK_DATE}\">"
                );
                write_tracked_run(&mut out, &s, is_bold_heading, false);
                out.push_str("</w:ins>");
            }
        }
    }
    out.push_str("</w:p>\n");
    out
}

fn build_track_changes_diff_block(
    existing_inner_xml: &str,
    new_inner_xml: &str,
    next_rev_id: &mut u32,
) -> String {
    let old_all = split_top_level_paragraphs(existing_inner_xml);
    let new_paras = split_top_level_paragraphs(new_inner_xml);

    let mut drawing_paras = Vec::new();
    let mut old_paras = Vec::new();
    for p in old_all {
        if count_xml_elements(&p, "<w:drawing") > 0 {
            drawing_paras.push(p);
        } else {
            old_paras.push(p);
        }
    }

    let mut out = String::new();
    for dp in drawing_paras {
        out.push_str(dp.trim_end());
        out.push('\n');
    }

    let shared = old_paras.len().min(new_paras.len());
    for idx in 0..shared {
        out.push_str(&build_track_changes_diff_paragraph(
            &old_paras[idx],
            &new_paras[idx],
            next_rev_id,
        ));
    }
    for old_extra in &old_paras[shared..] {
        let ppr = extract_paragraph_ppr(old_extra).unwrap_or_default();
        let inner = strip_paragraph_outer_and_ppr(old_extra);
        let deleted = mark_untracked_runs_deleted_preserving_existing_revisions(&inner, next_rev_id);
        let _ = writeln!(out, "<w:p>{ppr}{deleted}</w:p>");
    }
    for new_extra in &new_paras[shared..] {
        let ppr = extract_paragraph_ppr(new_extra).unwrap_or_default();
        let inner = strip_paragraph_outer_and_ppr(new_extra);
        let ins_id = *next_rev_id;
        *next_rev_id += 1;
        let _ = writeln!(
            out,
            "<w:p>{ppr}<w:ins w:id=\"{ins_id}\" w:author=\"{BONDSMITH_TRACK_AUTHOR}\" w:date=\"{BONDSMITH_TRACK_DATE}\">{inner}</w:ins></w:p>"
        );
    }
    out
}

fn scan_max_numeric_attr(xml: &str, attr_name: &str) -> u32 {
    let needle = format!("{attr_name}=\"");
    let mut max_id = 0u32;
    let mut pos = 0usize;
    while let Some(rel) = xml[pos..].find(&needle) {
        let val_start = pos + rel + needle.len();
        if let Some(end_rel) = xml[val_start..].find('"') {
            if let Ok(v) = xml[val_start..val_start + end_rel].trim().parse::<u32>() {
                max_id = max_id.max(v);
            }
            pos = val_start + end_rel + 1;
        } else {
            break;
        }
    }
    max_id
}

fn scan_max_rel_id(rels_xml: &str) -> u32 {
    let needle = "Id=\"rId";
    let mut max_id = 1u32;
    let mut pos = 0usize;
    while let Some(rel) = rels_xml[pos..].find(needle) {
        let val_start = pos + rel + needle.len();
        if let Some(end_rel) = rels_xml[val_start..].find('"') {
            if let Ok(v) = rels_xml[val_start..val_start + end_rel].trim().parse::<u32>() {
                max_id = max_id.max(v);
            }
            pos = val_start + end_rel + 1;
        } else {
            break;
        }
    }
    max_id
}

/// Ensures `<w:document ...>` declares DrawingML and relationships XML namespaces when media are
/// inserted into a `.docx` that originally had prose only.
fn ensure_drawing_namespaces(doc_xml: &mut String) {
    let Some(start) = doc_xml.find("<w:document") else {
        return;
    };
    let Some(gt_rel) = doc_xml[start..].find('>') else {
        return;
    };
    let gt = start + gt_rel;
    let tag = &doc_xml[start..gt];
    let mut missing = String::new();
    for (prefix, uri) in [
        (
            "xmlns:r=",
            "xmlns:r=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships\"",
        ),
        (
            "xmlns:wp=",
            "xmlns:wp=\"http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing\"",
        ),
        (
            "xmlns:a=",
            "xmlns:a=\"http://schemas.openxmlformats.org/drawingml/2006/main\"",
        ),
        (
            "xmlns:pic=",
            "xmlns:pic=\"http://schemas.openxmlformats.org/drawingml/2006/picture\"",
        ),
    ] {
        if !tag.contains(prefix) {
            missing.push(' ');
            missing.push_str(uri);
        }
    }
    if !missing.is_empty() {
        doc_xml.insert_str(gt, &missing);
    }
}

fn ensure_content_type_default(content_types_xml: &mut String, ext: &str, mime: &str) {
    let check = format!("Extension=\"{ext}\"");
    if content_types_xml.contains(&check) {
        return;
    }
    if let Some(close) = content_types_xml.rfind("</Types>") {
        let line = format!("  <Default Extension=\"{ext}\" ContentType=\"{mime}\"/>\n");
        content_types_xml.insert_str(close, &line);
    }
}

fn ensure_content_type_override(content_types_xml: &mut String, part_name: &str, mime: &str) {
    let check = format!("PartName=\"{part_name}\"");
    if content_types_xml.contains(&check) {
        return;
    }
    if let Some(close) = content_types_xml.rfind("</Types>") {
        let line = format!("  <Override PartName=\"{part_name}\" ContentType=\"{mime}\"/>\n");
        content_types_xml.insert_str(close, &line);
    }
}

fn lookup_rel_target(rels_xml: &str, rel_id: &str) -> Option<String> {
    let mut pos = 0usize;
    while let Some(rel) = rels_xml[pos..].find("<Relationship ") {
        let start = pos + rel;
        let gt = rels_xml[start..].find('>')? + start;
        let tag = &rels_xml[start..=gt];
        if extract_xml_attr(tag, "Id").as_deref() == Some(rel_id) {
            return extract_xml_attr(tag, "Target");
        }
        pos = gt + 1;
    }
    None
}

fn upsert_rel_target(rels_xml: &mut String, rel_id: &str, rel_type: &str, target: &str) {
    let mut pos = 0usize;
    while let Some(rel) = rels_xml[pos..].find("<Relationship ") {
        let start = pos + rel;
        let Some(gt_rel) = rels_xml[start..].find('>') else {
            break;
        };
        let gt = start + gt_rel;
        let tag = &rels_xml[start..=gt];
        if extract_xml_attr(tag, "Id").as_deref() == Some(rel_id) {
            let replacement = format!(
                "<Relationship Id=\"{}\" Type=\"{}\" Target=\"{}\"/>",
                sanitize_xml_text(rel_id),
                sanitize_xml_text(rel_type),
                sanitize_xml_text(target)
            );
            rels_xml.replace_range(start..=gt, &replacement);
            return;
        }
        pos = gt + 1;
    }
    if let Some(close) = rels_xml.rfind("</Relationships>") {
        let line = format!(
            "  <Relationship Id=\"{}\" Type=\"{}\" Target=\"{}\"/>\n",
            sanitize_xml_text(rel_id),
            sanitize_xml_text(rel_type),
            sanitize_xml_text(target)
        );
        rels_xml.insert_str(close, &line);
    }
}

struct LocatedBookmark {
    bm_id: String,
    /// Full byte span in `word/document.xml` to replace (`<w:bookmarkStart .../> ..= <w:bookmarkEnd .../>`,
    /// expanded to enclosing `<w:p> ..= </w:p>` if Word moved the bookmark inline inside paragraphs).
    outer_range: std::ops::Range<usize>,
    /// Extracted compound block XML without the `bs_exp_<id>` bookmark start/end tags.
    inner_xml: String,
}

fn find_compound_bookmark(doc_xml: &str, bookmark_name: &str) -> Option<LocatedBookmark> {
    let mut pos = 0usize;
    let mut found_start = None;
    while let Some(rel) = doc_xml[pos..].find("<w:bookmarkStart") {
        let start = pos + rel;
        if !is_xml_tag_at(doc_xml, start, "<w:bookmarkStart") {
            pos = start + 16;
            continue;
        }
        let gt = doc_xml[start..].find('>')? + start;
        let tag = &doc_xml[start..=gt];
        if extract_xml_attr(tag, "w:name").as_deref() == Some(bookmark_name) {
            let bm_id = extract_xml_attr(tag, "w:id")?;
            found_start = Some((start, gt + 1, bm_id));
            break;
        }
        pos = gt + 1;
    }
    let (bm_start_open, bm_start_close, bm_id) = found_start?;

    // Find matching `<w:bookmarkEnd w:id="..."/>`.
    let mut epos = bm_start_close;
    let mut found_end = None;
    while let Some(rel) = doc_xml[epos..].find("<w:bookmarkEnd") {
        let start = epos + rel;
        if !is_xml_tag_at(doc_xml, start, "<w:bookmarkEnd") {
            epos = start + 14;
            continue;
        }
        let gt = doc_xml[start..].find('>')? + start;
        let tag = &doc_xml[start..=gt];
        if extract_xml_attr(tag, "w:id").as_deref() == Some(bm_id.as_str()) {
            found_end = Some((start, gt + 1));
            break;
        }
        epos = gt + 1;
    }
    let (bm_end_open, bm_end_close) = found_end?;

    // Detect whether `<w:bookmarkStart>` was saved inline inside an open `<w:p>` or at `<w:body>` level.
    let prefix = &doc_xml[..bm_start_open];
    let last_p_open = find_last_open_paragraph(prefix);
    let inline_start_p = last_p_open.filter(|&p_idx| prefix[p_idx..].find("</w:p>").is_none());

    let suffix_check = &doc_xml[..bm_end_open];
    let last_end_p_open = find_last_open_paragraph(suffix_check);
    let inline_end_p_close = last_end_p_open
        .filter(|&p_idx| suffix_check[p_idx..].find("</w:p>").is_none())
        .and_then(|_| {
            doc_xml[bm_end_close..]
                .find("</w:p>")
                .map(|rel| bm_end_close + rel + "</w:p>".len())
        });

    let outer_start = inline_start_p.unwrap_or(bm_start_open);
    let outer_end = inline_end_p_close.unwrap_or(bm_end_close);

    // Build `inner_xml` by removing the `bs_exp_<id>` `<w:bookmarkStart .../>` and `<w:bookmarkEnd .../>` tags.
    let slice = &doc_xml[outer_start..outer_end];
    let rel_s_open = bm_start_open - outer_start;
    let rel_s_close = bm_start_close - outer_start;
    let rel_e_open = bm_end_open - outer_start;
    let rel_e_close = bm_end_close - outer_start;
    let mut inner_xml = String::with_capacity(slice.len());
    inner_xml.push_str(&slice[..rel_s_open]);
    inner_xml.push_str(&slice[rel_s_close..rel_e_open]);
    inner_xml.push_str(&slice[rel_e_close..]);

    Some(LocatedBookmark {
        bm_id,
        outer_range: outer_start..outer_end,
        inner_xml,
    })
}

fn find_last_open_paragraph(xml_prefix: &str) -> Option<usize> {
    let mut last = None;
    let mut pos = 0usize;
    while let Some(rel) = xml_prefix[pos..].find("<w:p") {
        let at = pos + rel;
        if is_xml_tag_at(xml_prefix, at, "<w:p") {
            last = Some(at);
        }
        pos = at + 4;
    }
    last
}

/// Finds `<w:drawing>...</w:drawing>` containing `<wp:docPr ... descr="bs:<cmpd_id>:<kind>" .../>`
/// and returns `(drawing_range, embed_rel_id)`.
fn find_tagged_drawing(doc_xml: &str, anchor_descr: &str) -> Option<(std::ops::Range<usize>, String)> {
    let mut pos = 0usize;
    while let Some(rel) = doc_xml[pos..].find("<w:drawing") {
        let start = pos + rel;
        if !is_xml_tag_at(doc_xml, start, "<w:drawing") {
            pos = start + 10;
            continue;
        }
        let close_rel = doc_xml[start..].find("</w:drawing>")?;
        let end = start + close_rel + "</w:drawing>".len();
        let drawing = &doc_xml[start..end];

        if let Some(dp_rel) = drawing.find("<wp:docPr")
            && let Some(dp_gt) = drawing[dp_rel..].find('>')
        {
            let dp_tag = &drawing[dp_rel..=dp_rel + dp_gt];
            if extract_xml_attr(dp_tag, "descr").as_deref() == Some(anchor_descr)
                && let Some(b_rel) = drawing.find("<a:blip")
                && let Some(b_gt) = drawing[b_rel..].find('>')
            {
                let b_tag = &drawing[b_rel..=b_rel + b_gt];
                if let Some(rid) = extract_xml_attr(b_tag, "r:embed") {
                    return Some((start..end, rid));
                }
            }
        }
        pos = end;
    }
    None
}

fn update_drawing_extents(drawing_xml: &str, cx_emu: i64, cy_emu: i64) -> String {
    let mut updated = drawing_xml.to_owned();
    for tag_name in ["<wp:extent ", "<a:ext "] {
        let mut pos = 0usize;
        while let Some(rel) = updated[pos..].find(tag_name) {
            let start = pos + rel;
            let Some(gt_rel) = updated[start..].find('>') else {
                break;
            };
            let gt = start + gt_rel;
            let self_close = updated[start..=gt].ends_with("/>");
            let close_str = if self_close { "/>" } else { ">" };
            let replacement = format!("{tag_name}cx=\"{cx_emu}\" cy=\"{cy_emu}\"{close_str}");
            updated.replace_range(start..=gt, &replacement);
            pos = start + replacement.len();
        }
    }
    updated
}

/// Updates tagged `word/media/` figures and `bs_exp_<cmpd_id>` compound experimental blocks inside
/// an existing `.docx` archive **in-place**:
/// - Preserves 100% of untouched co-author prose, `word/comments.xml` (+ inline comment anchors),
///   and all pre-existing `<w:ins>` / `<w:del>` Track Changes.
/// - Compares each tagged compound block's SHA-256 against `customXml/bondsmith_manifest.xml`:
///   replaces cleanly if untouched by humans, or emits native OOXML `<w:del>` / `<w:ins>` Track
///   Changes (`w:author="BondSmith"`) if a PI or co-author edited text inside the block.
pub fn patch_docx_in_place(
    existing_docx: &[u8],
    updates: &[DocxCompoundPatch],
) -> Result<DocxPatchResult, DocxPatchError> {
    let mut archive = ZipArchive::new(Cursor::new(existing_docx))
        .map_err(|e| DocxPatchError::InvalidZip(e.to_string()))?;

    let mut entry_order: Vec<String> = Vec::with_capacity(archive.len());
    let mut entry_bytes: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    let mut entry_methods: BTreeMap<String, CompressionMethod> = BTreeMap::new();

    for idx in 0..archive.len() {
        let mut file = archive
            .by_index(idx)
            .map_err(|e| DocxPatchError::InvalidZip(e.to_string()))?;
        let name = file
            .enclosed_name()
            .and_then(|p| p.to_str().map(|s| s.replace('\\', "/")))
            .ok_or_else(|| {
                DocxPatchError::InvalidZip(format!("unsafe or non-UTF8 ZIP entry at index {idx}"))
            })?;
        let method = file.compression();
        let mut buf = Vec::with_capacity(file.size().min(16 * 1024 * 1024) as usize);
        file.read_to_end(&mut buf)
            .map_err(|e| DocxPatchError::InvalidZip(format!("reading `{name}`: {e}")))?;
        if !entry_bytes.contains_key(&name) {
            entry_order.push(name.clone());
        }
        entry_methods.insert(name.clone(), method);
        entry_bytes.insert(name, buf);
    }

    let read_utf8_part = |map: &BTreeMap<String, Vec<u8>>, part: &str| -> Result<String, DocxPatchError> {
        let raw = map.get(part).ok_or_else(|| DocxPatchError::MalformedPart {
            part: part.to_owned(),
            reason: "entry not found in DOCX archive".to_owned(),
        })?;
        String::from_utf8(raw.clone()).map_err(|e| DocxPatchError::MalformedPart {
            part: part.to_owned(),
            reason: e.to_string(),
        })
    };

    let mut doc_xml = read_utf8_part(&entry_bytes, "word/document.xml")?;
    let mut content_types_xml = if entry_bytes.contains_key("[Content_Types].xml") {
        read_utf8_part(&entry_bytes, "[Content_Types].xml")?
    } else {
        build_content_types_xml_ext(false, false, true)
    };
    let mut doc_rels_xml = if entry_bytes.contains_key("word/_rels/document.xml.rels") {
        read_utf8_part(&entry_bytes, "word/_rels/document.xml.rels")?
    } else {
        build_document_rels_xml_ext(&[])
    };

    let mut manifest = if entry_bytes.contains_key(BONDSMITH_MANIFEST_PATH) {
        let xml = read_utf8_part(&entry_bytes, BONDSMITH_MANIFEST_PATH)?;
        parse_manifest_xml(&xml)
    } else {
        BondsmithDocxManifest::default()
    };

    let preserved_comments = entry_bytes.contains_key("word/comments.xml")
        || count_xml_elements(&doc_xml, "<w:commentRangeStart") > 0
        || count_xml_elements(&doc_xml, "<w:commentReference") > 0;
    let preserved_existing_revisions =
        count_xml_elements(&doc_xml, "<w:ins") + count_xml_elements(&doc_xml, "<w:del");

    let comments_max_id = entry_bytes
        .get("word/comments.xml")
        .and_then(|b| std::str::from_utf8(b).ok())
        .map_or(0, |c| scan_max_numeric_attr(c, "w:id"));
    let mut next_w_id = scan_max_numeric_attr(&doc_xml, "w:id")
        .max(comments_max_id)
        .saturating_add(1)
        .max(100);
    let mut next_doc_pr_id = scan_max_numeric_attr(&doc_xml, "id")
        .saturating_add(1)
        .max(1);
    let mut next_rel_num = scan_max_rel_id(&doc_rels_xml).saturating_add(1).max(2);

    // Validate all patches upfront before mutating XML/ZIP state.
    for patch in updates {
        let cid_raw = strip_illegal_xml_chars(&patch.compound_id);
        if cid_raw.trim().is_empty() {
            return Err(DocxPatchError::InvalidPatch {
                compound_id: patch.compound_id.clone(),
                reason: "compound_id must not be empty".to_owned(),
            });
        }
        if let Some(ref entry) = patch.entry {
            validate_compound_entry(&patch.compound_id, entry).map_err(|reason| {
                DocxPatchError::InvalidPatch {
                    compound_id: patch.compound_id.clone(),
                    reason,
                }
            })?;
        }
        for (fidx, fig) in patch.figures.iter().enumerate() {
            validate_embedded_figure(&format!("figures[{fidx}]"), fig).map_err(|reason| {
                DocxPatchError::InvalidPatch {
                    compound_id: patch.compound_id.clone(),
                    reason,
                }
            })?;
        }
    }

    let mut outcomes: BTreeMap<String, DocxBlockPatchOutcome> = BTreeMap::new();
    let mut updated_media_paths: Vec<String> = Vec::new();

    for patch in updates {
        let cid = normalize_docx_anchor_token(&patch.compound_id);
        let bm_name = format!("bs_exp_{cid}");
        let journal = patch.journal.unwrap_or(manifest.journal);

        // 1. Patch or insert tagged `word/media/` figures for `cid`.
        let mut new_drawing_paragraphs = String::new();
        for fig in &patch.figures {
            ensure_drawing_namespaces(&mut doc_xml);
            let fig_cid = if strip_illegal_xml_chars(&fig.compound_id).trim().is_empty() {
                cid.clone()
            } else {
                normalize_docx_anchor_token(&fig.compound_id)
            };
            let kind = normalize_docx_anchor_token(&fig.kind);
            let anchor_descr = format!("bs:{fig_cid}:{kind}");
            let ext = fig.format.extension();
            ensure_content_type_default(&mut content_types_xml, ext, fig.format.content_type());

            let cx_emu = points_to_emu(fig.width_pt);
            let cy_emu = points_to_emu(fig.height_pt);
            let sha = sha256_hex_bytes(&fig.data);

            if let Some((drawing_range, rel_id)) = find_tagged_drawing(&doc_xml, &anchor_descr) {
                let existing_target = lookup_rel_target(&doc_rels_xml, &rel_id);
                let filename = match existing_target {
                    Some(ref t) if t.ends_with(&format!(".{ext}")) => {
                        t.strip_prefix("media/").unwrap_or(t).to_owned()
                    }
                    _ => {
                        let fname = format!("bs_{fig_cid}_{kind}.{ext}");
                        upsert_rel_target(
                            &mut doc_rels_xml,
                            &rel_id,
                            IMAGE_REL_TYPE,
                            &format!("media/{fname}"),
                        );
                        fname
                    }
                };
                let zip_path = format!("word/media/{filename}");
                if !entry_bytes.contains_key(&zip_path) {
                    entry_order.push(zip_path.clone());
                }
                entry_bytes.insert(zip_path.clone(), fig.data.clone());
                updated_media_paths.push(zip_path.clone());

                let updated_drawing =
                    update_drawing_extents(&doc_xml[drawing_range.clone()], cx_emu, cy_emu);
                doc_xml.replace_range(drawing_range, &updated_drawing);

                let mrec = manifest
                    .compounds
                    .entry(fig_cid.clone())
                    .or_insert_with(|| ManifestCompoundRecord {
                        id: fig_cid.clone(),
                        label: fig_cid.clone(),
                        bookmark: format!("bs_exp_{fig_cid}"),
                        xml_sha256: String::new(),
                        text_sha256: String::new(),
                        media: Vec::new(),
                    });
                if let Some(existing_m) = mrec.media.iter_mut().find(|m| m.kind == kind) {
                    existing_m.part = zip_path;
                    existing_m.rel_id = rel_id;
                    existing_m.format = ext.to_owned();
                    existing_m.sha256 = sha;
                } else {
                    mrec.media.push(ManifestMediaRecord {
                        kind,
                        part: zip_path,
                        rel_id,
                        format: ext.to_owned(),
                        sha256: sha,
                    });
                }
            } else {
                let rel_id = format!("rId{next_rel_num}");
                next_rel_num += 1;
                let doc_pr_id = next_doc_pr_id;
                next_doc_pr_id += 1;
                let filename = format!("bs_{fig_cid}_{kind}.{ext}");
                let zip_path = format!("word/media/{filename}");
                upsert_rel_target(
                    &mut doc_rels_xml,
                    &rel_id,
                    IMAGE_REL_TYPE,
                    &format!("media/{filename}"),
                );
                if !entry_bytes.contains_key(&zip_path) {
                    entry_order.push(zip_path.clone());
                }
                entry_bytes.insert(zip_path.clone(), fig.data.clone());
                updated_media_paths.push(zip_path.clone());

                let prepared = PreparedMediaEntry {
                    compound_id: fig_cid.clone(),
                    kind: kind.clone(),
                    rel_id: rel_id.clone(),
                    filename,
                    zip_path: zip_path.clone(),
                    format: fig.format,
                    data: Vec::new(),
                    sha256: sha.clone(),
                    cx_emu,
                    cy_emu,
                    doc_pr_id,
                };
                write_drawing_paragraph(&mut new_drawing_paragraphs, &prepared);

                let mrec = manifest
                    .compounds
                    .entry(fig_cid.clone())
                    .or_insert_with(|| ManifestCompoundRecord {
                        id: fig_cid.clone(),
                        label: fig_cid.clone(),
                        bookmark: format!("bs_exp_{fig_cid}"),
                        xml_sha256: String::new(),
                        text_sha256: String::new(),
                        media: Vec::new(),
                    });
                mrec.media.push(ManifestMediaRecord {
                    kind,
                    part: zip_path,
                    rel_id,
                    format: ext.to_owned(),
                    sha256: sha,
                });
            }
        }

        // 2. Patch or insert the bookmarked experimental block `bs_exp_<cid>`.
        let Some(ref new_entry) = patch.entry else {
            if !new_drawing_paragraphs.is_empty() {
                if let Some(loc) = find_compound_bookmark(&doc_xml, &bm_name) {
                    doc_xml.insert_str(loc.outer_range.start, &new_drawing_paragraphs);
                } else {
                    let insert_at = doc_xml
                        .rfind("<w:sectPr")
                        .or_else(|| doc_xml.rfind("</w:body>"))
                        .unwrap_or(doc_xml.len());
                    doc_xml.insert_str(insert_at, &new_drawing_paragraphs);
                }
            }
            outcomes.insert(cid, DocxBlockPatchOutcome::FiguresOnly);
            continue;
        };

        let mut fresh_inner = String::new();
        write_compound_section(&mut fresh_inner, new_entry, journal);
        let fresh_xml_sha = sha256_hex_bytes(normalize_block_xml(&fresh_inner).as_bytes());
        let fresh_text_sha = sha256_hex_bytes(extract_visible_block_text(&fresh_inner).as_bytes());

        if let Some(loc) = find_compound_bookmark(&doc_xml, &bm_name) {
            let current_xml_sha =
                sha256_hex_bytes(normalize_block_xml(&loc.inner_xml).as_bytes());
            let current_text_sha =
                sha256_hex_bytes(extract_visible_block_text(&loc.inner_xml).as_bytes());
            let has_inline_revisions_or_comments =
                paragraph_has_existing_revisions_or_comments(&loc.inner_xml);

            let manifest_matches = manifest.compounds.get(&cid).is_some_and(|rec| {
                !rec.xml_sha256.is_empty()
                    && (rec.xml_sha256 == current_xml_sha
                        || (!rec.text_sha256.is_empty() && rec.text_sha256 == current_text_sha))
            });

            let (replacement_inner, outcome, record_clean_digest) =
                if manifest_matches && !has_inline_revisions_or_comments {
                    // Preserve any embedded `<w:drawing>` paragraphs inside the bookmark while
                    // cleanly replacing the untouched generated prose.
                    let mut kept_drawings = String::new();
                    for p in split_top_level_paragraphs(&loc.inner_xml) {
                        if count_xml_elements(&p, "<w:drawing") > 0 {
                            kept_drawings.push_str(p.trim_end());
                            kept_drawings.push('\n');
                        }
                    }
                    kept_drawings.push_str(&fresh_inner);
                    (kept_drawings, DocxBlockPatchOutcome::CleanReplaced, true)
                } else {
                    let diff_xml =
                        build_track_changes_diff_block(&loc.inner_xml, &fresh_inner, &mut next_w_id);
                    (diff_xml, DocxBlockPatchOutcome::TrackChangesDiffEmitted, false)
                };

            let bm_id_esc = sanitize_xml_text(&loc.bm_id);
            let bm_name_esc = sanitize_xml_text(&bm_name);
            let wrapped = format!(
                "{new_drawing_paragraphs}<w:bookmarkStart w:id=\"{bm_id_esc}\" w:name=\"{bm_name_esc}\"/>\n{replacement_inner}<w:bookmarkEnd w:id=\"{bm_id_esc}\"/>"
            );
            doc_xml.replace_range(loc.outer_range, &wrapped);

            let mrec = manifest
                .compounds
                .entry(cid.clone())
                .or_insert_with(|| ManifestCompoundRecord {
                    id: cid.clone(),
                    label: strip_illegal_xml_chars(&new_entry.label).trim().to_owned(),
                    bookmark: bm_name.clone(),
                    xml_sha256: String::new(),
                    text_sha256: String::new(),
                    media: Vec::new(),
                });
            mrec.label = strip_illegal_xml_chars(&new_entry.label).trim().to_owned();
            if record_clean_digest {
                mrec.xml_sha256 = fresh_xml_sha;
                mrec.text_sha256 = fresh_text_sha;
            }
            outcomes.insert(cid, outcome);
        } else {
            // Append new bookmarked compound block right before `<w:sectPr>` (or `</w:body>`).
            let bm_id = next_w_id;
            next_w_id += 1;
            let bm_name_esc = sanitize_xml_text(&bm_name);
            let wrapped = format!(
                "{new_drawing_paragraphs}<w:bookmarkStart w:id=\"{bm_id}\" w:name=\"{bm_name_esc}\"/>\n{fresh_inner}<w:bookmarkEnd w:id=\"{bm_id}\"/>\n"
            );
            let insert_at = doc_xml
                .rfind("<w:sectPr")
                .or_else(|| doc_xml.rfind("</w:body>"))
                .ok_or_else(|| DocxPatchError::MalformedPart {
                    part: "word/document.xml".to_owned(),
                    reason: "missing `</w:body>` element".to_owned(),
                })?;
            doc_xml.insert_str(insert_at, &wrapped);

            let existing_media = manifest
                .compounds
                .get(&cid)
                .map(|r| r.media.clone())
                .unwrap_or_default();
            manifest.compounds.insert(
                cid.clone(),
                ManifestCompoundRecord {
                    id: cid.clone(),
                    label: strip_illegal_xml_chars(&new_entry.label).trim().to_owned(),
                    bookmark: bm_name,
                    xml_sha256: fresh_xml_sha,
                    text_sha256: fresh_text_sha,
                    media: existing_media,
                },
            );
            outcomes.insert(cid, DocxBlockPatchOutcome::InsertedNew);
        }
    }

    ensure_content_type_override(
        &mut content_types_xml,
        "/customXml/bondsmith_manifest.xml",
        "application/xml",
    );
    let manifest_xml = serialize_manifest_xml(&manifest);

    for (part, bytes) in [
        ("[Content_Types].xml", content_types_xml.into_bytes()),
        ("word/_rels/document.xml.rels", doc_rels_xml.into_bytes()),
        ("word/document.xml", doc_xml.into_bytes()),
        (BONDSMITH_MANIFEST_PATH, manifest_xml.into_bytes()),
    ] {
        if !entry_bytes.contains_key(part) {
            entry_order.push(part.to_owned());
        }
        entry_bytes.insert(part.to_owned(), bytes);
    }

    let mut cursor = Cursor::new(Vec::new());
    {
        let mut writer = ZipWriter::new(&mut cursor);
        for name in &entry_order {
            let Some(data) = entry_bytes.get(name) else {
                continue;
            };
            let method = match entry_methods.get(name).copied() {
                Some(CompressionMethod::Stored) => CompressionMethod::Stored,
                _ => CompressionMethod::Deflated,
            };
            let opts = SimpleFileOptions::default()
                .compression_method(method)
                .last_modified_time(DateTime::default())
                .unix_permissions(0o644);
            writer
                .start_file(name, opts)
                .map_err(|e| DocxPatchError::InvalidZip(format!("writing `{name}`: {e}")))?;
            writer
                .write_all(data)
                .map_err(|e| DocxPatchError::InvalidZip(format!("writing `{name}`: {e}")))?;
        }
        writer
            .finish()
            .map_err(|e| DocxPatchError::InvalidZip(e.to_string()))?;
    }

    Ok(DocxPatchResult {
        docx_bytes: cursor.into_inner(),
        outcomes,
        updated_media_paths,
        preserved_comments,
        preserved_existing_revisions,
    })
}

/// Reads all ZIP entries of an OOXML `.docx` archive into a deterministic `path -> bytes` map.
pub fn read_docx_archive_parts(docx: &[u8]) -> Result<BTreeMap<String, Vec<u8>>, DocxPatchError> {
    let mut archive = ZipArchive::new(Cursor::new(docx))
        .map_err(|e| DocxPatchError::InvalidZip(e.to_string()))?;
    let mut map = BTreeMap::new();
    for idx in 0..archive.len() {
        let mut f = archive
            .by_index(idx)
            .map_err(|e| DocxPatchError::InvalidZip(e.to_string()))?;
        let name = f
            .enclosed_name()
            .and_then(|p| p.to_str().map(|s| s.replace('\\', "/")))
            .ok_or_else(|| {
                DocxPatchError::InvalidZip(format!("unsafe or non-UTF8 ZIP entry at index {idx}"))
            })?;
        let mut buf = Vec::with_capacity(f.size().min(16 * 1024 * 1024) as usize);
        f.read_to_end(&mut buf)
            .map_err(|e| DocxPatchError::InvalidZip(format!("reading `{name}`: {e}")))?;
        map.insert(name, buf);
    }
    Ok(map)
}

/// Packs a deterministic `path -> bytes` map into a deflated OOXML `.docx` ZIP archive.
pub fn write_docx_archive_parts(
    parts: &BTreeMap<String, Vec<u8>>,
) -> Result<Vec<u8>, DocxPatchError> {
    let mut cursor = Cursor::new(Vec::new());
    {
        let mut zw = ZipWriter::new(&mut cursor);
        let opts = SimpleFileOptions::default()
            .compression_method(CompressionMethod::Deflated)
            .last_modified_time(DateTime::default())
            .unix_permissions(0o644);
        for (name, data) in parts {
            zw.start_file(name, opts)
                .map_err(|e| DocxPatchError::InvalidZip(format!("writing `{name}`: {e}")))?;
            zw.write_all(data)
                .map_err(|e| DocxPatchError::InvalidZip(format!("writing `{name}`: {e}")))?;
        }
        zw.finish()
            .map_err(|e| DocxPatchError::InvalidZip(e.to_string()))?;
    }
    Ok(cursor.into_inner())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_compound(label: &str, name: &str, yield_text: &str) -> CompoundExperimentalEntry {
        let mut entry = CompoundExperimentalEntry::new(label, name);
        entry.formula = Some("C13H12O".to_owned());
        entry.procedure = Some("Prepared via Suzuki cross-coupling in THF/H2O at 80 °C.".to_owned());
        entry.appearance_and_yield = Some(yield_text.to_owned());
        entry.nmr_1h = Some(Nmr1DSpec {
            frequency_mhz: 500.0,
            solvent: "CDCl3".to_owned(),
            proton_decoupled: false,
            peaks: vec![NmrPeakSpec {
                shift_ppm: 7.54,
                shift_range_ppm: None,
                multiplicity: Some("d".to_owned()),
                j_hz: vec![8.6],
                integral: Some(2.0),
                assignment: Some("H-2".to_owned()),
            }],
            raw_text: None,
        });
        entry.hrms = Some(HrmsSpec {
            method: "ESI-TOF".to_owned(),
            formula: "C13H13O".to_owned(),
            adduct: "[M + H]+".to_owned(),
            calculated_mz: 185.0961,
            found_mz: 185.0959,
        });
        entry
    }

    fn unzip_all(docx: &[u8]) -> BTreeMap<String, Vec<u8>> {
        let mut archive = ZipArchive::new(Cursor::new(docx)).expect("valid ZIP");
        let mut map = BTreeMap::new();
        for idx in 0..archive.len() {
            let mut f = archive.by_index(idx).expect("entry");
            let mut buf = Vec::new();
            f.read_to_end(&mut buf).expect("read");
            map.insert(f.name().expect("zip entry name").into_owned(), buf);
        }
        map
    }

    #[test]
    fn si_docx_embeds_png_and_svg_media_with_anchors_and_manifest_sha256() {
        let spec = ExperimentalDocxSpec {
            title: "Supporting Information".to_owned(),
            subtitle: None,
            general_methods: None,
            journal: ExperimentalDocxJournal::JacsAcs,
            compounds: vec![sample_compound(
                "4a",
                "4-Methoxy-1,1'-biphenyl",
                "White solid (165 mg, 90%)",
            )],
            include_hrms_summary_table: true,
        };
        let fake_png = b"\x89PNG\r\n\x1a\nstructure-v1".to_vec();
        let fake_svg = b"<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"100\" height=\"60\"/>".to_vec();
        let opts = ExperimentalDocxOptions {
            compound_ids: vec!["cmpd_001".to_owned()],
            figures: vec![
                DocxEmbeddedFigure::new(
                    "cmpd_001",
                    "structure",
                    DocxMediaFormat::Png,
                    fake_png.clone(),
                    140.0,
                    90.0,
                ),
                DocxEmbeddedFigure::new(
                    "cmpd_001",
                    "nmr_1h",
                    DocxMediaFormat::Svg,
                    fake_svg.clone(),
                    420.0,
                    180.0,
                ),
            ],
        };

        let docx = generate_experimental_docx_with_options(&spec, &opts).expect("docx with media");
        let parts = unzip_all(&docx);

        assert_eq!(parts["word/media/bs_cmpd_001_structure.png"], fake_png);
        assert_eq!(parts["word/media/bs_cmpd_001_nmr_1h.svg"], fake_svg);

        let ct = std::str::from_utf8(&parts["[Content_Types].xml"]).unwrap();
        assert!(ct.contains("Extension=\"png\" ContentType=\"image/png\""));
        assert!(ct.contains("Extension=\"svg\" ContentType=\"image/svg+xml\""));
        assert!(ct.contains("PartName=\"/customXml/bondsmith_manifest.xml\""));

        let rels = std::str::from_utf8(&parts["word/_rels/document.xml.rels"]).unwrap();
        assert!(rels.contains("Target=\"media/bs_cmpd_001_structure.png\""));
        assert!(rels.contains("Target=\"media/bs_cmpd_001_nmr_1h.svg\""));

        let doc_xml = std::str::from_utf8(&parts["word/document.xml"]).unwrap();
        assert!(doc_xml.contains("descr=\"bs:cmpd_001:structure\""));
        assert!(doc_xml.contains("descr=\"bs:cmpd_001:nmr_1h\""));
        assert!(doc_xml.contains("<w:bookmarkStart w:id=\"1\" w:name=\"bs_exp_cmpd_001\"/>"));

        let manifest_xml = std::str::from_utf8(&parts[BONDSMITH_MANIFEST_PATH]).unwrap();
        assert!(manifest_xml.contains("id=\"cmpd_001\""));
        assert!(manifest_xml.contains("bookmark=\"bs_exp_cmpd_001\""));
        assert!(manifest_xml.contains("xmlSha256=\""));
    }

    #[test]
    fn si_docx_patch_in_place_preserves_comments_track_changes_and_diffs_pi_edits() {
        let spec = ExperimentalDocxSpec {
            title: "Supporting Information".to_owned(),
            subtitle: None,
            general_methods: Some("All reactions were run under N2.".to_owned()),
            journal: ExperimentalDocxJournal::JacsAcs,
            compounds: vec![
                sample_compound("4a", "4-Methoxy-1,1'-biphenyl", "White solid (165 mg, 90%)"),
                sample_compound("4b", "4-Cyano-1,1'-biphenyl", "Pale needles (150 mg, 84%)"),
            ],
            include_hrms_summary_table: false,
        };
        let opts = ExperimentalDocxOptions {
            compound_ids: vec!["cmpd_001".to_owned(), "cmpd_002".to_owned()],
            figures: vec![DocxEmbeddedFigure::new(
                "cmpd_001",
                "structure",
                DocxMediaFormat::Png,
                b"\x89PNG\r\n\x1a\nold-fig".to_vec(),
                120.0,
                80.0,
            )],
        };
        let base_docx = generate_experimental_docx_with_options(&spec, &opts).unwrap();
        let mut parts = unzip_all(&base_docx);

        // Simulate co-author editing the .docx in Word:
        // 1. Add `word/comments.xml` + inline comment + co-author `<w:ins>` & `<w:del>` outside blocks.
        let comments_xml = concat!(
            "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n",
            "<w:comments xmlns:w=\"http://schemas.openxmlformats.org/wordprocessingml/2006/main\">",
            "<w:comment w:id=\"7\" w:author=\"Prof. Lee\" w:date=\"2026-03-10T12:00:00Z\">",
            "<w:p><w:r><w:t>Verify glovebox moisture level.</w:t></w:r></w:p>",
            "</w:comment></w:comments>\n",
        );
        parts.insert("word/comments.xml".to_owned(), comments_xml.as_bytes().to_vec());

        let mut doc_xml = String::from_utf8(parts["word/document.xml"].clone()).unwrap();
        let coauthor_para = concat!(
            "<w:p>",
            "<w:commentRangeStart w:id=\"7\"/>",
            "<w:r><w:t>Co-author mechanistic note: </w:t></w:r>",
            "<w:del w:id=\"41\" w:author=\"Dr. Coauthor\" w:date=\"2026-03-09T09:00:00Z\"><w:r><w:delText>room temp</w:delText></w:r></w:del>",
            "<w:ins w:id=\"42\" w:author=\"Dr. Coauthor\" w:date=\"2026-03-09T09:00:00Z\"><w:r><w:t>80 °C oil bath</w:t></w:r></w:ins>",
            "<w:commentRangeEnd w:id=\"7\"/><w:r><w:commentReference w:id=\"7\"/></w:r>",
            "</w:p>\n",
        );
        let insert_note_pos = doc_xml.find("<w:sectPr").unwrap();
        doc_xml.insert_str(insert_note_pos, coauthor_para);

        // 2. PI directly edits text INSIDE `bs_exp_cmpd_002` (changing "Pale needles" -> "Colorless plates, recrystallized from EtOH")
        //    while leaving `bs_exp_cmpd_001` untouched!
        doc_xml = doc_xml.replace(
            "Pale needles (150 mg, 84%)",
            "Colorless plates, recrystallized from EtOH (150 mg, 84%)",
        );
        parts.insert("word/document.xml".to_owned(), doc_xml.into_bytes());

        // Re-pack the co-author/PI-edited `.docx`.
        let edited_docx = {
            let mut cur = Cursor::new(Vec::new());
            let mut zw = ZipWriter::new(&mut cur);
            let zopts = SimpleFileOptions::default()
                .compression_method(CompressionMethod::Deflated)
                .last_modified_time(DateTime::default());
            for (name, data) in &parts {
                zw.start_file(name, zopts).unwrap();
                zw.write_all(data).unwrap();
            }
            zw.finish().unwrap();
            cur.into_inner()
        };

        // Now BondSmith renumbers `4a` -> `5a` & `4b` -> `5b`, updates cmpd_001 figure, and updates yields!
        let mut patch_1 = DocxCompoundPatch::new(
            "cmpd_001",
            sample_compound("5a", "4-Methoxy-1,1'-biphenyl", "White solid (170 mg, 92%)"),
        );
        let new_fig_bytes = b"\x89PNG\r\n\x1a\nnew-structure-5a".to_vec();
        patch_1.figures.push(DocxEmbeddedFigure::new(
            "cmpd_001",
            "structure",
            DocxMediaFormat::Png,
            new_fig_bytes.clone(),
            135.0,
            88.0,
        ));
        let patch_2 = DocxCompoundPatch::new(
            "cmpd_002",
            sample_compound("5b", "4-Cyano-1,1'-biphenyl", "Pale needles (155 mg, 87%)"),
        );

        let patched = patch_docx_in_place(&edited_docx, &[patch_1, patch_2]).expect("patch");
        assert!(patched.preserved_comments);
        assert_eq!(patched.preserved_existing_revisions, 2);
        assert_eq!(
            patched.outcomes["cmpd_001"],
            DocxBlockPatchOutcome::CleanReplaced
        );
        assert_eq!(
            patched.outcomes["cmpd_002"],
            DocxBlockPatchOutcome::TrackChangesDiffEmitted
        );

        let out_parts = unzip_all(&patched.docx_bytes);
        // 100% preservation of `word/comments.xml` and updated `word/media/`.
        assert_eq!(
            std::str::from_utf8(&out_parts["word/comments.xml"]).unwrap(),
            comments_xml
        );
        assert_eq!(
            out_parts["word/media/bs_cmpd_001_structure.png"],
            new_fig_bytes
        );

        let out_doc = std::str::from_utf8(&out_parts["word/document.xml"]).unwrap();
        // Co-author revisions and comments preserved verbatim:
        assert!(out_doc.contains(coauthor_para.trim()));
        // Untouched cmpd_001 cleanly replaced (`5a`, `170 mg, 92%`, no `<w:del>` in cmpd_001):
        let bm1 = find_compound_bookmark(out_doc, "bs_exp_cmpd_001").unwrap();
        assert!(bm1.inner_xml.contains("5a"));
        assert!(bm1.inner_xml.contains("170 mg, 92%"));
        assert_eq!(count_xml_elements(&bm1.inner_xml, "<w:del"), 0);

        // PI-edited cmpd_002 preserved PI prose in `<w:del w:author="BondSmith">` and emitted `<w:ins w:author="BondSmith">`:
        let bm2 = find_compound_bookmark(out_doc, "bs_exp_cmpd_002").unwrap();
        assert!(bm2.inner_xml.contains("w:author=\"BondSmith\""));
        assert!(bm2.inner_xml.contains("<w:del "));
        assert!(bm2.inner_xml.contains("<w:delText"));
        assert!(bm2.inner_xml.contains("recrystallized from EtOH"));
        assert!(bm2.inner_xml.contains("<w:ins "));
        assert!(bm2.inner_xml.contains("5b"));
        assert!(bm2.inner_xml.contains("87%"));
    }
}
