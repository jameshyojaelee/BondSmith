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

use std::fmt::Write as _;
use std::io::{Cursor, Write as _};

use serde::{Deserialize, Serialize};
use zip::write::SimpleFileOptions;
use zip::{CompressionMethod, DateTime, ZipWriter};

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
// Public generator entry point
// =================================================================================================

/// Generates a pure-Rust Microsoft Word `.docx` (OOXML) Supporting Information package in memory.
///
/// Produces deterministic ZIP bytes containing `[Content_Types].xml`, `_rels/.rels`,
/// `word/_rels/document.xml.rels`, `word/document.xml`, and `word/styles.xml`.
pub fn generate_experimental_docx(doc: &ExperimentalDocxSpec) -> Result<Vec<u8>, String> {
    validate_spec(doc)?;

    let content_types_xml = build_content_types_xml();
    let root_rels_xml = build_root_rels_xml();
    let doc_rels_xml = build_document_rels_xml();
    let styles_xml = build_styles_xml(doc.journal);
    let document_xml = build_document_xml(doc);

    let mut cursor = Cursor::new(Vec::new());
    {
        let mut writer = ZipWriter::new(&mut cursor);
        let options = SimpleFileOptions::default()
            .compression_method(CompressionMethod::Deflated)
            .last_modified_time(DateTime::default())
            .unix_permissions(0o644);

        let entries: [(&str, &str); 5] = [
            ("[Content_Types].xml", &content_types_xml),
            ("_rels/.rels", &root_rels_xml),
            ("word/_rels/document.xml.rels", &doc_rels_xml),
            ("word/document.xml", &document_xml),
            ("word/styles.xml", &styles_xml),
        ];

        for (path, xml) in entries {
            writer
                .start_file(path, options)
                .map_err(|e| format!("failed to start DOCX ZIP entry `{path}`: {e}"))?;
            writer
                .write_all(xml.as_bytes())
                .map_err(|e| format!("failed to write DOCX ZIP entry `{path}`: {e}"))?;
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
        let prefix = format!("compounds[{idx}]");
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

fn build_content_types_xml() -> String {
    concat!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n",
        "<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\">\n",
        "  <Default Extension=\"rels\" ContentType=\"application/vnd.openxmlformats-package.relationships+xml\"/>\n",
        "  <Default Extension=\"xml\" ContentType=\"application/xml\"/>\n",
        "  <Override PartName=\"/word/document.xml\" ContentType=\"application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml\"/>\n",
        "  <Override PartName=\"/word/styles.xml\" ContentType=\"application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml\"/>\n",
        "</Types>\n",
    )
    .to_owned()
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

fn build_document_rels_xml() -> String {
    concat!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n",
        "<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\">\n",
        "  <Relationship Id=\"rId1\" Type=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles\" Target=\"styles.xml\"/>\n",
        "</Relationships>\n",
    )
    .to_owned()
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

fn build_document_xml(doc: &ExperimentalDocxSpec) -> String {
    let mut out = String::with_capacity(4096);
    out.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n");
    out.push_str("<w:document xmlns:w=\"http://schemas.openxmlformats.org/wordprocessingml/2006/main\">\n");
    out.push_str("<w:body>\n");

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

    // 3. Compound experimental procedures & characterization data.
    if !doc.compounds.is_empty() {
        write_paragraph(&mut out, Some("SectionHeading"), |p| {
            write_run(
                p,
                "Experimental Procedures and Characterization Data",
                RunStyle::BOLD,
            );
        });
        for cmpd in &doc.compounds {
            write_compound_section(&mut out, cmpd, doc.journal);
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
    out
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
