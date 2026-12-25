//! One-click multi-page Supporting Information (SI) compiler: strict **PDF 1.4** via `krilla` with
//! every glyph outlined from the bundled fonts (no font objects in the file).
//!
//! Page order: title block + table of contents (`S1`…), optional HRMS summary table, the
//! experimental section, then one full-page plate per spectrum.
//!
//! The document is planned completely before anything is drawn, so table-of-contents page numbers
//! come from the final page positions. The [`SiJournalPreset`] dimensions are BondSmith layouts
//! sized for each journal family's usual paper format; they are not official publisher templates.

use std::collections::HashMap;
use std::num::NonZeroU32;

use chem_layout::{
    DisplayLine, DisplayPolygon, DisplayScene, DisplayVectorPath, FontRegistry, GlyphOutline,
    LayoutOptions, LineCap, PathVerb, RichTextStyle, VectorPathLayer, compile_scene,
    shape_rich_text_with_options,
};
use chem_model::{JournalStyle, RichRun, RichText, SceneGraph, TextAlign, TextScript};
use krilla::action::{Action, LinkAction};
use krilla::annotation::{Annotation, LinkAnnotation, Target};
use krilla::destination::XyzDestination;
use krilla::geom::{PathBuilder, Point, Rect, Size, Transform};
use krilla::metadata::Metadata;
use krilla::page::{NumberingStyle, PageLabel, PageSettings};
use krilla::paint::LineCap as KrillaLineCap;
use krilla::surface::Surface;
use resvg::usvg::roxmltree;

use crate::RenderError;
use crate::spectrum::{SpectrumExportSpec, render_spectrum_svg};
use crate::spectrum2d::{
    BACKGROUND_GROUP_ID, COLOR_AXIS, COLOR_MUTED, DrawOp, LabelOp, PathOp, RectOp, ShapeFn,
    Spectrum2DExportSpec, Subpath, acquisition_text, build_groups, chem_text, concat,
    describe_spectrum_2d, draw_op_pdf, fill_builder, fill_outlines, finish_pdf_1_4, new_pdf_1_4,
    normalize_scripts, nucleus_text, stroke_builder,
};

const COLOR_INK: u32 = 0x0000_00FF;
const COLOR_RULE: u32 = 0x9CA3_AFFF;
/// Baseline-to-baseline distance as a multiple of the font size.
const LEADING: f64 = 1.32;
const SMALL_PT: f64 = 8.0;

/// Page format, typography scale and running-title wording of the compiled document.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum SiJournalPreset {
    #[default]
    JacsAcs,
    OrgLett,
    AngewWiley,
    Rsc,
    NatureChem,
}

/// One compound of a [`SupportingInfoDocument`]. Empty strings, empty scenes and `None` values are
/// omitted from the output.
#[derive(Clone, Debug)]
pub struct SiCompoundEntry {
    /// Manuscript compound number (`"1a"`).
    pub code: String,
    pub name: String,
    pub scene: SceneGraph,
    pub style: JournalStyle,
    /// Molecular formula (`"C9H8O4"`); digits are typeset as subscripts.
    pub formula: String,
    pub hrms_calcd: Option<f64>,
    pub hrms_found: Option<f64>,
    /// Melting point or range in °C (`"134–136"`).
    pub mp_c: Option<String>,
    /// TLC retention factor with eluent (`"0.35 (4:1 hexanes/EtOAc)"`).
    pub rf: Option<String>,
    /// IR bands in cm⁻¹ (`"3050, 1745, 1690"`).
    pub ir_cm1: Option<String>,
    /// Experimental text; accepts [`RichText::from_markup`] inline markup and `\n` line breaks.
    pub experimental_paragraph: String,
    pub spectra_1d: Vec<SpectrumExportSpec>,
    pub spectra_2d: Vec<Spectrum2DExportSpec>,
}

/// Complete input of [`compile_supporting_info_pdf`].
#[derive(Clone, Debug)]
pub struct SupportingInfoDocument {
    /// Accepts [`RichText::from_markup`] inline markup.
    pub manuscript_title: String,
    /// One name per entry, with optional markers (`"Jane Doe^{a}*"`).
    pub authors: Vec<String>,
    pub journal: SiJournalPreset,
    pub include_toc: bool,
    pub include_hrms_summary_table: bool,
    pub compounds: Vec<SiCompoundEntry>,
}

/// Optional settings for [`compile_supporting_info_pdf_with_options`], including strict DOI-only
/// archival footer links (`ADV-2`/`ADV-3` link-rot & DLP guardrail), stamped assigned plate
/// structures, and automatic external 1D-on-2D margin docking.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SiPdfOptions {
    /// Optional persistent archival DOI URL printed and linked in the SI footer.
    ///
    /// Strictly validated by [`validate_si_doi_url`]: only canonical `https://doi.org/10....`
    /// (including Zenodo `10.5281/zenodo...` and OSF `10.17605/OSF.IO/...`),
    /// `https://dx.doi.org/10....`, `https://zenodo.org/doi/10.5281/zenodo.<id>`, or
    /// `https://osf.io/doi/10.17605/OSF.IO/<id>` URLs without query strings, fragments, userinfo,
    /// or private/arbitrary hosts are accepted.
    pub doi_url: Option<String>,
    /// Render assigned atom numbers (`SceneAtom::atom_number`), CIP descriptors, and assignment
    /// badges on the stamped chemical structure of every 1D and 2D spectrum plate (default `true`).
    pub stamp_assigned_structures: bool,
    /// Automatically dock matching compound high-res 1D spectra onto 2D F2/F1 projection margins
    /// whenever a [`Spectrum2DExportSpec`] leaves `f2_projection` or `f1_projection` unset
    /// (default `true`).
    pub auto_dock_external_1d_projections: bool,
}

impl Default for SiPdfOptions {
    fn default() -> Self {
        Self {
            doi_url: None,
            stamp_assigned_structures: true,
            auto_dock_external_1d_projections: true,
        }
    }
}

/// Strictly validates an opt-in Supporting Information repository link against `ADV-2` (link-rot)
/// and `ADV-3` (DLP exfiltration via query/fragment/private/arbitrary hosts).
///
/// Permits ONLY HTTPS persistent DOI URIs:
/// - `https://doi.org/10.<4..=9 digits>/<suffix>` (covers Crossref, DataCite, Zenodo, and OSF DOIs)
/// - `https://dx.doi.org/10.<4..=9 digits>/<suffix>`
/// - `https://zenodo.org/doi/10.5281/zenodo.<digits>`
/// - `https://osf.io/doi/10.17605/OSF.IO/<alnum>`
pub fn validate_si_doi_url(raw_url: &str) -> Result<String, RenderError> {
    let url = raw_url.trim();
    if url.is_empty() {
        return Err(RenderError::Pdf("SI DOI URL must not be empty".to_owned()));
    }
    if url.len() > 160 {
        return Err(RenderError::Pdf(
            "SI DOI URL exceeds 160-character DLP safety bound".to_owned(),
        ));
    }
    if url.chars().any(|c| c.is_control() || c.is_whitespace()) {
        return Err(RenderError::Pdf(
            "SI DOI URL must not contain whitespace or control characters".to_owned(),
        ));
    }
    for forbidden in ['?', '#', '@', '\\'] {
        if url.contains(forbidden) {
            return Err(RenderError::Pdf(format!(
                "SI DOI URL rejected (`{forbidden}` forbidden by ADV-3 DLP guardrail)"
            )));
        }
    }
    if url.contains("..") {
        return Err(RenderError::Pdf(
            "SI DOI URL must not contain `..` path traversal segments".to_owned(),
        ));
    }
    let Some(rest) = url.strip_prefix("https://") else {
        return Err(RenderError::Pdf(
            "SI DOI URL must use `https://` (non-HTTPS or non-DOI scheme rejected)".to_owned(),
        ));
    };
    let Some((host, path)) = rest.split_once('/') else {
        return Err(RenderError::Pdf(
            "SI DOI URL is missing a DOI path".to_owned(),
        ));
    };
    if host.contains(':') {
        return Err(RenderError::Pdf(
            "SI DOI URL must not specify a custom port".to_owned(),
        ));
    }

    let validate_standard_doi = |doi: &str| -> Result<(), RenderError> {
        let Some(after_10) = doi.strip_prefix("10.") else {
            return Err(RenderError::Pdf(
                "DOI path must begin with `10.<registrant>/`".to_owned(),
            ));
        };
        let Some((registrant, suffix)) = after_10.split_once('/') else {
            return Err(RenderError::Pdf(
                "DOI path is missing `/` after registrant prefix".to_owned(),
            ));
        };
        if !(4..=9).contains(&registrant.len())
            || !registrant.bytes().all(|b| b.is_ascii_digit())
        {
            return Err(RenderError::Pdf(format!(
                "invalid DOI registrant code `10.{registrant}` (expected 4-9 digits)"
            )));
        }
        if suffix.is_empty()
            || suffix.len() > 96
            || suffix.starts_with('/')
            || suffix.ends_with('/')
            || suffix.contains("//")
            || !suffix.bytes().all(|b| {
                b.is_ascii_alphanumeric()
                    || matches!(b, b'.' | b'_' | b'-' | b';' | b'(' | b')' | b'/')
            })
        {
            return Err(RenderError::Pdf(format!(
                "invalid or unsafe DOI suffix `{suffix}`"
            )));
        }
        Ok(())
    };

    match host.to_ascii_lowercase().as_str() {
        "doi.org" | "dx.doi.org" => {
            validate_standard_doi(path)?;
        }
        "zenodo.org" => {
            let Some(rec_id) = path.strip_prefix("doi/10.5281/zenodo.") else {
                return Err(RenderError::Pdf(
                    "zenodo.org URL must use canonical DOI path `https://zenodo.org/doi/10.5281/zenodo.<id>`"
                        .to_owned(),
                ));
            };
            if rec_id.is_empty()
                || rec_id.len() > 24
                || !rec_id.bytes().all(|b| b.is_ascii_digit())
            {
                return Err(RenderError::Pdf(
                    "invalid Zenodo DOI record identifier".to_owned(),
                ));
            }
        }
        "osf.io" => {
            let lower_path = path.to_ascii_lowercase();
            let Some(osf_id) = lower_path.strip_prefix("doi/10.17605/osf.io/") else {
                return Err(RenderError::Pdf(
                    "osf.io URL must use canonical DOI path `https://osf.io/doi/10.17605/OSF.IO/<id>` (or `https://doi.org/10.17605/OSF.IO/<id>`)"
                        .to_owned(),
                ));
            };
            if !(4..=24).contains(&osf_id.len())
                || !osf_id.bytes().all(|b| b.is_ascii_alphanumeric())
            {
                return Err(RenderError::Pdf(
                    "invalid OSF DOI identifier".to_owned(),
                ));
            }
        }
        other => {
            return Err(RenderError::Pdf(format!(
                "arbitrary or private host `{other}` rejected by ADV-2/ADV-3 DOI-only policy"
            )));
        }
    }

    Ok(url.to_owned())
}

// -------------------------------------------------------------------------------------------------
// Page geometry.
// -------------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct PageStyle {
    /// Portrait paper size.
    paper: (f64, f64),
    margin_x: f64,
    margin_top: f64,
    margin_bottom: f64,
    title_pt: f64,
    heading_pt: f64,
    body_pt: f64,
    running_label: &'static str,
    page_number_align: TextAlign,
}

impl SiJournalPreset {
    const fn page_style(self) -> PageStyle {
        const LETTER: (f64, f64) = (612.0, 792.0);
        const A4: (f64, f64) = (595.28, 841.89);
        let base = PageStyle {
            paper: LETTER,
            margin_x: 60.0,
            margin_top: 60.0,
            margin_bottom: 56.0,
            title_pt: 16.0,
            heading_pt: 12.5,
            body_pt: 10.0,
            running_label: "Supporting Information",
            page_number_align: TextAlign::Center,
        };
        match self {
            Self::JacsAcs => base,
            Self::OrgLett => PageStyle {
                margin_x: 54.0,
                title_pt: 15.0,
                heading_pt: 12.0,
                body_pt: 9.5,
                ..base
            },
            Self::AngewWiley => PageStyle {
                paper: A4,
                margin_x: 56.7,
                heading_pt: 12.0,
                body_pt: 9.5,
                page_number_align: TextAlign::Right,
                ..base
            },
            Self::Rsc => PageStyle {
                paper: A4,
                margin_x: 51.0,
                title_pt: 15.0,
                heading_pt: 12.0,
                body_pt: 9.0,
                running_label: "Electronic Supplementary Information",
                ..base
            },
            Self::NatureChem => PageStyle {
                paper: A4,
                margin_x: 62.0,
                margin_top: 64.0,
                title_pt: 17.0,
                running_label: "Supplementary Information",
                page_number_align: TextAlign::Right,
                ..base
            },
        }
    }
}

/// Usable area of one page in `pt`, y-down.
#[derive(Clone, Copy, Debug)]
struct PageBox {
    page_w: f64,
    page_h: f64,
    left: f64,
    right: f64,
    top: f64,
    bottom: f64,
}

impl PageStyle {
    fn page_box(&self, landscape: bool) -> PageBox {
        let (page_w, page_h) = if landscape {
            (self.paper.1, self.paper.0)
        } else {
            self.paper
        };
        PageBox {
            page_w,
            page_h,
            left: self.margin_x,
            right: page_w - self.margin_x,
            top: self.margin_top,
            bottom: page_h - self.margin_bottom,
        }
    }
}

impl PageBox {
    fn width(&self) -> f64 {
        self.right - self.left
    }
}

// -------------------------------------------------------------------------------------------------
// Planned pages.
// -------------------------------------------------------------------------------------------------

#[derive(Clone, Debug)]
enum PageOp {
    Draw(DrawOp),
    /// Spectrum plot positioned with its own local origin at `(x, y)`.
    Plot {
        ops: Vec<DrawOp>,
        x: f64,
        y: f64,
    },
    /// Structure of compound `compound` with its top-left corner at `(x, y)`.
    Structure {
        compound: usize,
        x: f64,
        y: f64,
        scale: f64,
        plate_assigned: bool,
    },
}

#[derive(Clone, Debug, Default)]
struct PlannedPage {
    landscape: bool,
    ops: Vec<PageOp>,
    /// Plate caption printed in front of the page number.
    caption: Option<RichText>,
    /// Internal links as `([x0, y0, x1, y1], target page index)`.
    links: Vec<([f64; 4], usize)>,
}

#[derive(Clone, Debug)]
struct TocEntry {
    text: RichText,
    level: u8,
    page: usize,
}

#[derive(Clone, Debug)]
struct PlannedDocument {
    pages: Vec<PlannedPage>,
    /// Table-of-contents rows with final zero-based page indices.
    #[cfg_attr(not(test), allow(dead_code))]
    toc: Vec<TocEntry>,
}

#[derive(Clone, Copy, Debug)]
struct LineStyle {
    size: f64,
    bold: bool,
    align: TextAlign,
    color: u32,
}

impl LineStyle {
    const fn body(size: f64) -> Self {
        Self {
            size,
            bold: false,
            align: TextAlign::Left,
            color: COLOR_INK,
        }
    }

    const fn bold(size: f64) -> Self {
        Self {
            bold: true,
            ..Self::body(size)
        }
    }

    const fn centered(self) -> Self {
        Self {
            align: TextAlign::Center,
            ..self
        }
    }

    fn leading(self) -> f64 {
        self.size * LEADING
    }

    /// Label whose line box starts at `y`.
    fn line(self, x: f64, y: f64, text: RichText) -> PageOp {
        PageOp::Draw(DrawOp::Label(LabelOp {
            x,
            y: y + self.size,
            text,
            size_pt: self.size,
            bold: self.bold,
            align: self.align,
            color_rgba: self.color,
            vertical: false,
        }))
    }
}

fn rule(x0: f64, x1: f64, y: f64, color: u32, width: f64) -> PageOp {
    PageOp::Draw(DrawOp::Path(PathOp::polyline(
        vec![(x0, y), (x1, y)],
        color,
        width,
    )))
}

/// Top-to-bottom writer that opens a new portrait page whenever the current one is full.
#[derive(Debug)]
struct Flow {
    area: PageBox,
    pages: Vec<PlannedPage>,
    y: f64,
}

impl Flow {
    fn new(style: &PageStyle) -> Self {
        let area = style.page_box(false);
        Self {
            area,
            pages: vec![PlannedPage::default()],
            y: area.top,
        }
    }

    fn page_index(&self) -> usize {
        self.pages.len() - 1
    }

    fn at_top(&self) -> bool {
        self.y <= self.area.top + 1e-6
    }

    fn room(&self) -> f64 {
        self.area.bottom - self.y
    }

    fn push(&mut self, op: PageOp) {
        if let Some(page) = self.pages.last_mut() {
            page.ops.push(op);
        }
    }

    fn break_page(&mut self) {
        self.pages.push(PlannedPage::default());
        self.y = self.area.top;
    }

    /// Starts a new page unless `height` still fits (or the page is empty anyway).
    fn reserve(&mut self, height: f64) {
        if height > self.room() + 1e-6 && !self.at_top() {
            self.break_page();
        }
    }

    fn gap(&mut self, height: f64) {
        if !self.at_top() {
            self.y += height;
        }
    }

    /// Writes wrapped lines across as many pages as needed without leaving a single first or
    /// last line stranded on its own page.
    fn lines(&mut self, lines: Vec<RichText>, style: LineStyle) {
        let x = match style.align {
            TextAlign::Left => self.area.left,
            TextAlign::Center => 0.5 * (self.area.left + self.area.right),
            TextAlign::Right => self.area.right,
        };
        let mut left = lines.len();
        let mut lines = lines.into_iter();
        while left > 0 {
            let fits = ((self.room() + 1e-6) / style.leading()).floor().max(0.0) as usize;
            let mut take = left.min(fits);
            if take < left {
                if left - take == 1 && take > 2 {
                    take -= 1;
                }
                if take < 2 && !self.at_top() {
                    self.break_page();
                    continue;
                }
                take = take.max(1);
            }
            for text in lines.by_ref().take(take) {
                let y = self.y;
                self.push(style.line(x, y, text));
                self.y += style.leading();
            }
            left -= take;
            if left > 0 {
                self.break_page();
            }
        }
    }
}

// -------------------------------------------------------------------------------------------------
// Text measurement and line breaking.
// -------------------------------------------------------------------------------------------------

type StyledChar = (char, usize);

struct Typesetter<'s, 'f> {
    shape: &'s mut ShapeFn<'f>,
    widths: HashMap<String, f64>,
}

/// Rebuilds rich text from characters tagged with the index of the run that styles them.
fn collect_runs(chars: &[StyledChar], runs: &[RichRun]) -> RichText {
    RichText {
        runs: chars
            .chunk_by(|a, b| a.1 == b.1)
            .map(|group| RichRun {
                text: group.iter().map(|c| c.0).collect(),
                ..runs[group[0].1].clone()
            })
            .collect(),
    }
}

fn is_breaking_space(c: char) -> bool {
    c.is_whitespace() && !matches!(c, '\n' | '\u{a0}' | '\u{202f}' | '\u{2007}')
}

/// Splits a long unspaced word (systematic names, solvent mixtures) after hyphens, slashes,
/// commas and closing brackets that sit between two word characters.
fn split_long_word(word: &[StyledChar]) -> Vec<&[StyledChar]> {
    let mut pieces = Vec::new();
    let mut start = 0;
    for i in 1..word.len().saturating_sub(1) {
        let (prev, ch, next) = (word[i - 1].0, word[i].0, word[i + 1].0);
        let breakable = matches!(ch, '-' | '‐' | '–' | '/' | ',' | ')' | ']' | '}');
        let joined = |c: char| c.is_alphanumeric() || matches!(c, '(' | ')' | '[' | ']' | '{' | '}');
        if breakable && joined(prev) && joined(next) && i + 1 - start >= 2 {
            pieces.push(&word[start..=i]);
            start = i + 1;
        }
    }
    pieces.push(&word[start..]);
    pieces
}

/// Line under construction for [`Typesetter::wrap`].
#[derive(Default)]
struct OpenLine {
    chars: Vec<StyledChar>,
    width: f64,
}

impl Typesetter<'_, '_> {
    /// Advance width in `pt`, memoized per text, size and style.
    fn width(&mut self, text: &RichText, size: f64, bold: bool) -> f64 {
        let mut key = format!("{:x}{bold}", size.to_bits());
        for run in &text.runs {
            let script = match run.script {
                TextScript::Normal => 'n',
                TextScript::Sub => 'b',
                TextScript::Super => 'p',
            };
            key.push('\u{1}');
            key.push(if run.bold { 'B' } else { '.' });
            key.push(if run.italic { 'I' } else { '.' });
            key.push(script);
            key.push_str(&run.text);
        }
        if let Some(&w) = self.widths.get(&key) {
            return w;
        }
        let mut style = RichTextStyle::arimo(size);
        style.force_bold = bold;
        let shaped = (self.shape)(text, &style, false);
        let w = if shaped.cap_box.is_empty() {
            0.0
        } else {
            shaped.cap_box.max_x - shaped.cap_box.min_x
        };
        self.widths.insert(key, w);
        w
    }

    /// Greedy line breaking at spaces, then inside long words, then between characters.
    fn wrap(&mut self, text: &RichText, style: LineStyle, max_width: f64) -> Vec<RichText> {
        let text = normalize_scripts(text);
        let runs = &text.runs;
        let chars: Vec<StyledChar> = runs
            .iter()
            .enumerate()
            .flat_map(|(i, r)| r.text.chars().map(move |c| (c, i)))
            .collect();

        let mut out: Vec<RichText> = Vec::new();
        let mut line = OpenLine::default();
        let mut space: Option<StyledChar> = None;
        let mut i = 0;
        while i < chars.len() {
            let ch = chars[i].0;
            if ch == '\n' {
                out.push(collect_runs(&line.chars, runs));
                line = OpenLine::default();
                space = None;
                i += 1;
                continue;
            }
            if is_breaking_space(ch) {
                space = Some((' ', chars[i].1));
                i += 1;
                continue;
            }
            let end = chars[i..]
                .iter()
                .position(|c| c.0 == '\n' || is_breaking_space(c.0))
                .map_or(chars.len(), |n| i + n);
            let word = &chars[i..end];
            i = end;

            let word_w = self.width(&collect_runs(word, runs), style.size, style.bold);
            let pieces = if word_w > 0.4 * max_width {
                split_long_word(word)
            } else {
                vec![word]
            };
            for piece in pieces {
                let lead = space.take().filter(|_| !line.chars.is_empty());
                self.place(piece, lead, runs, style, max_width, &mut line, &mut out);
            }
        }
        if !line.chars.is_empty() {
            out.push(collect_runs(&line.chars, runs));
        }
        out
    }

    #[allow(clippy::too_many_arguments)]
    fn place(
        &mut self,
        piece: &[StyledChar],
        lead: Option<StyledChar>,
        runs: &[RichRun],
        style: LineStyle,
        max_width: f64,
        line: &mut OpenLine,
        out: &mut Vec<RichText>,
    ) {
        let lead_w = lead.map_or(0.0, |s| {
            self.width(&collect_runs(&[s], runs), style.size, style.bold)
        });
        let w = self.width(&collect_runs(piece, runs), style.size, style.bold);
        if line.width + lead_w + w <= max_width {
            line.chars.extend(lead);
            line.chars.extend_from_slice(piece);
            line.width += lead_w + w;
            return;
        }
        if !line.chars.is_empty() {
            out.push(collect_runs(&std::mem::take(line).chars, runs));
        }
        if w <= max_width || piece.len() == 1 {
            line.chars.extend_from_slice(piece);
            line.width = w;
            return;
        }
        for ch in piece {
            self.place(&[*ch], None, runs, style, max_width, line, out);
        }
    }

    /// Shortens `text` with an ellipsis so it fits on one line.
    fn fit_line(&mut self, text: &RichText, style: LineStyle, max_width: f64) -> RichText {
        let mut text = normalize_scripts(text);
        for run in &mut text.runs {
            run.text = run.text.replace('\n', " ");
        }
        if self.width(&text, style.size, style.bold) <= max_width {
            return text;
        }
        let chars: Vec<StyledChar> = text
            .runs
            .iter()
            .enumerate()
            .flat_map(|(i, r)| r.text.chars().map(move |c| (c, i)))
            .collect();
        let cut = |n: usize| -> RichText {
            let mut kept = collect_runs(&chars[..n], &text.runs);
            if let Some(last) = kept.runs.last_mut() {
                last.text.truncate(last.text.trim_end().len());
            }
            kept.runs.push(RichRun::plain("…"));
            kept
        };
        let (mut lo, mut hi) = (0, chars.len());
        while lo + 1 < hi {
            let mid = usize::midpoint(lo, hi);
            if self.width(&cut(mid), style.size, style.bold) <= max_width {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        cut(lo)
    }

    /// Wraps to at most `max_lines`, ending the last kept line with an ellipsis if text remains.
    fn wrap_clamped(
        &mut self,
        text: &RichText,
        style: LineStyle,
        max_width: f64,
        max_lines: usize,
    ) -> Vec<RichText> {
        let mut text = text.clone();
        for run in &mut text.runs {
            run.text = run.text.replace('\n', " ");
        }
        let mut lines = self.wrap(&text, style, max_width);
        if lines.len() > max_lines {
            // Two consecutive greedy lines never fit on one, so `fit_line` adds the ellipsis.
            let rest = lines.split_off(max_lines - 1);
            let joined = concat([rest[0].clone(), RichText::plain(" "), rest[1].clone()]);
            lines.push(self.fit_line(&joined, style, max_width));
        }
        lines
    }
}

// -------------------------------------------------------------------------------------------------
// Content helpers.
// -------------------------------------------------------------------------------------------------

fn styled(text: &str, bold: bool, italic: bool) -> RichText {
    RichText {
        runs: vec![RichRun {
            bold,
            italic,
            ..RichRun::plain(text)
        }],
    }
}

/// Molecular formula with subscript counts and a superscript trailing charge.
fn formula_text(formula: &str) -> RichText {
    let formula = formula.trim();
    match formula.strip_suffix(['+', '-', '−', '⁺', '⁻']) {
        Some(body) if !body.is_empty() => {
            let charge = if formula.ends_with(['+', '⁺']) { "+" } else { "−" };
            concat([
                chem_text(body),
                RichText {
                    runs: vec![RichRun {
                        script: TextScript::Super,
                        ..RichRun::plain(charge)
                    }],
                },
            ])
        }
        _ => chem_text(formula),
    }
}

/// Signed mass error `(found - calcd) / calcd x 10^6`.
fn mass_error_ppm(calcd: Option<f64>, found: Option<f64>) -> Option<f64> {
    let (calcd, found) = (calcd?, found?);
    let ppm = (found - calcd) / calcd * 1e6;
    (calcd > 0.0 && found > 0.0 && ppm.is_finite()).then_some(ppm)
}

fn format_mass(value: Option<f64>) -> Option<String> {
    value
        .filter(|v| v.is_finite() && *v > 0.0)
        .map(|v| format!("{v:.4}"))
}

fn format_ppm_error(ppm: f64) -> String {
    let magnitude = format!("{:.1}", ppm.abs());
    if magnitude == "0.0" {
        magnitude
    } else if ppm < 0.0 {
        format!("−{magnitude}")
    } else {
        format!("+{magnitude}")
    }
}

/// Compound number centered under its structure, shifted inwards where it would cross a margin.
fn structure_code_label(
    ts: &mut Typesetter<'_, '_>,
    area: &PageBox,
    code: &str,
    size: f64,
    center_x: f64,
    y: f64,
) -> PageOp {
    let style = LineStyle::bold(size).centered();
    let code = ts.fit_line(&RichText::plain(code), style, 0.36 * area.width());
    let half = 0.5 * ts.width(&code, size, true);
    let x = center_x.min(area.right - half).max(area.left + half);
    style.line(x, y, code)
}

fn compound_label(entry: &SiCompoundEntry, index: usize) -> String {
    match (entry.code.trim(), entry.name.trim()) {
        ("", "") => format!("Unnumbered compound (entry {})", index + 1),
        ("", name) => name.to_owned(),
        (code, _) => format!("Compound {code}"),
    }
}

/// Recognizes DEPT-edited spectra from their title, because [`SpectrumExportSpec`] itself only
/// records the nucleus (`"DEPT-135"`, `"DEPTQ"`, `"dept90"`).
fn dept_tag(title: &str) -> Option<String> {
    let upper = title.to_ascii_uppercase();
    upper.match_indices("DEPT").find_map(|(at, _)| {
        if upper[..at].ends_with(|c: char| c.is_alphanumeric()) {
            return None;
        }
        let rest = &upper[at + 4..];
        let (q, rest) = rest.strip_prefix('Q').map_or(("", rest), |r| ("Q", r));
        if rest.starts_with(|c: char| c.is_alphabetic()) {
            return None;
        }
        let digits: String = rest
            .trim_start_matches(['-', '–', ' ', '_'])
            .chars()
            .take_while(char::is_ascii_digit)
            .collect();
        if matches!(digits.as_str(), "45" | "90" | "135") {
            return Some(format!("DEPT{q}-{digits}"));
        }
        // Without a flip angle only the acronym itself counts, not a word such as "Dept.".
        title[at..].starts_with("DEPT").then(|| format!("DEPT{q}"))
    })
}

/// `"1H NMR (500 MHz, CDCl3)"` / `"13C DEPT-135 NMR (126 MHz, CDCl3)"` with proper scripts.
fn describe_spectrum_1d(spec: &SpectrumExportSpec) -> RichText {
    let kind = dept_tag(&spec.title).map_or_else(|| " NMR".to_owned(), |t| format!(" {t} NMR"));
    concat([
        nucleus_text(&spec.nucleus),
        RichText::plain(kind),
        acquisition_text(
            &format!("{:.0}", spec.spectrometer_mhz),
            spec.solvent.as_deref(),
        ),
    ])
}

// -------------------------------------------------------------------------------------------------
// Spectrum plots.
// -------------------------------------------------------------------------------------------------

/// Converts the output of [`render_spectrum_svg`] back into draw operations so the plates show
/// exactly the standalone 1D figure. Only the elements and attributes that renderer emits are
/// accepted; anything else is an error rather than silently missing or altered artwork.
fn replay_spectrum_svg(
    svg: &str,
    meta_plain: &str,
    meta: &RichText,
) -> Result<Vec<DrawOp>, RenderError> {
    const RECT: &[&str] = &[
        "x", "y", "width", "height", "fill", "fill-opacity", "stroke", "stroke-opacity",
        "stroke-width",
    ];
    const PATH: &[&str] = &[
        "d", "fill", "stroke", "stroke-opacity", "stroke-width", "stroke-linecap",
        "stroke-linejoin", "stroke-dasharray",
    ];
    const TEXT: &[&str] = &[
        "x", "y", "font-family", "font-size", "font-weight", "text-anchor", "fill", "fill-opacity",
    ];
    let bad = |what: String| RenderError::Pdf(format!("cannot place spectrum artwork: {what}"));
    let doc = roxmltree::Document::parse(svg).map_err(|e| bad(e.to_string()))?;
    let mut ops = Vec::new();
    for node in doc.root_element().descendants().skip(1) {
        if !node.is_element() {
            continue;
        }
        let tag = node.tag_name().name();
        let known = match tag {
            "g" => &["id"][..],
            "rect" => RECT,
            "path" => PATH,
            "text" => TEXT,
            other => return Err(bad(format!("unsupported element <{other}>"))),
        };
        if let Some(a) = node.attributes().find(|a| !known.contains(&a.name())) {
            return Err(bad(format!("unsupported attribute `{}` on <{tag}>", a.name())));
        }
        let num = |name: &str| -> Result<f64, RenderError> {
            node.attribute(name)
                .and_then(|v| v.parse::<f64>().ok())
                .filter(|v| v.is_finite())
                .ok_or_else(|| bad(format!("<{tag}> has no numeric `{name}`")))
        };
        let color = |name: &str| -> Result<Option<u32>, RenderError> {
            let rgb = match node.attribute(name) {
                None | Some("none") => return Ok(None),
                Some(v) => v
                    .strip_prefix('#')
                    .filter(|h| h.len() == 6)
                    .and_then(|h| u32::from_str_radix(h, 16).ok())
                    .ok_or_else(|| bad(format!("unsupported color `{v}`")))?,
            };
            let opacity = format!("{name}-opacity");
            let alpha = if node.has_attribute(opacity.as_str()) {
                (num(&opacity)?.clamp(0.0, 1.0) * 255.0).round() as u32
            } else {
                0xFF
            };
            Ok(Some(rgb << 8 | alpha))
        };
        match tag {
            "rect" => ops.push(DrawOp::Rect(RectOp {
                x: num("x")?,
                y: num("y")?,
                w: num("width")?,
                h: num("height")?,
                fill_rgba: color("fill")?,
                stroke_rgba: color("stroke")?,
                stroke_width_pt: num("stroke-width")?,
            })),
            "path" => {
                let d = node.attribute("d").unwrap_or_default();
                let points = d
                    .strip_prefix('M')
                    .unwrap_or(d)
                    .split('L')
                    .map(|pair| {
                        let (x, y) = pair.split_once(' ')?;
                        Some((x.parse::<f64>().ok()?, y.parse::<f64>().ok()?))
                    })
                    .collect::<Option<Vec<_>>>()
                    .ok_or_else(|| bad("unsupported path data".to_owned()))?;
                ops.push(DrawOp::Path(PathOp {
                    subpaths: vec![Subpath {
                        points,
                        closed: false,
                    }],
                    stroke_rgba: color("stroke")?.unwrap_or(COLOR_AXIS),
                    stroke_width_pt: num("stroke-width")?,
                    dash: match node.attribute("stroke-dasharray") {
                        None => None,
                        Some(v) => Some(
                            v.split_once(',')
                                .and_then(|(on, off)| {
                                    Some([on.trim().parse().ok()?, off.trim().parse().ok()?])
                                })
                                .ok_or_else(|| bad(format!("unsupported dash pattern `{v}`")))?,
                        ),
                    },
                }));
            }
            "text" => {
                let text = node.text().unwrap_or_default();
                ops.push(DrawOp::Label(LabelOp {
                    x: num("x")?,
                    y: num("y")?,
                    text: if text == meta_plain {
                        meta.clone()
                    } else {
                        normalize_scripts(&RichText::plain(text))
                    },
                    size_pt: num("font-size")?,
                    bold: node.attribute("font-weight") == Some("bold"),
                    align: match node.attribute("text-anchor") {
                        Some("middle") => TextAlign::Center,
                        Some("end") => TextAlign::Right,
                        _ => TextAlign::Left,
                    },
                    color_rgba: color("fill")?.unwrap_or(COLOR_AXIS),
                    vertical: false,
                }));
            }
            _ => {}
        }
    }
    Ok(ops)
}

fn plot_ops_1d(spec: &SpectrumExportSpec, w: f64, h: f64) -> Result<Vec<DrawOp>, RenderError> {
    let sized = SpectrumExportSpec {
        width_pt: w,
        height_pt: h,
        transparent_bg: true,
        ..spec.clone()
    };
    let svg = render_spectrum_svg(&sized)?;
    // Header text exactly as `spectrum.rs` prints it, swapped for the version with real scripts.
    let meta_plain = match spec.solvent.as_deref().filter(|s| !s.trim().is_empty()) {
        Some(solv) => format!(
            "{} NMR ({:.0} MHz, {solv})",
            spec.nucleus, spec.spectrometer_mhz
        ),
        None => format!("{} NMR ({:.0} MHz)", spec.nucleus, spec.spectrometer_mhz),
    };
    replay_spectrum_svg(&svg, &meta_plain, &describe_spectrum_1d(spec))
}

fn plot_ops_2d(spec: &Spectrum2DExportSpec, w: f64, h: f64) -> Result<Vec<DrawOp>, RenderError> {
    let sized = Spectrum2DExportSpec {
        width_pt: w,
        height_pt: h,
        ..spec.clone()
    };
    Ok(build_groups(&sized)?
        .into_iter()
        .filter(|g| g.id != BACKGROUND_GROUP_ID)
        .flat_map(|g| g.ops)
        .collect())
}

// -------------------------------------------------------------------------------------------------
// Planning.
// -------------------------------------------------------------------------------------------------

struct Planner<'a, 's, 'f> {
    doc: &'a SupportingInfoDocument,
    options: &'a SiPdfOptions,
    style: PageStyle,
    structures: &'a [Option<DisplayScene>],
    plate_structures: &'a [Option<DisplayScene>],
    ts: Typesetter<'s, 'f>,
}

/// Scale-to-fit placement of a structure; structures are never enlarged.
fn fit_structure(scene: &DisplayScene, max_w: f64, max_h: f64) -> (f64, f64, f64) {
    let (w, h) = (
        f64::from(scene.bounds.width()).max(1.0),
        f64::from(scene.bounds.height()).max(1.0),
    );
    let scale = (max_w / w).min(max_h / h).min(1.0);
    (scale, w * scale, h * scale)
}

impl Planner<'_, '_, '_> {
    fn plan(mut self) -> Result<PlannedDocument, RenderError> {
        let mut body: Vec<PlannedPage> = Vec::new();
        let mut toc: Vec<TocEntry> = Vec::new();
        let section = |toc: &mut Vec<TocEntry>, name: &str, page: usize| {
            toc.push(TocEntry {
                text: styled(name, true, false),
                level: 0,
                page,
            });
        };

        if self.doc.include_hrms_summary_table && !self.doc.compounds.is_empty() {
            section(&mut toc, "HRMS Summary Table", body.len());
            body.extend(self.plan_hrms_table());
        }
        if !self.doc.compounds.is_empty() {
            section(&mut toc, "Experimental Section", body.len());
            let first = body.len();
            let (pages, starts) = self.plan_experimental();
            body.extend(pages);
            for (index, (entry, start)) in self.doc.compounds.iter().zip(starts).enumerate() {
                toc.push(TocEntry {
                    text: match (entry.code.trim(), entry.name.trim()) {
                        ("", _) => RichText::plain(compound_label(entry, index)),
                        (code, name) => {
                            concat([styled(code, true, false), RichText::plain(format!(" {name}"))])
                        }
                    },
                    level: 1,
                    page: first + start,
                });
            }
        }
        let mut plates = Vec::new();
        for index in 0..self.doc.compounds.len() {
            self.plan_plates(index, &mut plates)?;
        }
        if !plates.is_empty() {
            section(&mut toc, "Spectral Plates", body.len());
            for plate in plates {
                toc.push(TocEntry {
                    text: plate.caption.clone().unwrap_or_default(),
                    level: 1,
                    page: body.len(),
                });
                body.push(plate);
            }
        }

        let pages = self.plan_front(&mut toc, body);
        Ok(PlannedDocument { pages, toc })
    }

    /// Title block plus table of contents. Row heights never depend on the page numbers, so the
    /// front matter length is known before the numbers are filled in.
    fn plan_front(&mut self, toc: &mut [TocEntry], body: Vec<PlannedPage>) -> Vec<PlannedPage> {
        let style = self.style;
        let mut flow = Flow::new(&style);
        let area = flow.area;

        let label = LineStyle {
            color: COLOR_MUTED,
            ..LineStyle::bold(style.heading_pt).centered()
        };
        flow.y += 6.0;
        flow.lines(vec![RichText::plain(style.running_label)], label);
        flow.gap(10.0);
        let title_style = LineStyle::bold(style.title_pt).centered();
        let title = RichText::from_markup(self.doc.manuscript_title.trim());
        let lines = self.ts.wrap(&title, title_style, area.width());
        flow.lines(lines, title_style);
        flow.gap(6.0);
        // Parsed one by one: the `*` of two corresponding authors must not pair up as markup.
        let authors = self.doc.authors.iter().map(|a| a.trim());
        let authors = concat(authors.filter(|a| !a.is_empty()).enumerate().flat_map(
            |(i, author)| {
                let separator = if i == 0 { "" } else { ", " };
                [RichText::plain(separator), RichText::from_markup(author)]
            },
        ));
        let author_style = LineStyle::body(style.body_pt + 1.0).centered();
        let lines = self.ts.wrap(&authors, author_style, area.width());
        flow.lines(lines, author_style);
        flow.gap(12.0);

        // Page-number labels still to be written: (front page, line-box top, TOC row).
        let mut pending: Vec<(usize, f64, usize)> = Vec::new();
        let number_col = 44.0;
        if self.doc.include_toc {
            flow.push(rule(area.left, area.right, flow.y, COLOR_RULE, 0.6));
            flow.gap(12.0);
            let heading = LineStyle::bold(style.heading_pt);
            flow.reserve(heading.leading() * 3.0);
            flow.lines(vec![RichText::plain("Table of Contents")], heading);
            flow.gap(4.0);
            let row = LineStyle::body(style.body_pt);
            if toc.is_empty() {
                let note = LineStyle {
                    color: COLOR_MUTED,
                    ..row
                };
                flow.lines(vec![RichText::plain("No compounds have been added.")], note);
            }
            for (index, entry) in toc.iter().enumerate() {
                let x = area.left + 14.0 * f64::from(entry.level);
                let lines = self
                    .ts
                    .wrap_clamped(&entry.text, row, area.right - number_col - x, 4);
                if entry.level == 0 {
                    flow.gap(5.0);
                }
                // Section titles stay with their first row.
                let keep = lines.len() + usize::from(entry.level == 0);
                flow.reserve(row.leading() * keep as f64);
                let first_y = flow.y;
                let mut end_x = x;
                for line in lines {
                    end_x = x + self.ts.width(&line, row.size, false);
                    let y = flow.y;
                    flow.push(row.line(x, y, line));
                    flow.y += row.leading();
                }
                let last_y = if flow.y > first_y {
                    flow.y - row.leading()
                } else {
                    flow.y
                };
                let (dots0, dots1) = (end_x + 5.0, area.right - 24.0);
                if dots1 - dots0 > 8.0 {
                    let y = last_y + row.size;
                    let mut leader =
                        PathOp::polyline(vec![(dots0, y), (dots1, y)], COLOR_RULE, 0.6);
                    leader.dash = Some([0.1, 3.0]);
                    flow.push(PageOp::Draw(DrawOp::Path(leader)));
                }
                pending.push((flow.page_index(), last_y, index));
            }
        }

        let offset = flow.pages.len();
        for entry in toc.iter_mut() {
            entry.page += offset;
        }
        let number = LineStyle {
            align: TextAlign::Right,
            ..LineStyle::body(style.body_pt)
        };
        for (page, y, index) in pending {
            let target = toc[index].page;
            let text = RichText::plain(format!("S{}", target + 1));
            let page = &mut flow.pages[page];
            page.ops.push(number.line(area.right, y, text));
            page.links
                .push(([area.left, y, area.right, y + number.leading()], target));
        }
        let mut pages = flow.pages;
        pages.extend(body);
        pages
    }

    fn plan_hrms_table(&mut self) -> Vec<PlannedPage> {
        let style = self.style;
        let mut flow = Flow::new(&style);
        let area = flow.area;
        let mz = || styled("m/z", false, true);
        let headers = [
            RichText::plain("Compound"),
            RichText::plain("Formula"),
            concat([RichText::plain("Calcd "), mz()]),
            concat([RichText::plain("Found "), mz()]),
            RichText::plain("Δ (ppm)"),
        ];
        // Right edge of each column as a fraction of the text width; numbers are right-aligned.
        let edges = [0.0, 0.20, 0.52, 0.68, 0.84, 1.0];
        let row = LineStyle::body(style.body_pt);
        let draw_row = |flow: &mut Flow, cells: &[Vec<RichText>], style: LineStyle| {
            for (col, lines) in cells.iter().enumerate() {
                let numeric = col >= 2;
                let x = area.left + edges[if numeric { col + 1 } else { col }] * area.width();
                let cell = LineStyle {
                    align: if numeric { TextAlign::Right } else { TextAlign::Left },
                    ..style
                };
                for (i, line) in lines.iter().enumerate() {
                    let y = flow.y + i as f64 * style.leading();
                    flow.push(cell.line(x, y, line.clone()));
                }
            }
            let rows = cells.iter().map(Vec::len).max().unwrap_or(1).max(1);
            flow.y += rows as f64 * style.leading() + 3.0;
        };
        let draw_header = |flow: &mut Flow| {
            flow.push(rule(area.left, area.right, flow.y, COLOR_INK, 0.9));
            flow.y += 4.0;
            let cells: Vec<Vec<RichText>> = headers.iter().map(|h| vec![h.clone()]).collect();
            draw_row(flow, &cells, LineStyle::bold(style.body_pt));
            flow.push(rule(area.left, area.right, flow.y, COLOR_INK, 0.5));
            flow.y += 4.0;
        };

        let heading = LineStyle::bold(style.heading_pt);
        flow.lines(vec![RichText::plain("HRMS Summary Table")], heading);
        flow.gap(3.0);
        let caption = concat([
            RichText::plain("Calculated and found "),
            mz(),
            RichText::plain(" values. Δ = (found − calcd)/calcd × 10⁶."),
        ]);
        let note = LineStyle {
            color: COLOR_MUTED,
            ..LineStyle::body(SMALL_PT + 0.5)
        };
        let caption = self.ts.wrap(&caption, note, area.width());
        flow.lines(caption, note);
        flow.gap(6.0);
        draw_header(&mut flow);

        for (index, entry) in self.doc.compounds.iter().enumerate() {
            let code = match entry.code.trim() {
                "" => RichText::plain(compound_label(entry, index)),
                code => styled(code, true, false),
            };
            let value = |v: Option<String>| RichText::plain(v.unwrap_or_else(|| "—".to_owned()));
            let error = mass_error_ppm(entry.hrms_calcd, entry.hrms_found);
            let texts = [
                code,
                match entry.formula.trim() {
                    "" => value(None),
                    formula => formula_text(formula),
                },
                value(format_mass(entry.hrms_calcd)),
                value(format_mass(entry.hrms_found)),
                value(error.map(format_ppm_error)),
            ];
            let cells: Vec<Vec<RichText>> = texts
                .iter()
                .enumerate()
                .map(|(col, text)| {
                    let w = (edges[col + 1] - edges[col]) * area.width() - 8.0;
                    self.ts.wrap_clamped(text, row, w, 5)
                })
                .collect();
            let rows = cells.iter().map(Vec::len).max().unwrap_or(1);
            if rows as f64 * row.leading() + 8.0 > flow.room() {
                flow.push(rule(area.left, area.right, flow.y, COLOR_INK, 0.5));
                flow.break_page();
                draw_header(&mut flow);
            }
            draw_row(&mut flow, &cells, row);
        }
        flow.push(rule(area.left, area.right, flow.y, COLOR_INK, 0.9));
        flow.pages
    }

    /// Labelled characterization lines (formula, Mp, Rf, IR, HRMS) that have data.
    fn characterization(entry: &SiCompoundEntry) -> Vec<RichText> {
        let mut out = Vec::new();
        let mut push = |label: RichText, value: RichText| {
            let mut label = label;
            for run in &mut label.runs {
                run.bold = true;
            }
            out.push(concat([label, RichText::plain(": "), value]));
        };
        let given = |v: &Option<String>| {
            v.as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(str::to_owned)
        };
        if !entry.formula.trim().is_empty() {
            push(RichText::plain("Formula"), formula_text(&entry.formula));
        }
        if let Some(mp) = given(&entry.mp_c) {
            let label = if mp.contains('°') { "Mp" } else { "Mp (°C)" };
            push(RichText::plain(label), RichText::plain(mp));
        }
        if let Some(rf) = given(&entry.rf) {
            push(RichText::from_markup("*R*_{f}"), RichText::plain(rf));
        }
        if let Some(ir) = given(&entry.ir_cm1) {
            push(RichText::plain("IR (cm⁻¹)"), RichText::plain(ir));
        }
        let mut hrms = Vec::new();
        if let Some(m) = format_mass(entry.hrms_calcd) {
            hrms.push(format!("calcd {m}"));
        }
        if let Some(m) = format_mass(entry.hrms_found) {
            hrms.push(format!("found {m}"));
        }
        if !hrms.is_empty() {
            let mut text = hrms.join(", ");
            if let Some(ppm) = mass_error_ppm(entry.hrms_calcd, entry.hrms_found) {
                text.push_str(&format!(" (Δ {} ppm)", format_ppm_error(ppm)));
            }
            let label = concat([RichText::plain("HRMS "), styled("m/z", false, true)]);
            push(label, RichText::plain(text));
        }
        out
    }

    /// Returns the section pages and the page index on which each compound starts.
    fn plan_experimental(&mut self) -> (Vec<PlannedPage>, Vec<usize>) {
        let style = self.style;
        let mut flow = Flow::new(&style);
        let area = flow.area;
        let mut starts = Vec::new();
        let heading = LineStyle::bold(style.heading_pt);
        flow.lines(vec![RichText::plain("Experimental Section")], heading);
        flow.gap(6.0);

        let name_style = LineStyle::bold(style.body_pt + 1.0);
        let row = LineStyle::body(style.body_pt);
        let code_style = LineStyle::bold(style.body_pt).centered();
        for (index, entry) in self.doc.compounds.iter().enumerate() {
            let title = match (entry.code.trim(), entry.name.trim()) {
                ("", _) | (_, "") => compound_label(entry, index),
                (code, name) => format!("{name} ({code})"),
            };
            let title = self
                .ts
                .wrap(&RichText::plain(title), name_style, area.width());

            // Vignette on the left, characterization data beside it (or below when very long).
            let placed = self.structures[index]
                .as_ref()
                .map(|s| fit_structure(s, 0.40 * area.width(), 130.0));
            let code = entry.code.trim();
            let code_h = if code.is_empty() {
                0.0
            } else {
                code_style.leading() + 3.0
            };
            let vignette_h = placed.map_or(0.0, |(_, _, h)| h + code_h);
            let data_x = area.left + placed.map_or(0.0, |(_, w, _)| w + 18.0);
            let data = Self::characterization(entry);
            let mut data_lines: Vec<RichText> = data
                .iter()
                .flat_map(|d| self.ts.wrap(d, row, area.right - data_x))
                .collect();
            let beside = data_lines.len() as f64 * row.leading() <= vignette_h.max(170.0);
            let data_h = if beside {
                data_lines.len() as f64 * row.leading()
            } else {
                0.0
            };
            let block_h = vignette_h.max(data_h);
            let paragraph = RichText::from_markup(entry.experimental_paragraph.trim());
            let paragraph = self.ts.wrap(&paragraph, row, area.width());

            flow.gap(12.0);
            flow.reserve(
                (title.len() + 1) as f64 * name_style.leading()
                    + block_h
                    + paragraph.len().min(3) as f64 * row.leading(),
            );
            starts.push(flow.page_index());
            flow.lines(title, name_style);
            flow.gap(4.0);
            flow.reserve(block_h);
            let top = flow.y;
            if let Some((scale, w, h)) = placed {
                flow.push(PageOp::Structure {
                    compound: index,
                    x: area.left,
                    y: top,
                    scale,
                    plate_assigned: false,
                });
                if !code.is_empty() {
                    let (center, y) = (area.left + 0.5 * w, top + h + 3.0);
                    let size = code_style.size;
                    flow.push(structure_code_label(&mut self.ts, &area, code, size, center, y));
                }
            }
            if beside {
                for (i, line) in data_lines.drain(..).enumerate() {
                    flow.push(row.line(data_x, top + i as f64 * row.leading(), line));
                }
            }
            flow.y = top + block_h;
            if !beside {
                flow.gap(4.0);
                let lines = data
                    .iter()
                    .flat_map(|d| self.ts.wrap(d, row, area.width()))
                    .collect();
                flow.lines(lines, row);
            }
            flow.gap(5.0);
            flow.lines(paragraph, row);
        }
        // Trailing spacing can never open a page, but an exactly full last page may leave one empty.
        if flow.pages.len() > 1 && flow.pages.last().is_some_and(|p| p.ops.is_empty()) {
            flow.pages.pop();
        }
        (flow.pages, starts)
    }

    fn plan_plates(
        &mut self,
        index: usize,
        plates: &mut Vec<PlannedPage>,
    ) -> Result<(), RenderError> {
        let entry = &self.doc.compounds[index];
        let context = |what: &RichText, e: RenderError| {
            RenderError::Pdf(format!(
                "{}, {}: {e}",
                compound_label(entry, index),
                what.plain_text()
            ))
        };
        let is_landscape = |w: f64, h: f64, default: bool| {
            if w.is_finite() && h.is_finite() && w > 0.0 && h > 0.0 {
                w >= 1.15 * h
            } else {
                default
            }
        };
        for spec in &entry.spectra_1d {
            let what = describe_spectrum_1d(spec);
            let landscape = is_landscape(spec.width_pt, spec.height_pt, true);
            let plate = self
                .plan_plate(index, &what, landscape, |w, h| plot_ops_1d(spec, w, h))
                .map_err(|e| context(&what, e))?;
            plates.push(plate);
        }
        for spec in &entry.spectra_2d {
            let docked = if self.options.auto_dock_external_1d_projections
                && (spec.f2_projection.is_none() || spec.f1_projection.is_none())
            {
                auto_dock_compound_1d_onto_2d(spec, &entry.spectra_1d)
            } else {
                spec.clone()
            };
            let what = describe_spectrum_2d(&docked);
            let landscape = is_landscape(docked.width_pt, docked.height_pt, false);
            let plate = self
                .plan_plate(index, &what, landscape, |w, h| plot_ops_2d(&docked, w, h))
                .map_err(|e| context(&what, e))?;
            plates.push(plate);
        }
        Ok(())
    }

    /// One full-page plate: compound heading left, numbered/assigned structure in the right corner,
    /// and the plot filling the rest of the page (never overlapping the structure).
    fn plan_plate(
        &mut self,
        index: usize,
        what: &RichText,
        landscape: bool,
        plot: impl FnOnce(f64, f64) -> Result<Vec<DrawOp>, RenderError>,
    ) -> Result<PlannedPage, RenderError> {
        let entry = &self.doc.compounds[index];
        let area = self.style.page_box(landscape);
        let mut ops = Vec::new();

        let code_style = LineStyle::bold(self.style.body_pt).centered();
        let mut band_h = 0.0_f64;
        let mut text_w = area.width();
        let plate_scene = self.plate_structures[index]
            .as_ref()
            .or(self.structures[index].as_ref());
        if let Some(scene) = plate_scene {
            let max_h = if landscape { 84.0 } else { 104.0 };
            let (scale, w, h) = fit_structure(scene, 0.36 * area.width(), max_h);
            let x = area.right - w;
            ops.push(PageOp::Structure {
                compound: index,
                x,
                y: area.top,
                scale,
                plate_assigned: self.plate_structures[index].is_some(),
            });
            band_h = h;
            let code = entry.code.trim();
            if !code.is_empty() {
                let (center, y) = (x + 0.5 * w, area.top + h + 2.0);
                let size = code_style.size;
                ops.push(structure_code_label(&mut self.ts, &area, code, size, center, y));
                band_h += code_style.leading() + 2.0;
            }
            text_w -= w + 16.0;
        }

        let label = compound_label(entry, index);
        let heading = LineStyle::bold(self.style.heading_pt);
        let row = LineStyle::body(self.style.body_pt);
        let mut y = area.top;
        let line = self.ts.fit_line(&RichText::plain(&label), heading, text_w);
        ops.push(heading.line(area.left, y, line));
        y += heading.leading();
        if entry.name.trim() != label {
            let name = RichText::plain(entry.name.trim());
            for line in self.ts.wrap_clamped(&name, row, text_w, 3) {
                ops.push(row.line(area.left, y, line));
                y += row.leading();
            }
        }
        let line = self.ts.fit_line(what, row, text_w);
        ops.push(row.line(area.left, y, line));
        y += row.leading();

        let plot_y = (area.top + band_h).max(y) + 8.0;
        ops.push(PageOp::Plot {
            ops: plot(area.width(), area.bottom - plot_y)?,
            x: area.left,
            y: plot_y,
        });
        Ok(PlannedPage {
            landscape,
            ops,
            caption: Some(concat([
                RichText::plain(format!("{label} — ")),
                what.clone(),
            ])),
            links: Vec::new(),
        })
    }
}

// -------------------------------------------------------------------------------------------------
// Drawing.
// -------------------------------------------------------------------------------------------------

fn canonical_1d_nucleus(nuc: &str) -> &'static str {
    let up = nuc.trim().to_ascii_uppercase();
    if up.contains("13C") || up == "C13" || up.contains("¹³C") {
        "13C"
    } else if up.contains("19F") || up == "F19" || up.contains("¹⁹F") {
        "19F"
    } else if up.contains("31P") || up == "P31" || up.contains("³¹P") {
        "31P"
    } else if up.contains("15N") || up == "N15" {
        "15N"
    } else if up.contains("1H") || up == "H1" || up.contains("¹H") || up == "H" {
        "1H"
    } else {
        ""
    }
}

fn find_matching_external_1d<'a>(
    nucleus: &str,
    spectra_1d: &'a [SpectrumExportSpec],
) -> Option<&'a SpectrumExportSpec> {
    let target = canonical_1d_nucleus(nucleus);
    if target.is_empty() {
        return None;
    }
    // Prefer standard broad-band 1D spectrum over DEPT-edited subspectra when docking on F1/F2.
    spectra_1d
        .iter()
        .find(|s| canonical_1d_nucleus(&s.nucleus) == target && dept_tag(&s.title).is_none())
        .or_else(|| {
            spectra_1d
                .iter()
                .find(|s| canonical_1d_nucleus(&s.nucleus) == target)
        })
}

fn auto_dock_compound_1d_onto_2d(
    spec_2d: &Spectrum2DExportSpec,
    spectra_1d: &[SpectrumExportSpec],
) -> Spectrum2DExportSpec {
    let mut out = spec_2d.clone();
    if out.f2_projection.is_none()
        && let Some(s2) = find_matching_external_1d(&out.f2_nucleus, spectra_1d)
    {
        out.dock_external_f2_1d(s2);
    }
    if out.f1_projection.is_none()
        && out.experiment_type != crate::spectrum2d::Spectrum2DExperiment::Dosy
        && let Some(s1) = find_matching_external_1d(&out.f1_nucleus, spectra_1d)
    {
        out.dock_external_f1_1d(s1);
    }
    out
}

/// Compiles every compound scene once; compounds without any artwork yield `None`.
fn compile_structures(
    doc: &SupportingInfoDocument,
    fonts: &mut FontRegistry,
) -> Result<Vec<Option<DisplayScene>>, RenderError> {
    let options = LayoutOptions {
        padding_pt: 2.0,
        ..LayoutOptions::default()
    };
    doc.compounds
        .iter()
        .enumerate()
        .map(|(index, entry)| compile_one_structure(entry, index, options, fonts))
        .collect()
}

/// Compiles assigned structures (with `show_atom_numbers`, `show_cip_labels`, and assignment badge
/// colors) for spectral plates whenever a compound carries atom numbers, CIP descriptors, or badges.
fn compile_assigned_plate_structures(
    doc: &SupportingInfoDocument,
    fonts: &mut FontRegistry,
    enabled: bool,
) -> Result<Vec<Option<DisplayScene>>, RenderError> {
    if !enabled {
        return Ok(vec![None; doc.compounds.len()]);
    }
    doc.compounds
        .iter()
        .enumerate()
        .map(|(index, entry)| {
            let has_assignment_annotations = entry.scene.atoms.iter().any(|a| {
                a.atom_number.is_some()
                    || a.cip.is_some()
                    || a.badge.is_some()
                    || a.color.is_some()
            }) || entry
                .scene
                .bonds
                .iter()
                .any(|b| b.cip.is_some() || b.color.is_some())
                || !entry.scene.ring_fills.is_empty();
            if !has_assignment_annotations {
                return Ok(None);
            }
            let has_colors = entry
                .scene
                .atoms
                .iter()
                .any(|a| a.badge.is_some() || a.color.is_some())
                || entry.scene.bonds.iter().any(|b| b.color.is_some())
                || !entry.scene.ring_fills.is_empty();
            let options = LayoutOptions {
                monochrome: !has_colors,
                padding_pt: 2.0,
                show_cip_labels: true,
                show_atom_numbers: true,
            };
            compile_one_structure(entry, index, options, fonts)
        })
        .collect()
}

fn compile_one_structure(
    entry: &SiCompoundEntry,
    index: usize,
    options: LayoutOptions,
    fonts: &mut FontRegistry,
) -> Result<Option<DisplayScene>, RenderError> {
    let fail = |why: String| RenderError::Pdf(format!("{}: {why}", compound_label(entry, index)));
    let scene = compile_scene(&entry.scene, &entry.style, fonts, options)
        .map_err(|e| fail(format!("structure layout failed: {e}")))?;
    let is_blank = scene.backdrop_polygons.is_empty()
        && scene.backdrop_lines.is_empty()
        && scene.lines.is_empty()
        && scene.polygons.is_empty()
        && scene.vector_paths.is_empty()
        && scene.glyph_outlines.is_empty();
    if is_blank {
        return Ok(None);
    }
    let b = scene.bounds;
    if ![b.min_x, b.min_y, b.width(), b.height()]
        .iter()
        .all(|v| v.is_finite())
    {
        return Err(fail("structure has non-finite bounds".to_owned()));
    }
    Ok(Some(scene))
}

fn draw_polygons(surface: &mut Surface<'_>, polygons: &[DisplayPolygon]) {
    for poly in polygons {
        if poly.points.len() < 3 || !poly.points.iter().flatten().all(|v| v.is_finite()) {
            continue;
        }
        let mut pb = PathBuilder::new();
        pb.move_to(poly.points[0][0], poly.points[0][1]);
        for p in &poly.points[1..] {
            pb.line_to(p[0], p[1]);
        }
        pb.close();
        fill_builder(surface, pb, poly.color_rgba);
    }
}

fn draw_lines(surface: &mut Surface<'_>, lines: &[DisplayLine]) {
    for l in lines {
        if !(l.width_pt > 0.0 && [l.x1, l.y1, l.x2, l.y2, l.width_pt].iter().all(|v| v.is_finite()))
        {
            continue;
        }
        let mut pb = PathBuilder::new();
        pb.move_to(l.x1, l.y1);
        pb.line_to(l.x2, l.y2);
        let cap = match l.cap {
            LineCap::Round => KrillaLineCap::Round,
            LineCap::Butt => KrillaLineCap::Butt,
            LineCap::Square => KrillaLineCap::Square,
        };
        let dash = l.dashed.then_some([2.4, 1.8]);
        stroke_builder(surface, pb, l.color_rgba, l.width_pt, cap, dash);
    }
}

fn draw_vector_paths(
    surface: &mut Surface<'_>,
    paths: &[DisplayVectorPath],
    layer: VectorPathLayer,
) {
    for vp in paths {
        if vp.layer != layer || vp.verbs.is_empty() {
            continue;
        }
        let build_path = || {
            let mut pb = PathBuilder::new();
            for &verb in &vp.verbs {
                match verb {
                    PathVerb::MoveTo(p) if p[0].is_finite() && p[1].is_finite() => {
                        pb.move_to(p[0], p[1]);
                    }
                    PathVerb::LineTo(p) if p[0].is_finite() && p[1].is_finite() => {
                        pb.line_to(p[0], p[1]);
                    }
                    PathVerb::QuadTo(c, p)
                        if [c[0], c[1], p[0], p[1]].iter().all(|v| v.is_finite()) =>
                    {
                        pb.quad_to(c[0], c[1], p[0], p[1]);
                    }
                    PathVerb::CurveTo(c1, c2, p)
                        if [c1[0], c1[1], c2[0], c2[1], p[0], p[1]]
                            .iter()
                            .all(|v| v.is_finite()) =>
                    {
                        pb.cubic_to(c1[0], c1[1], c2[0], c2[1], p[0], p[1]);
                    }
                    PathVerb::Close => pb.close(),
                    _ => {}
                }
            }
            pb
        };
        if let Some(rgba) = vp.fill_rgba {
            fill_builder(surface, build_path(), rgba);
        }
        if let Some(rgba) = vp.stroke_rgba
            && vp.stroke_width_pt.is_finite()
            && vp.stroke_width_pt > 0.0
        {
            let cap = match vp.stroke_cap {
                LineCap::Round => KrillaLineCap::Round,
                LineCap::Butt => KrillaLineCap::Butt,
                LineCap::Square => KrillaLineCap::Square,
            };
            let dash = vp.dashed.then_some([2.4, 1.8]);
            stroke_builder(surface, build_path(), rgba, vp.stroke_width_pt, cap, dash);
        }
    }
}

/// Same paint order as the single-structure PDF exporter (`pdf.rs`).
fn draw_structure(surface: &mut Surface<'_>, scene: &DisplayScene, x: f64, y: f64, scale: f64) {
    let s = scale as f32;
    surface.push_transform(&Transform::from_row(
        s,
        0.0,
        0.0,
        s,
        x as f32 - scene.bounds.min_x * s,
        y as f32 - scene.bounds.min_y * s,
    ));
    draw_polygons(surface, &scene.backdrop_polygons);
    draw_lines(surface, &scene.backdrop_lines);
    draw_vector_paths(surface, &scene.vector_paths, VectorPathLayer::Backdrop);
    draw_lines(surface, &scene.lines);
    draw_vector_paths(surface, &scene.vector_paths, VectorPathLayer::Front);
    draw_polygons(surface, &scene.polygons);
    fill_outlines(surface, &scene.glyph_outlines, |p| p);
    surface.pop();
}

/// Running header (all pages but the first) and footer with the `S`-prefixed page number
/// plus optional validated DOI link (`([x0, y0, x1, y1], doi_url)`).
fn page_furniture_with_doi(
    doc: &SupportingInfoDocument,
    style: &PageStyle,
    page: &PlannedPage,
    index: usize,
    validated_doi: Option<&str>,
    ts: &mut Typesetter<'_, '_>,
) -> (Vec<PageOp>, Option<[f64; 4]>) {
    let area = style.page_box(page.landscape);
    let small = LineStyle {
        color: COLOR_MUTED,
        ..LineStyle::body(SMALL_PT)
    };
    let mut ops = Vec::new();
    if index > 0 {
        let y = area.top - 26.0;
        ops.push(small.line(area.left, y, RichText::plain(style.running_label)));
        let used = ts.width(&RichText::plain(style.running_label), small.size, false);
        let title = RichText::from_markup(doc.manuscript_title.trim());
        let title = ts.fit_line(&title, small, area.width() - used - 24.0);
        let right = LineStyle {
            align: TextAlign::Right,
            ..small
        };
        ops.push(right.line(area.right, y, title));
        ops.push(rule(area.left, area.right, area.top - 13.0, COLOR_RULE, 0.5));
    }

    let number = format!("S{}", index + 1);
    let footer = LineStyle {
        color: COLOR_INK,
        align: if page.caption.is_some() {
            TextAlign::Center
        } else {
            style.page_number_align
        },
        ..LineStyle::body(SMALL_PT + 1.0)
    };
    let text = match &page.caption {
        Some(caption) => {
            // Only the caption is ever shortened; the page number always survives.
            let tail = RichText::plain(format!(" — {number}"));
            let room = area.width() - ts.width(&tail, footer.size, false);
            concat([ts.fit_line(caption, footer, room), tail])
        }
        None => RichText::plain(number),
    };
    let x = if footer.align == TextAlign::Right {
        area.right
    } else {
        0.5 * area.page_w
    };
    ops.push(footer.line(x, area.page_h - 34.0, text));

    let doi_rect = validated_doi.map(|doi| {
        let doi_style = LineStyle {
            color: COLOR_MUTED,
            ..LineStyle::body(SMALL_PT - 0.5)
        };
        let label = RichText::plain(format!("Data DOI: {doi}"));
        let fitted = ts.fit_line(&label, doi_style, area.width());
        let w = ts.width(&fitted, doi_style.size, false);
        let y = area.page_h - 21.0;
        ops.push(doi_style.line(area.left, y, fitted));
        [area.left, y, (area.left + w).min(area.right), y + doi_style.leading()]
    });

    (ops, doi_rect)
}

#[cfg(test)]
fn page_furniture(
    doc: &SupportingInfoDocument,
    style: &PageStyle,
    page: &PlannedPage,
    index: usize,
    ts: &mut Typesetter<'_, '_>,
) -> Vec<PageOp> {
    page_furniture_with_doi(doc, style, page, index, None, ts).0
}

fn outline_cache_key(l: &LabelOp) -> String {
    let mut key = format!(
        "{:x}:{}:{}:{:x}:{}",
        l.size_pt.to_bits(),
        u8::from(l.bold),
        match l.align {
            TextAlign::Left => 'L',
            TextAlign::Center => 'C',
            TextAlign::Right => 'R',
        },
        l.color_rgba,
        u8::from(l.vertical),
    );
    for r in &l.text.runs {
        key.push('\u{1}');
        key.push(if r.bold { 'B' } else { '.' });
        key.push(if r.italic { 'I' } else { '.' });
        key.push(match r.script {
            TextScript::Normal => 'n',
            TextScript::Sub => 'b',
            TextScript::Super => 'p',
        });
        if let Some(ref c) = r.color {
            key.push_str(c);
        }
        key.push('\u{2}');
        key.push_str(&r.text);
    }
    key
}

fn draw_op_pdf_cached(
    surface: &mut Surface<'_>,
    shape: &mut ShapeFn<'_>,
    cache: &mut HashMap<String, Vec<GlyphOutline>>,
    op: &DrawOp,
) {
    match op {
        DrawOp::Label(l) => {
            if l.text.runs.iter().all(|r| r.text.trim().is_empty()) {
                return;
            }
            let key = outline_cache_key(l);
            let outlines = cache.entry(key).or_insert_with(|| {
                let mut style = RichTextStyle::arimo(l.size_pt);
                style.align = l.align;
                style.force_bold = l.bold;
                style.color_rgba = l.color_rgba;
                shape(&l.text, &style, true).outlines
            });
            let (x, y) = (l.x as f32, l.y as f32);
            if l.vertical {
                fill_outlines(surface, outlines, |p| [x + p[1], y - p[0]]);
            } else {
                fill_outlines(surface, outlines, |p| [x + p[0], y + p[1]]);
            }
        }
        other => draw_op_pdf(surface, shape, other),
    }
}

/// Compiles a complete Supporting Information document into strict multi-page **PDF 1.4** bytes.
///
/// Pages are numbered `S1, S2, …` (also as PDF page labels) and contents rows link to their
/// target page. Output is deterministic for identical input and fonts.
///
/// # Errors
/// Returns an error naming the compound when a structure or spectrum cannot be rendered; nothing
/// is dropped silently.
pub fn compile_supporting_info_pdf(
    doc: &SupportingInfoDocument,
    fonts: &mut FontRegistry,
) -> Result<Vec<u8>, RenderError> {
    compile_supporting_info_pdf_with_options(doc, fonts, &SiPdfOptions::default())
}

/// Compiles a complete Supporting Information document into strict multi-page **PDF 1.4** bytes
/// with [`SiPdfOptions`] (opt-in validated DOI-only footer links, stamped assigned plate
/// structures, and external high-res 1D-on-2D margin projections).
pub fn compile_supporting_info_pdf_with_options(
    doc: &SupportingInfoDocument,
    fonts: &mut FontRegistry,
    options: &SiPdfOptions,
) -> Result<Vec<u8>, RenderError> {
    let validated_doi = options
        .doi_url
        .as_deref()
        .map(validate_si_doi_url)
        .transpose()?;

    let structures = compile_structures(doc, fonts)?;
    let plate_structures =
        compile_assigned_plate_structures(doc, fonts, options.stamp_assigned_structures)?;
    let style = doc.journal.page_style();
    let mut layout_cx = Default::default();
    let mut scale_cx = Default::default();
    let mut shape = |text: &RichText, style: &RichTextStyle, outlines: bool| {
        shape_rich_text_with_options(fonts, &mut layout_cx, &mut scale_cx, text, style, outlines)
    };
    let plan = Planner {
        doc,
        options,
        style,
        structures: &structures,
        plate_structures: &plate_structures,
        ts: Typesetter {
            shape: &mut shape,
            widths: HashMap::new(),
        },
    }
    .plan()?;

    let mut document = new_pdf_1_4(
        Metadata::new()
            .creator("BondSmith".to_owned())
            .producer("BondSmith chem-render Supporting Information (krilla PDF 1.4)".to_owned())
            .title(RichText::from_markup(doc.manuscript_title.trim()).plain_text())
            .authors(
                doc.authors
                    .iter()
                    .map(|a| RichText::from_markup(a.trim()).plain_text())
                    .collect(),
            ),
    )?;
    let mut ts = Typesetter {
        shape: &mut shape,
        widths: HashMap::new(),
    };
    let mut outline_cache: HashMap<String, Vec<GlyphOutline>> = HashMap::new();
    for (index, planned) in plan.pages.iter().enumerate() {
        let area = style.page_box(planned.landscape);
        let size = Size::from_wh(area.page_w as f32, area.page_h as f32)
            .ok_or_else(|| RenderError::Pdf("invalid SI page size".to_owned()))?;
        let number = u32::try_from(index + 1).ok().and_then(NonZeroU32::new);
        let mut page = document.start_page_with(PageSettings::new(size).with_page_label(
            PageLabel::new(Some(NumberingStyle::Arabic), Some("S".to_owned()), number),
        ));
        let mut surface = page.surface();
        let (furniture, doi_rect) =
            page_furniture_with_doi(doc, &style, planned, index, validated_doi.as_deref(), &mut ts);
        for op in furniture.iter().chain(&planned.ops) {
            match op {
                PageOp::Draw(op) => {
                    draw_op_pdf_cached(&mut surface, ts.shape, &mut outline_cache, op);
                }
                PageOp::Plot { ops, x, y } => {
                    surface.push_transform(&Transform::from_translate(*x as f32, *y as f32));
                    for op in ops {
                        draw_op_pdf_cached(&mut surface, ts.shape, &mut outline_cache, op);
                    }
                    surface.pop();
                }
                PageOp::Structure {
                    compound,
                    x,
                    y,
                    scale,
                    plate_assigned,
                } => {
                    let chosen = if *plate_assigned {
                        plate_structures[*compound]
                            .as_ref()
                            .or(structures[*compound].as_ref())
                    } else {
                        structures[*compound].as_ref()
                    };
                    if let Some(scene) = chosen {
                        draw_structure(&mut surface, scene, *x, *y, *scale);
                    }
                }
            }
        }
        surface.finish();
        for &([x0, y0, x1, y1], target) in &planned.links {
            let rect = Rect::from_ltrb(x0 as f32, y0 as f32, x1 as f32, y1 as f32);
            if let Some(rect) = rect.filter(|_| target < plan.pages.len()) {
                let destination = XyzDestination::new(target, Point::from_xy(0.0, 0.0));
                page.add_annotation(Annotation::new_link(
                    LinkAnnotation::new(rect, Target::Destination(destination.into())),
                    Some(format!("Go to page S{}", target + 1)),
                ));
            }
        }
        if let (Some([x0, y0, x1, y1]), Some(doi)) = (doi_rect, validated_doi.as_deref())
            && let Some(rect) = Rect::from_ltrb(x0 as f32, y0 as f32, x1 as f32, y1 as f32)
        {
            page.add_annotation(Annotation::new_link(
                LinkAnnotation::new(rect, Target::Action(Action::Link(LinkAction::new(doi.to_owned())))),
                Some(format!("Archival Data DOI: {doi}")),
            ));
        }
        page.finish();
    }
    finish_pdf_1_4(document)
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use chem_model::{AtomId, SceneAtom, load_styles_dir};

    use super::*;
    use crate::spectrum::{
        SpectrumImpurityMark, SpectrumInsetSpec, SpectrumOverlayExportTrace,
        SpectrumStackExportMode,
    };
    use crate::spectrum2d::Spectrum2DExperiment;

    fn style() -> JournalStyle {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
        load_styles_dir(&root.join("styles")).expect("load styles")["acs_journal_14_4pt"].clone()
    }

    fn spec_1d(title: &str, nucleus: &str) -> SpectrumExportSpec {
        SpectrumExportSpec {
            title: title.to_owned(),
            nucleus: nucleus.to_owned(),
            spectrometer_mhz: 500.0,
            solvent: Some("CDCl3".to_owned()),
            ppm_axis: vec![0.0, 1.0, 2.0],
            intensity: vec![0.0, 1.0, 0.0],
            ppm_min: 0.0,
            ppm_max: 2.0,
            width_pt: 480.0,
            height_pt: 220.0,
            ..SpectrumExportSpec::default()
        }
    }

    fn spec_2d() -> Spectrum2DExportSpec {
        Spectrum2DExportSpec {
            title: "2D".to_owned(),
            experiment_type: Spectrum2DExperiment::Hsqc,
            f2_nucleus: "1H".to_owned(),
            f1_nucleus: "13C".to_owned(),
            f2_freq_mhz: 500.0,
            f1_freq_mhz: 126.0,
            solvent: None,
            f2_min_ppm: 0.0,
            f2_max_ppm: 10.0,
            f1_min_ppm: 0.0,
            f1_max_ppm: 200.0,
            width_pt: 400.0,
            height_pt: 400.0,
            positive_color_rgba: 0x1D4E_D8FF,
            negative_color_rgba: 0xB91C_1CFF,
            levels: Vec::new(),
            f2_projection: None,
            f1_projection: None,
            cross_peaks: Vec::new(),
        }
    }

    fn compound(code: &str, name: &str) -> SiCompoundEntry {
        let mut scene = SceneGraph::default();
        scene.atoms.push(SceneAtom::new(AtomId(1), "O", 0.0, 0.0));
        SiCompoundEntry {
            code: code.to_owned(),
            name: name.to_owned(),
            scene,
            style: style(),
            formula: "C9H10O2".to_owned(),
            hrms_calcd: Some(151.0754),
            hrms_found: Some(151.0750),
            mp_c: Some("36–38".to_owned()),
            rf: Some("0.35 (4:1 hexanes/EtOAc)".to_owned()),
            ir_cm1: Some("3005, 2965, 1675".to_owned()),
            experimental_paragraph: "White solid. *J* = 8.9 Hz. ".repeat(12),
            spectra_1d: vec![spec_1d("proton", "1H"), spec_1d("DEPT-135", "13C")],
            spectra_2d: vec![spec_2d()],
        }
    }

    fn document(compounds: Vec<SiCompoundEntry>) -> SupportingInfoDocument {
        SupportingInfoDocument {
            manuscript_title: "Title".to_owned(),
            authors: vec!["A. Author".to_owned()],
            journal: SiJournalPreset::Rsc,
            include_toc: true,
            include_hrms_summary_table: true,
            compounds,
        }
    }

    /// Runs `check` with the finished plan and the typesetter that produced it.
    fn with_plan(
        doc: &SupportingInfoDocument,
        check: impl FnOnce(&PlannedDocument, &mut Typesetter<'_, '_>),
    ) {
        let mut fonts = FontRegistry::new();
        let options = SiPdfOptions::default();
        let structures = compile_structures(doc, &mut fonts).expect("structures");
        let plate_structures =
            compile_assigned_plate_structures(doc, &mut fonts, options.stamp_assigned_structures)
                .expect("plate structures");
        let mut layout_cx = Default::default();
        let mut scale_cx = Default::default();
        let mut shape = |text: &RichText, style: &RichTextStyle, outlines: bool| {
            shape_rich_text_with_options(
                &mut fonts,
                &mut layout_cx,
                &mut scale_cx,
                text,
                style,
                outlines,
            )
        };
        let plan = Planner {
            doc,
            options: &options,
            style: doc.journal.page_style(),
            structures: &structures,
            plate_structures: &plate_structures,
            ts: Typesetter {
                shape: &mut shape,
                widths: HashMap::new(),
            },
        }
        .plan()
        .expect("plan");
        let mut ts = Typesetter {
            shape: &mut shape,
            widths: HashMap::new(),
        };
        check(&plan, &mut ts);
    }

    fn labels(page: &PlannedPage) -> impl Iterator<Item = &LabelOp> {
        page.ops.iter().filter_map(|op| match op {
            PageOp::Draw(DrawOp::Label(l)) => Some(l),
            _ => None,
        })
    }

    /// Printed contents numbers, link targets and the pages they point at must all agree, also
    /// when the table of contents itself spans several pages.
    #[test]
    fn printed_toc_numbers_match_the_pages_they_name() {
        for n in [1, 3, 60] {
            let compounds: Vec<_> = (1..=n)
                .map(|i| compound(&format!("{i}a"), &format!("compound-name-{i}")))
                .collect();
            let doc = document(compounds);
            with_plan(&doc, |plan, _| {
                let front = plan.toc[0].page;
                assert!(n < 60 || front > 1, "60 compounds must overflow one TOC page");
                let printed: Vec<String> = plan.pages[..front]
                    .iter()
                    .flat_map(labels)
                    .filter(|l| l.align == TextAlign::Right)
                    .map(|l| l.text.plain_text())
                    .collect();
                let linked: Vec<usize> = plan.pages[..front]
                    .iter()
                    .flat_map(|p| p.links.iter().map(|l| l.1))
                    .collect();
                // 3 section rows + per compound: 1 experimental row and 3 plates.
                assert_eq!(plan.toc.len(), 3 + 4 * n);
                assert_eq!(printed.len(), plan.toc.len());
                for ((row, printed), link) in plan.toc.iter().zip(&printed).zip(linked) {
                    assert_eq!(*printed, format!("S{}", row.page + 1));
                    assert_eq!(link, row.page);
                    let target = &plan.pages[row.page];
                    let text = row.text.plain_text();
                    let found = match (&target.caption, text.split_once(" compound-name-")) {
                        (Some(caption), _) => {
                            text == "Spectral Plates" || caption.plain_text() == text
                        }
                        (None, Some((code, i))) => {
                            let heading = format!("compound-name-{i} ({code})");
                            labels(target).any(|l| l.text.plain_text() == heading)
                        }
                        (None, None) => labels(target).any(|l| l.text.plain_text() == text),
                    };
                    assert!(found, "`{text}` is not on page S{}", row.page + 1);
                }
                assert_eq!(plan.pages.iter().filter(|p| p.caption.is_some()).count(), 3 * n);
            });
        }
    }

    /// Hostile text lengths must stay inside the margins on every page and lose no content.
    #[test]
    fn text_never_leaves_the_page_margins() {
        let long_name = "(2S,3R)-3-(tert-butoxycarbonylamino)-2-hydroxy-".repeat(9) + "propanoate";
        let unbroken = "Q".repeat(700);
        let mut a = compound("1a", &long_name);
        a.experimental_paragraph =
            (0..1500).map(|i| format!("word{i} ")).collect::<String>() + &unbroken;
        a.ir_cm1 = Some("1745, ".repeat(400));
        a.formula = "C120H200N40O60S4".repeat(6);
        let mut b = compound(&"9".repeat(300), "");
        b.formula.clear();
        let mut doc = document(vec![a, b]);
        doc.manuscript_title = "Total Synthesis of a Remarkably Long Title ".repeat(12);
        doc.authors = (0..80).map(|i| format!("Author Number{i}")).collect();
        for journal in [
            SiJournalPreset::JacsAcs,
            SiJournalPreset::OrgLett,
            SiJournalPreset::AngewWiley,
            SiJournalPreset::Rsc,
            SiJournalPreset::NatureChem,
        ] {
            doc.journal = journal;
            with_plan(&doc, |plan, ts| {
                let style = journal.page_style();
                let mut words = 0;
                for (i, page) in plan.pages.iter().enumerate() {
                    let area = style.page_box(page.landscape);
                    let furniture = page_furniture(&doc, &style, page, i, ts);
                    let extra = PlannedPage {
                        ops: furniture,
                        ..PlannedPage::default()
                    };
                    for l in labels(page).chain(labels(&extra)) {
                        let w = ts.width(&l.text, l.size_pt, l.bold);
                        let x0 = match l.align {
                            TextAlign::Left => l.x,
                            TextAlign::Center => l.x - 0.5 * w,
                            TextAlign::Right => l.x - w,
                        };
                        let text = l.text.plain_text();
                        assert!(
                            x0 >= area.left - 0.5 && x0 + w <= area.right + 0.5,
                            "{journal:?} S{}: `{text}` spans {x0:.1}..{:.1}",
                            i + 1,
                            x0 + w
                        );
                        assert!(l.y > 0.0 && l.y < area.page_h);
                    }
                    for l in labels(page) {
                        assert!(l.y >= area.top && l.y <= area.bottom + 0.5);
                        let text = l.text.plain_text();
                        words += text.split(' ').filter(|w| w.starts_with("word")).count();
                    }
                }
                assert_eq!(words, 1500, "paragraph words lost during pagination");
            });
        }
    }

    /// Corresponding-author asterisks are literal, not a pair of italic markers.
    #[test]
    fn author_markers_survive_and_affiliations_are_superscripts() {
        let mut doc = document(Vec::new());
        doc.authors = vec!["Jane Doe*".to_owned(), " ".to_owned(), "John Roe^{a}*".to_owned()];
        with_plan(&doc, |plan, _| {
            let authors = labels(&plan.pages[0])
                .find(|l| l.text.plain_text().contains("Jane"))
                .expect("author line");
            assert_eq!(authors.text.plain_text(), "Jane Doe*, John Roea*");
            assert!(authors.text.runs.iter().all(|r| !r.italic));
            let marker = authors.text.runs.iter().find(|r| r.text == "a").expect("a");
            assert_eq!(marker.script, TextScript::Super);
        });
    }

    #[test]
    fn mass_errors_and_spectrum_descriptions() {
        assert_eq!(
            mass_error_ppm(Some(200.0), Some(200.001)).map(format_ppm_error),
            Some("+5.0".to_owned())
        );
        assert_eq!(
            mass_error_ppm(Some(151.0754), Some(151.0750)).map(format_ppm_error),
            Some("−2.6".to_owned())
        );
        assert_eq!(format_ppm_error(-0.01), "0.0");
        assert_eq!(mass_error_ppm(Some(0.0), Some(1.0)), None);
        assert_eq!(mass_error_ppm(None, Some(1.0)), None);

        assert_eq!(dept_tag("1a DEPT-135").as_deref(), Some("DEPT-135"));
        assert_eq!(dept_tag("dept90 of 1a").as_deref(), Some("DEPT-90"));
        assert_eq!(dept_tag("DEPTQ").as_deref(), Some("DEPTQ"));
        assert_eq!(dept_tag("DEPT 126 MHz").as_deref(), Some("DEPT"));
        assert_eq!(dept_tag("Dept. of Chemistry"), None);
        assert_eq!(dept_tag("in-depth study"), None);
        assert_eq!(
            describe_spectrum_1d(&spec_1d("DEPT-135", "13C")).plain_text(),
            "13C DEPT-135 NMR (500 MHz, CDCl3)"
        );
        assert_eq!(
            describe_spectrum_2d(&spec_2d()).plain_text(),
            "1H–13C HSQC (500/126 MHz)"
        );
    }

    /// Every element of the richest 1D figures reaches the plate with its color, translucency
    /// and dash pattern, so new 1D features cannot disappear from the SI unnoticed.
    #[test]
    fn plates_replay_every_element_of_every_1d_figure_mode() {
        let inset = |lo: f64, hi: f64| SpectrumInsetSpec {
            ppm_min: lo,
            ppm_max: hi,
            title: Some("zoom".to_owned()),
            box_norm: None,
        };
        for stack_mode in [
            SpectrumStackExportMode::Single,
            SpectrumStackExportMode::Overlay,
            SpectrumStackExportMode::Stacked,
        ] {
            let mut spec = spec_1d("rich", "1H");
            spec.stack_mode = stack_mode;
            spec.overlay_traces = vec![SpectrumOverlayExportTrace {
                label: "crude".to_owned(),
                color_rgba: 0x0072_B280,
                ppm_axis: spec.ppm_axis.clone(),
                intensities: spec.intensity.clone(),
                ..SpectrumOverlayExportTrace::default()
            }];
            spec.zoom_inset = Some(inset(0.2, 0.6));
            spec.extra_insets = vec![inset(1.4, 1.8)];
            spec.impurity_marks = vec![SpectrumImpurityMark {
                ppm: 1.56,
                label: "H2O".to_owned(),
            }];
            let sized = SpectrumExportSpec {
                width_pt: 500.0,
                height_pt: 400.0,
                transparent_bg: true,
                ..spec.clone()
            };
            let svg = render_spectrum_svg(&sized).expect("SVG");
            let ops = plot_ops_1d(&spec, 500.0, 400.0).expect("replay");
            let drawn = ["<rect ", "<path ", "<text "]
                .iter()
                .map(|t| svg.matches(t).count())
                .sum::<usize>();
            assert_eq!(ops.len(), drawn, "{stack_mode:?}");
            let paths = || {
                ops.iter().filter_map(|op| match op {
                    DrawOp::Path(p) => Some(p),
                    _ => None,
                })
            };
            let dashed = paths().filter(|p| p.dash == Some([2.5, 2.0])).count();
            assert_eq!(dashed, svg.matches("stroke-dasharray=\"2.5,2.0\"").count());
            let translucent = paths().filter(|p| p.stroke_rgba == 0x0072_B280).count();
            assert_eq!(translucent, svg.matches("stroke=\"#0072b2\"").count());
            assert_eq!(translucent > 0, stack_mode != SpectrumStackExportMode::Single);
        }
    }

    #[test]
    fn unknown_spectrum_artwork_is_rejected_instead_of_dropped() {
        let meta = RichText::default();
        for svg in [
            "<svg><circle r=\"1\"/></svg>",
            "<svg><path d=\"M0 0C1 1 2 2 3 3\" stroke=\"#000000\" stroke-width=\"1\"/></svg>",
            "<svg><rect x=\"0\"/></svg>",
            "<svg><g transform=\"scale(2)\"/></svg>",
            "not xml",
        ] {
            assert!(replay_spectrum_svg(svg, "", &meta).is_err(), "{svg}");
        }
    }
}
