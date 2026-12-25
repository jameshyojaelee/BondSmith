#![forbid(unsafe_code)]
//! Zero-ML, pure-Rust, WASM-safe born-digital PDF 1.4+ and SVG vector capture engine.
//!
//! Extracts vector primitives (`<line>`, `<polyline>`, `<polygon>`, `<path>`, `<text>`, `transform`,
//! and PDF `/FlateDecode` or uncompressed streams with `cm`, `q`/`Q`, `m`, `l`, `re`, `c`, `h`,
//! `S`/`s`/`f`/`f*`/`B`, `BT`/`ET`/`Tm`/`Td`/`Tj`/`TJ`) to reconstruct chemical `SceneGraph`s
//! under strict `ADV-1`/`ADV-4` stereo certainty gates and digitize 1D NMR spectra (`<= 0.01 ppm`,
//! unconditionally stamped non-quantitative).

use std::collections::{BTreeMap, BTreeSet};
use std::io::Read as _;

use chem_model::{
    ArrowId, ArrowKind, AtomId, BondId, BondOrder, BondStereo, DEFAULT_STYLE_ID, Point2D, RichText,
    SceneAtom, SceneBond, SceneGraph, SchemeArrow,
};
use flate2::read::ZlibDecoder;
use thiserror::Error;

use crate::pdf::extract_scene_from_pdf;
use crate::svg::extract_scene_from_svg;

pub const DEFAULT_ACS_BOND_LENGTH_PT: f64 = 14.4;
pub const STEREO_CERTAINTY_THRESHOLD: f64 = 0.90;
pub const SPECTRUM_PROVENANCE_WATERMARK: &str = "[Visual Overlay Only — Non-Quantitative]";
pub const MAX_PDF_STREAM_DECOMPRESSED_BYTES: usize = 32 * 1024 * 1024;
pub const MAX_PDF_TOTAL_DECOMPRESSED_BYTES: usize = 64 * 1024 * 1024;
const MAX_PDF_STREAMS: usize = 512;
const MAX_GSTATE_DEPTH: usize = 64;

#[derive(Debug, Error)]
pub enum CaptureError {
    #[error("invalid or unsupported PDF input: {0}")] InvalidPdf(String),
    #[error("invalid SVG input: {0}")] InvalidSvg(String),
    #[error("PDF decompression bomb limit exceeded ({0} bytes)")] DecompressionBomb(usize),
    #[error("no chemical vector geometry detected in input")] EmptyGeometry,
    #[error("unable to locate horizontal ppm axis line in spectrum")] MissingPpmAxis,
    #[error("fewer than two monotonically decreasing numeric ppm ticks found ({0} found)")] InsufficientAxisTicks(usize),
    #[error("unable to locate spectral trace polyline inside plot box")] MissingSpectralTrace,
    #[error("reconstructed scene failed validation: {0}")] SceneValidation(String),
}

/// 2D point in unified top-down page coordinates (typographic points).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct VecPt { pub x: f64, pub y: f64 }

impl VecPt {
    #[must_use]
    pub const fn new(x: f64, y: f64) -> Self { Self { x, y } }
    fn sub(self, o: Self) -> Self { Self::new(self.x - o.x, self.y - o.y) }
    fn add(self, o: Self) -> Self { Self::new(self.x + o.x, self.y + o.y) }
    fn scale(self, s: f64) -> Self { Self::new(self.x * s, self.y * s) }
    fn mid(self, o: Self) -> Self { Self::new(0.5 * (self.x + o.x), 0.5 * (self.y + o.y)) }
    fn dot(self, o: Self) -> f64 { self.x * o.x + self.y * o.y }
    fn cross(self, o: Self) -> f64 { self.x * o.y - self.y * o.x }
    fn len(self) -> f64 { self.x.hypot(self.y) }
    fn dist(self, o: Self) -> f64 { self.sub(o).len() }
    fn is_finite(self) -> bool { self.x.is_finite() && self.y.is_finite() }
    fn norm(self) -> Self { let l = self.len(); if l > 1e-12 { self.scale(1.0 / l) } else { Self::new(1.0, 0.0) } }
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Affine2D([f64; 6]);

impl Affine2D {
    const fn identity() -> Self { Self([1.0, 0.0, 0.0, 1.0, 0.0, 0.0]) }
    fn translate(tx: f64, ty: f64) -> Self { Self([1.0, 0.0, 0.0, 1.0, tx, ty]) }
    fn scale(sx: f64, sy: f64) -> Self { Self([sx, 0.0, 0.0, sy, 0.0, 0.0]) }
    fn rotate_deg(deg: f64) -> Self { let (s, c) = deg.to_radians().sin_cos(); Self([c, s, -s, c, 0.0, 0.0]) }
    fn mul(self, o: Self) -> Self {
        let ([a, b, c, d, e, f], [oa, ob, oc, od, oe, of]) = (self.0, o.0);
        Self([a * oa + c * ob, b * oa + d * ob, a * oc + c * od, b * oc + d * od, a * oe + c * of + e, b * oe + d * of + f])
    }
    fn apply(self, p: VecPt) -> VecPt { let [a, b, c, d, e, f] = self.0; VecPt::new(a * p.x + c * p.y + e, b * p.x + d * p.y + f) }
    fn scale_mag(self) -> f64 { let [a, b, c, d, _, _] = self.0; 0.5 * (a.hypot(b) + c.hypot(d)) }
}

#[derive(Clone, Debug, PartialEq)]
pub struct VectorSegment { pub p0: VecPt, pub p1: VecPt, pub stroke_width: f64, pub dashed: bool }
#[derive(Clone, Debug, PartialEq)]
pub struct VectorPolyline { pub points: Vec<VecPt>, pub stroke_width: f64, pub closed: bool, pub has_curves: bool }
#[derive(Clone, Debug, PartialEq)]
pub struct VectorPolygon { pub points: Vec<VecPt>, pub has_curves: bool }
#[derive(Clone, Debug, PartialEq)]
pub struct VectorText { pub text: String, pub x: f64, pub y: f64, pub font_size: f64, pub anchor_center: bool }
#[derive(Clone, Debug, Default, PartialEq)]
pub struct VectorPrimitives {
    pub segments: Vec<VectorSegment>, pub polylines: Vec<VectorPolyline>,
    pub polygons: Vec<VectorPolygon>, pub texts: Vec<VectorText>,
    pub page_width: f64, pub page_height: f64,
}
impl VectorPrimitives {
    #[must_use]
    pub fn total_count(&self) -> usize { self.segments.len() + self.polylines.len() + self.polygons.len() + self.texts.len() }
}
/// Strict `ADV-1` / `ADV-4` amber review flag category.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CaptureFlagKind { AmberVerifyStereo, AmbiguousWedgeApex, OutlinedGlyphUnresolved, ClippedLabel, DenseCrossing }
#[derive(Clone, Debug, PartialEq)]
pub struct CaptureFlag {
    pub kind: CaptureFlagKind, pub atom_id: Option<AtomId>, pub bond_id: Option<BondId>,
    pub position: Point2D, pub certainty: f64, pub message: String,
}
impl CaptureFlag {
    fn new(kind: CaptureFlagKind, atom_id: Option<AtomId>, bond_id: Option<BondId>, position: Point2D, certainty: f64, msg: impl Into<String>) -> Self {
        Self { kind, atom_id, bond_id, position, certainty, message: msg.into() }
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct CaptureConfidence { pub overall: f64, pub stereo_min_certainty: f64, pub used_embedded_scene_ir: bool, pub requires_amber_review: bool }
#[derive(Clone, Debug, PartialEq)]
pub struct CapturedStructure {
    pub scene: SceneGraph, pub confidence: CaptureConfidence, pub amber_flags: Vec<CaptureFlag>,
    pub detected_bond_length_pt: f64, pub primitives_extracted: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct DigitizedSpectrum {
    pub ppm: Vec<f64>, pub intensity: Vec<f64>, pub ppm_min: f64, pub ppm_max: f64,
    pub axis_ticks: Vec<(f64, f64)>, pub calibration_rms_ppm: f64,
    pub provenance_watermark: String, pub allow_quantitative_analysis: bool,
}
impl DigitizedSpectrum {
    #[must_use]
    pub fn has_valid_non_quantitative_guardrail(&self) -> bool { !self.allow_quantitative_analysis && self.provenance_watermark == SPECTRUM_PROVENANCE_WATERMARK }
}

// =================================================================================================
// 1. SVG Vector Primitive Extractor
// =================================================================================================
#[derive(Clone, Debug)]
struct SvgPaintState { ctm: Affine2D, fill_none: bool, stroke_none: bool, stroke_width: f64, dashed: bool }
impl Default for SvgPaintState {
    fn default() -> Self { Self { ctm: Affine2D::identity(), fill_none: false, stroke_none: true, stroke_width: 0.6, dashed: false } }
}

/// Extracts vector primitives from an SVG string (pure-Rust, zero-ML, WASM-safe).
pub fn extract_svg_primitives(svg: &str) -> Result<VectorPrimitives, CaptureError> {
    if !svg.contains("<svg") { return Err(CaptureError::InvalidSvg("missing <svg> root element".to_owned())); }
    let (mut out, mut stack, mut i) = (VectorPrimitives::default(), vec![SvgPaintState::default()], 0usize);

    while let Some(rel_lt) = svg[i..].find('<') {
        i += rel_lt;
        if let Some(skip) = skip_xml_block(&svg[i..]) { i += skip; continue; }
        let Some(tag_end) = find_xml_tag_end(svg, i) else { break };
        let trimmed = svg[i + 1..tag_end].trim();
        let next_pos = tag_end + 1;

        if let Some(close) = trimmed.strip_prefix('/') {
            if matches!(close.split_whitespace().next().unwrap_or(""), "g" | "svg") && stack.len() > 1 { stack.pop(); }
            i = next_pos;
            continue;
        }
        let self_closing = trimmed.ends_with('/');
        let body = trimmed.strip_suffix('/').unwrap_or(trimmed).trim();
        let (tag, attr_str) = body.find(|c: char| c.is_ascii_whitespace()).map_or((body, ""), |p| (&body[..p], &body[p..]));
        let attrs = parse_xml_attrs(attr_str);
        let st = apply_svg_state(stack.last().expect("stack"), &attrs);
        let sw = st.stroke_width * st.ctm.scale_mag();

        match tag {
            "svg" => {
                if let Some(vb) = attrs.get("viewBox").or_else(|| attrs.get("viewbox")) {
                    let n = parse_number_list(vb);
                    if n.len() >= 4 { (out.page_width, out.page_height) = (n[2].abs(), n[3].abs()); }
                }
                if out.page_width <= 0.0 { out.page_width = attr_f64(&attrs, "width").unwrap_or(0.0); }
                if out.page_height <= 0.0 { out.page_height = attr_f64(&attrs, "height").unwrap_or(0.0); }
                if !self_closing { stack.push(st); }
            }
            "g" => if !self_closing { stack.push(st); },
            "line" => if let (Some(x1), Some(y1), Some(x2), Some(y2)) = (attr_f64(&attrs, "x1"), attr_f64(&attrs, "y1"), attr_f64(&attrs, "x2"), attr_f64(&attrs, "y2")) {
                let (p0, p1) = (st.ctm.apply(VecPt::new(x1, y1)), st.ctm.apply(VecPt::new(x2, y2)));
                if p0.is_finite() && p1.is_finite() && p0.dist(p1) > 1e-4 {
                    out.segments.push(VectorSegment { p0, p1, stroke_width: sw, dashed: st.dashed });
                }
            },
            "polyline" | "polygon" => if let Some(ps) = attrs.get("points") {
                let nums = parse_number_list(ps);
                let pts: Vec<VecPt> = nums.as_chunks::<2>().0.iter()
                    .map(|c| st.ctm.apply(VecPt::new(c[0], c[1]))).filter(|p| p.is_finite()).collect();
                let closed = tag == "polygon";
                emit_subpath(pts, closed, false, closed && !st.fill_none, !st.stroke_none || !closed, sw, st.dashed, &mut out);
            },
            "rect" => if let (Some(w), Some(h)) = (attr_f64(&attrs, "width"), attr_f64(&attrs, "height")) && w > 0.0 && h > 0.0 && !st.stroke_none {
                let (x, y) = (attr_f64(&attrs, "x").unwrap_or(0.0), attr_f64(&attrs, "y").unwrap_or(0.0));
                let pts = [(x, y), (x + w, y), (x + w, y + h), (x, y + h)].into_iter().map(|(a, b)| st.ctm.apply(VecPt::new(a, b))).collect();
                out.polylines.push(VectorPolyline { points: pts, stroke_width: sw, closed: true, has_curves: false });
            },
            "path" => if let Some(d) = attrs.get("d") { parse_svg_path_into(d, &st, &mut out); },
            "text" if !self_closing => if let Some(rc) = svg[next_pos..].find("</text>") {
                let content = unescape_xml(&strip_inner_tags(&svg[next_pos..next_pos + rc])).trim().to_owned();
                if !content.is_empty() {
                    let p = st.ctm.apply(VecPt::new(attr_f64(&attrs, "x").unwrap_or(0.0), attr_f64(&attrs, "y").unwrap_or(0.0)));
                    let fs = (attr_f64(&attrs, "font-size").unwrap_or(10.0) * st.ctm.scale_mag()).max(2.0);
                    let anchor_center = attrs.get("text-anchor").is_some_and(|a| a.trim() == "middle");
                    out.texts.push(VectorText { text: content, x: p.x, y: p.y, font_size: fs, anchor_center });
                }
                i = next_pos + rc + 7;
                continue;
            },
            _ => {}
        }
        i = next_pos;
    }
    infer_page_bounds(&mut out);
    Ok(out)
}

fn skip_xml_block(r: &str) -> Option<usize> {
    if r.starts_with("<!--") { Some(r.find("-->").map_or(r.len(), |e| e + 3)) }
    else if r.starts_with("<?") || r.starts_with("<!") { Some(r.find('>').map_or(r.len(), |e| e + 1)) }
    else if r.starts_with("<metadata") { Some(r.find("</metadata>").map_or(r.len(), |e| e + 11)) }
    else if r.starts_with("<defs") { Some(r.find("</defs>").map_or(r.len(), |e| e + 7)) }
    else { None }
}

fn apply_svg_state(parent: &SvgPaintState, attrs: &BTreeMap<String, String>) -> SvgPaintState {
    let mut s = parent.clone();
    if let Some(tf) = attrs.get("transform") { s.ctm = s.ctm.mul(parse_svg_transform(tf)); }
    if let Some(f) = attrs.get("fill") { s.fill_none = f.trim().eq_ignore_ascii_case("none"); }
    if let Some(st) = attrs.get("stroke") { s.stroke_none = st.trim().eq_ignore_ascii_case("none"); }
    if let Some(sw) = attr_f64(attrs, "stroke-width") { s.stroke_width = sw; }
    if let Some(d) = attrs.get("stroke-dasharray") { s.dashed = !d.trim().is_empty() && !d.trim().eq_ignore_ascii_case("none"); }
    s
}

fn parse_svg_transform(spec: &str) -> Affine2D {
    let (mut m, mut rest) = (Affine2D::identity(), spec);
    while let Some(open) = rest.find('(') {
        let name = rest[..open].trim().trim_start_matches(',').split_whitespace().last().unwrap_or("");
        let Some(close) = rest[open + 1..].find(')') else { break };
        let a = parse_number_list(&rest[open + 1..open + 1 + close]);
        let step = match name {
            "matrix" if a.len() >= 6 => Affine2D([a[0], a[1], a[2], a[3], a[4], a[5]]),
            "translate" if !a.is_empty() => Affine2D::translate(a[0], a.get(1).copied().unwrap_or(0.0)),
            "scale" if !a.is_empty() => Affine2D::scale(a[0], a.get(1).copied().unwrap_or(a[0])),
            "rotate" if !a.is_empty() => {
                let r = Affine2D::rotate_deg(a[0]);
                if a.len() >= 3 { Affine2D::translate(a[1], a[2]).mul(r).mul(Affine2D::translate(-a[1], -a[2])) } else { r }
            }
            _ => Affine2D::identity(),
        };
        m = m.mul(step);
        rest = &rest[open + close + 2..];
    }
    m
}

fn parse_svg_path_into(d: &str, st: &SvgPaintState, out: &mut VectorPrimitives) {
    let (b, mut i, mut cmd, mut cur, mut start) = (d.as_bytes(), 0usize, b'M', VecPt::default(), VecPt::default());
    let (mut pts, mut curves, sw) = (Vec::<VecPt>::new(), false, st.stroke_width * st.ctm.scale_mag());
    let flush = |pts: &mut Vec<VecPt>, closed: bool, curves: &mut bool, out: &mut VectorPrimitives| {
        let tp: Vec<VecPt> = pts.drain(..).map(|p| st.ctm.apply(p)).collect();
        emit_subpath(tp, closed, *curves, !st.fill_none && (st.stroke_none || closed), !st.stroke_none, sw, st.dashed, out);
        *curves = false;
    };
    while i < b.len() {
        skip_path_sep(b, &mut i);
        if i >= b.len() { break; }
        if b[i].is_ascii_alphabetic() {
            cmd = b[i];
            i += 1;
            if matches!(cmd, b'Z' | b'z') { flush(&mut pts, true, &mut curves, out); cur = start; continue; }
        }
        let rel = cmd.is_ascii_lowercase();
        let pt = |x: f64, y: f64, base: VecPt| if rel { VecPt::new(base.x + x, base.y + y) } else { VecPt::new(x, y) };
        match cmd {
            b'M' | b'm' => {
                let Some([x, y]) = next_n_path_f64::<2>(d, &mut i) else { break };
                flush(&mut pts, false, &mut curves, out);
                cur = pt(x, y, cur); start = cur; pts.push(cur); cmd = if rel { b'l' } else { b'L' };
            }
            b'L' | b'l' => { let Some([x, y]) = next_n_path_f64::<2>(d, &mut i) else { break }; cur = pt(x, y, cur); pts.push(cur); }
            b'H' | b'h' => { let Some(x) = next_path_f64(d, &mut i) else { break }; cur.x = if rel { cur.x + x } else { x }; pts.push(cur); }
            b'V' | b'v' => { let Some(y) = next_path_f64(d, &mut i) else { break }; cur.y = if rel { cur.y + y } else { y }; pts.push(cur); }
            b'C' | b'c' => {
                let Some(n) = next_n_path_f64::<6>(d, &mut i) else { break };
                let p3 = pt(n[4], n[5], cur);
                sample_cubic(cur, pt(n[0], n[1], cur), pt(n[2], n[3], cur), p3, &mut pts);
                cur = p3; curves = true;
            }
            b'Q' | b'q' => {
                let Some(n) = next_n_path_f64::<4>(d, &mut i) else { break };
                let (c1, p2) = (pt(n[0], n[1], cur), pt(n[2], n[3], cur));
                // Elevate quadratic Bezier to cubic and sample cleanly.
                let q1 = cur.add(c1.sub(cur).scale(2.0 / 3.0));
                let q2 = p2.add(c1.sub(p2).scale(2.0 / 3.0));
                sample_cubic(cur, q1, q2, p2, &mut pts);
                cur = p2; curves = true;
            }
            _ => { let _ = next_path_f64(d, &mut i); }
        }
    }
    flush(&mut pts, false, &mut curves, out);
}

#[allow(clippy::too_many_arguments)]
fn emit_subpath(tp: Vec<VecPt>, closed: bool, has_curves: bool, do_fill: bool, do_stroke: bool, sw: f64, dashed: bool, out: &mut VectorPrimitives) {
    if tp.len() < 2 { return; }
    if do_fill && tp.len() >= 3 { out.polygons.push(VectorPolygon { points: tp.clone(), has_curves }); }
    if do_stroke {
        if tp.len() == 2 && !closed {
            out.segments.push(VectorSegment { p0: tp[0], p1: tp[1], stroke_width: sw, dashed });
        } else {
            out.polylines.push(VectorPolyline { points: tp, stroke_width: sw, closed, has_curves });
        }
    }
}

fn sample_cubic(p0: VecPt, p1: VecPt, p2: VecPt, p3: VecPt, pts: &mut Vec<VecPt>) {
    for s in 1..=4 {
        let (t, mt) = (f64::from(s) / 4.0, 1.0 - f64::from(s) / 4.0);
        pts.push(VecPt::new(
            mt.powi(3) * p0.x + 3.0 * mt * mt * t * p1.x + 3.0 * mt * t * t * p2.x + t.powi(3) * p3.x,
            mt.powi(3) * p0.y + 3.0 * mt * mt * t * p1.y + 3.0 * mt * t * t * p2.y + t.powi(3) * p3.y,
        ));
    }
}

// =================================================================================================
// 2. PDF 1.4+ Content Stream Extractor (Zero-ML, Decompression-Bomb Guarded)
// =================================================================================================
#[derive(Clone, Debug)]
enum PdfTok { Num(f64), Str(String), Arr(Vec<PdfTok>), Op(String) }
#[derive(Clone, Debug)]
struct PdfGState { ctm: Affine2D, line_width: f64, dashed: bool, font_size: f64, text_leading: f64 }
impl Default for PdfGState {
    fn default() -> Self { Self { ctm: Affine2D::identity(), line_width: 0.6, dashed: false, font_size: 10.0, text_leading: 12.0 } }
}
/// Extracts vector primitives from a born-digital PDF 1.4+ byte buffer (pure-Rust, WASM-safe).
pub fn extract_pdf_primitives(pdf_bytes: &[u8]) -> Result<VectorPrimitives, CaptureError> {
    if !pdf_bytes.windows(5).take(1024).any(|w| w == b"%PDF-") { return Err(CaptureError::InvalidPdf("missing %PDF- header".to_owned())); }
    let mut out = VectorPrimitives::default();
    if let Some((w, h)) = parse_pdf_mediabox(pdf_bytes) { (out.page_width, out.page_height) = (w, h); }
    for content in &extract_pdf_content_streams(pdf_bytes)? { interpret_pdf_content_stream(content, &mut out); }
    let flip_h = if out.page_height > 0.0 { out.page_height } else { prims_max_xy(&out).1 };
    if flip_h > 0.0 {
        for s in &mut out.segments { s.p0.y = flip_h - s.p0.y; s.p1.y = flip_h - s.p1.y; }
        for pt in out.polylines.iter_mut().flat_map(|l| &mut l.points).chain(out.polygons.iter_mut().flat_map(|g| &mut g.points)) { pt.y = flip_h - pt.y; }
        for t in &mut out.texts { t.y = flip_h - t.y; }
    }
    infer_page_bounds(&mut out);
    Ok(out)
}
fn parse_pdf_mediabox(pdf: &[u8]) -> Option<(f64, f64)> {
    let pos = pdf.windows(9).position(|w| w == b"/MediaBox")?;
    let tail = &pdf[pos + 9..pdf.len().min(pos + 128)];
    let open = tail.iter().position(|&b| b == b'[')?;
    let close = tail[open + 1..].iter().position(|&b| b == b']')?;
    let n = parse_number_list(std::str::from_utf8(&tail[open + 1..open + 1 + close]).ok()?);
    (n.len() >= 4).then(|| ((n[2] - n[0]).abs(), (n[3] - n[1]).abs()))
}
fn extract_pdf_content_streams(pdf: &[u8]) -> Result<Vec<Vec<u8>>, CaptureError> {
    let (mut out, mut total, mut pos) = (Vec::new(), 0usize, 0usize);
    while pos < pdf.len() && out.len() < MAX_PDF_STREAMS {
        let Some(rel) = pdf[pos..].windows(6).position(|w| w == b"stream") else { break };
        let (kw, after) = (pos + rel, pos + rel + 6);
        let eol = if pdf.get(after..after + 2) == Some(b"\r\n") { 2 } else if matches!(pdf.get(after), Some(b'\n' | b'\r')) { 1 } else { 0 };
        if (kw > 0 && pdf[kw - 1].is_ascii_alphanumeric()) || eol == 0 { pos = after; continue; }
        let ds = after + eol;
        let Some(re) = pdf[ds..].windows(9).position(|w| w == b"endstream") else { break };
        let mut de = ds + re;
        if de > ds && pdf[de - 1] == b'\n' { de -= 1; }
        if de > ds && pdf[de - 1] == b'\r' { de -= 1; }
        pos = ds + re + 9;
        let dict = String::from_utf8_lossy(&pdf[kw.saturating_sub(512)..kw]);
        if ["/Subtype /XML", "/Type /Metadata", "/Subtype /Image", "/Length1", "/Subtype /Type1C", "/Subtype /CIDFontType0C", "/ToUnicode"].iter().any(|k| dict.contains(k)) { continue; }
        let (raw, flate) = (&pdf[ds..de], dict.contains("/FlateDecode"));
        if dict.contains("/Filter") && !flate { continue; }
        let decoded = if flate {
            let mut buf = Vec::new();
            let res = ZlibDecoder::new(raw).take(MAX_PDF_STREAM_DECOMPRESSED_BYTES as u64 + 1).read_to_end(&mut buf);
            if buf.len() > MAX_PDF_STREAM_DECOMPRESSED_BYTES { return Err(CaptureError::DecompressionBomb(buf.len())); }
            match res { Ok(_) => buf, Err(_) => continue }
        } else {
            if raw.len() > MAX_PDF_STREAM_DECOMPRESSED_BYTES { return Err(CaptureError::DecompressionBomb(raw.len())); }
            raw.to_vec()
        };
        total = total.saturating_add(decoded.len());
        if total > MAX_PDF_TOTAL_DECOMPRESSED_BYTES { return Err(CaptureError::DecompressionBomb(total)); }
        if !decoded.is_empty() { out.push(decoded); }
    }
    Ok(out)
}

fn interpret_pdf_content_stream(stream: &[u8], out: &mut VectorPrimitives) {
    let (mut stack, mut ops, mut sp) = (vec![PdfGState::default()], Vec::<PdfTok>::new(), Vec::<(Vec<VecPt>, bool, bool)>::new());
    let (mut cur, mut curves, mut pt) = (Vec::<VecPt>::new(), false, VecPt::default());
    let (mut in_txt, mut tm, mut tlm) = (false, Affine2D::identity(), Affine2D::identity());
    let commit = |pts: &mut Vec<VecPt>, cv: &mut bool, cl: bool, sp: &mut Vec<(Vec<VecPt>, bool, bool)>| {
        if pts.len() >= 2 { sp.push((std::mem::take(pts), cl, *cv)); } else { pts.clear(); }
        *cv = false;
    };

    for tok in tokenize_pdf_stream(stream) {
        let PdfTok::Op(op) = tok else { ops.push(tok); continue; };
        if op == "q" { if stack.len() < MAX_GSTATE_DEPTH { stack.push(stack.last().expect("gs").clone()); } ops.clear(); continue; }
        if op == "Q" { if stack.len() > 1 { stack.pop(); } ops.clear(); continue; }
        let gs = stack.last_mut().expect("gs");
        match op.as_str() {
            "cm" => if let Some(a) = pop_nums::<6>(&ops) { gs.ctm = gs.ctm.mul(Affine2D(a)); },
            "w" => if let Some([w]) = pop_nums::<1>(&ops) && w > 0.0 { gs.line_width = w; },
            "d" => if let Some(PdfTok::Arr(a)) = ops.first() { gs.dashed = !a.is_empty(); },
            "m" => if let Some([x, y]) = pop_nums::<2>(&ops) { commit(&mut cur, &mut curves, false, &mut sp); pt = VecPt::new(x, y); cur.push(pt); },
            "l" => if let Some([x, y]) = pop_nums::<2>(&ops) { pt = VecPt::new(x, y); cur.push(pt); },
            "c" => if let Some([x1, y1, x2, y2, x3, y3]) = pop_nums::<6>(&ops) {
                sample_cubic(pt, VecPt::new(x1, y1), VecPt::new(x2, y2), VecPt::new(x3, y3), &mut cur); pt = VecPt::new(x3, y3); curves = true;
            },
            "v" => if let Some([x2, y2, x3, y3]) = pop_nums::<4>(&ops) {
                sample_cubic(pt, pt, VecPt::new(x2, y2), VecPt::new(x3, y3), &mut cur); pt = VecPt::new(x3, y3); curves = true;
            },
            "y" => if let Some([x1, y1, x3, y3]) = pop_nums::<4>(&ops) {
                let p3 = VecPt::new(x3, y3); sample_cubic(pt, VecPt::new(x1, y1), p3, p3, &mut cur); pt = p3; curves = true;
            },
            "re" => if let Some([x, y, w, h]) = pop_nums::<4>(&ops) {
                commit(&mut cur, &mut curves, false, &mut sp);
                sp.push((vec![VecPt::new(x, y), VecPt::new(x + w, y), VecPt::new(x + w, y + h), VecPt::new(x, y + h)], true, false));
            },
            "h" => commit(&mut cur, &mut curves, true, &mut sp),
            "S" | "s" | "f" | "F" | "f*" | "B" | "B*" | "b" | "b*" | "n" => {
                commit(&mut cur, &mut curves, matches!(op.as_str(), "s" | "b" | "b*"), &mut sp);
                let do_s = matches!(op.as_str(), "S" | "s" | "B" | "B*" | "b" | "b*");
                let do_f = matches!(op.as_str(), "f" | "F" | "f*" | "B" | "B*" | "b" | "b*");
                let sw = gs.line_width * gs.ctm.scale_mag();
                for (pts, cl, cv) in sp.drain(..) {
                    emit_subpath(pts.into_iter().map(|p| gs.ctm.apply(p)).collect(), cl, cv, do_f, do_s, sw, gs.dashed, out);
                }
            }
            "BT" => { in_txt = true; tm = Affine2D::identity(); tlm = Affine2D::identity(); }
            "ET" => in_txt = false,
            "Tf" => if let Some(PdfTok::Num(sz)) = ops.last() { gs.font_size = sz.abs().max(1.0); },
            "TL" => if let Some([tl]) = pop_nums::<1>(&ops) { gs.text_leading = tl; },
            "Tm" if in_txt => if let Some(a) = pop_nums::<6>(&ops) { tm = Affine2D(a); tlm = tm; },
            "Td" | "TD" if in_txt => if let Some([tx, ty]) = pop_nums::<2>(&ops) {
                if op == "TD" { gs.text_leading = -ty; }
                tlm = tlm.mul(Affine2D::translate(tx, ty)); tm = tlm;
            },
            "T*" if in_txt => { tlm = tlm.mul(Affine2D::translate(0.0, -gs.text_leading)); tm = tlm; }
            "Tj" | "'" | "\"" if in_txt => {
                if op != "Tj" { tlm = tlm.mul(Affine2D::translate(0.0, -gs.text_leading)); tm = tlm; }
                if let Some(PdfTok::Str(s)) = ops.last() { emit_pdf_text(s, gs, &mut tm, out); }
            }
            "TJ" if in_txt => if let Some(PdfTok::Arr(items)) = ops.last() {
                let mut chunk = String::new();
                for it in items {
                    match it {
                        PdfTok::Str(s) => chunk.push_str(s),
                        PdfTok::Num(k) if *k < -600.0 => {
                            if !chunk.trim().is_empty() { emit_pdf_text(&chunk, gs, &mut tm, out); chunk.clear(); }
                            tm = tm.mul(Affine2D::translate((-*k / 1000.0) * gs.font_size, 0.0));
                        }
                        PdfTok::Num(k) if *k < -180.0 => chunk.push(' '),
                        _ => {}
                    }
                }
                if !chunk.trim().is_empty() { emit_pdf_text(&chunk, gs, &mut tm, out); }
            },
            _ => {}
        }
        ops.clear();
    }
}

fn emit_pdf_text(raw: &str, gs: &PdfGState, tm: &mut Affine2D, out: &mut VectorPrimitives) {
    let eff = gs.ctm.mul(*tm);
    let pos = eff.apply(VecPt::new(0.0, 0.0));
    let text = raw.trim().to_owned();
    if !text.is_empty() && pos.is_finite() {
        out.texts.push(VectorText { text, x: pos.x, y: pos.y, font_size: (gs.font_size * eff.scale_mag()).max(2.0), anchor_center: false });
    }
    *tm = tm.mul(Affine2D::translate(raw.chars().count() as f64 * gs.font_size * 0.55, 0.0));
}

fn tokenize_pdf_stream(b: &[u8]) -> Vec<PdfTok> {
    let (mut out, mut i) = (Vec::new(), 0usize);
    while i < b.len() {
        skip_pdf_ws(b, &mut i);
        if i >= b.len() { break; }
        match b[i] {
            b'(' => out.push(PdfTok::Str(read_pdf_lit(b, &mut i))),
            b'<' if b.get(i + 1) == Some(&b'<') => {
                i += 2;
                let mut d = 1usize;
                while i + 1 < b.len() && d > 0 {
                    if &b[i..i + 2] == b"<<" { d += 1; i += 2; } else if &b[i..i + 2] == b">>" { d -= 1; i += 2; } else { i += 1; }
                }
            }
            b'<' => out.push(PdfTok::Str(read_pdf_hex(b, &mut i))),
            b'[' => {
                i += 1;
                let mut arr = Vec::new();
                while i < b.len() {
                    skip_pdf_ws(b, &mut i);
                    if i >= b.len() || b[i] == b']' { if i < b.len() { i += 1; } break; }
                    match b[i] {
                        b'(' => arr.push(PdfTok::Str(read_pdf_lit(b, &mut i))),
                        b'<' => arr.push(PdfTok::Str(read_pdf_hex(b, &mut i))),
                        _ => if let Ok(n) = read_pdf_word(b, &mut i).parse::<f64>() && n.is_finite() { arr.push(PdfTok::Num(n)); },
                    }
                }
                out.push(PdfTok::Arr(arr));
            }
            b'/' => { i += 1; let _ = read_pdf_word(b, &mut i); }
            _ => {
                let w = read_pdf_word(b, &mut i);
                if w.is_empty() { i += 1; }
                else if let Ok(n) = w.parse::<f64>() && n.is_finite() { out.push(PdfTok::Num(n)); }
                else { out.push(PdfTok::Op(w)); }
            }
        }
    }
    out
}

fn skip_pdf_ws(b: &[u8], i: &mut usize) {
    while *i < b.len() {
        if b[*i].is_ascii_whitespace() { *i += 1; }
        else if b[*i] == b'%' { while *i < b.len() && !matches!(b[*i], b'\n' | b'\r') { *i += 1; } }
        else { break; }
    }
}
fn read_pdf_word(b: &[u8], i: &mut usize) -> String {
    let s = *i;
    while *i < b.len() && !b[*i].is_ascii_whitespace() && !matches!(b[*i], b'(' | b')' | b'<' | b'>' | b'[' | b']' | b'/' | b'%') { *i += 1; }
    String::from_utf8_lossy(&b[s..*i]).into_owned()
}
fn read_pdf_lit(b: &[u8], i: &mut usize) -> String {
    *i += 1;
    let (mut s, mut depth) = (String::new(), 1usize);
    while *i < b.len() && depth > 0 {
        match b[*i] {
            b'\\' if *i + 1 < b.len() => {
                *i += 1;
                match b[*i] {
                    b'n' => s.push('\n'), b'r' => s.push('\r'), b't' => s.push('\t'),
                    c @ b'0'..=b'7' => {
                        let mut oct = (c - b'0') as u32;
                        for _ in 0..2 { if let Some(&d) = b.get(*i + 1) && (b'0'..=b'7').contains(&d) { *i += 1; oct = oct * 8 + (d - b'0') as u32; } else { break; } }
                        if let Some(ch) = char::from_u32(oct) { s.push(ch); }
                    }
                    o => s.push(o as char),
                }
                *i += 1;
            }
            b'(' => { depth += 1; s.push('('); *i += 1; }
            b')' => { depth -= 1; if depth > 0 { s.push(')'); } *i += 1; }
            o => { s.push(o as char); *i += 1; }
        }
    }
    s
}
fn read_pdf_hex(b: &[u8], i: &mut usize) -> String {
    *i += 1;
    let mut hex = Vec::new();
    while *i < b.len() && b[*i] != b'>' { if b[*i].is_ascii_hexdigit() { hex.push(b[*i]); } *i += 1; }
    if *i < b.len() { *i += 1; }
    if hex.len() % 2 == 1 { hex.push(b'0'); }
    let bytes: Vec<u8> = hex.as_chunks::<2>().0.iter().filter_map(|c| u8::from_str_radix(std::str::from_utf8(c).ok()?, 16).ok()).collect();
    let out: Vec<u8> = if bytes.len() >= 2 && bytes.iter().step_by(2).all(|&x| x == 0) { bytes.into_iter().skip(1).step_by(2).collect() } else { bytes };
    String::from_utf8_lossy(&out).into_owned()
}
fn pop_nums<const N: usize>(ops: &[PdfTok]) -> Option<[f64; N]> {
    if ops.len() < N { return None; }
    let mut res = [0.0; N];
    for (k, slot) in res.iter_mut().enumerate() { let PdfTok::Num(v) = ops[ops.len() - N + k] else { return None }; *slot = v; }
    Some(res)
}

// =================================================================================================
// 3. Vector-to-SceneGraph Chemical Structure & Reaction Scheme Reconstructor
// =================================================================================================
fn embedded_capture(scene: SceneGraph) -> CapturedStructure {
    CapturedStructure {
        scene, amber_flags: Vec::new(), detected_bond_length_pt: DEFAULT_ACS_BOND_LENGTH_PT, primitives_extracted: 0,
        confidence: CaptureConfidence { overall: 1.0, stereo_min_certainty: 1.0, used_embedded_scene_ir: true, requires_amber_review: false },
    }
}
/// Reconstructs a chemical [`SceneGraph`] from SVG (fast-pathing embedded `SceneIR` when present).
pub fn reconstruct_structure_from_svg(svg: &str) -> Result<CapturedStructure, CaptureError> {
    if let Ok(Some(scene)) = extract_scene_from_svg(svg) { return Ok(embedded_capture(scene)); }
    reconstruct_structure_from_primitives(&extract_svg_primitives(svg)?)
}
/// Reconstructs a chemical [`SceneGraph`] from PDF 1.4+ (fast-pathing embedded `SceneIR` when present).
pub fn reconstruct_structure_from_pdf(pdf_bytes: &[u8]) -> Result<CapturedStructure, CaptureError> {
    if let Ok(Some(scene)) = extract_scene_from_pdf(pdf_bytes) { return Ok(embedded_capture(scene)); }
    reconstruct_structure_from_primitives(&extract_pdf_primitives(pdf_bytes)?)
}
#[derive(Clone, Debug)]
struct RawBondEdge { p0: VecPt, p1: VecPt, order: BondOrder, stereo: BondStereo, cert: Option<f64>, ambig: bool }
impl RawBondEdge {
    fn plain(p0: VecPt, p1: VecPt, order: BondOrder) -> Self { Self { p0, p1, order, stereo: BondStereo::None, cert: None, ambig: false } }
    fn stereo(p0: VecPt, p1: VecPt, stereo: BondStereo, cert: f64) -> Self { Self { p0, p1, order: BondOrder::Single, stereo, cert: Some(cert), ambig: cert < STEREO_CERTAINTY_THRESHOLD } }
}
#[derive(Clone, Debug)]
struct LabelAnchor { center: VecPt, half_w: f64, half_h: f64, text: Option<String>, unresolved: bool }

/// Reconstructs a chemical [`SceneGraph`] directly from extracted [`VectorPrimitives`].
pub fn reconstruct_structure_from_primitives(prims: &VectorPrimitives) -> Result<CapturedStructure, CaptureError> {
    let mut segs = prims.segments.clone();
    let mut curved_arcs = Vec::new();
    for pl in &prims.polylines {
        if pl.has_curves && !pl.closed && pl.points.len() >= 3 { curved_arcs.push(pl); }
        else if pl.points.len() <= 24 {
            let n = pl.points.len();
            let extra = usize::from(pl.closed && n >= 3);
            for k in 0..n.saturating_sub(1) + extra {
                let (a, b) = (pl.points[k], pl.points[(k + 1) % n]);
                if a.dist(b) > 0.25 { segs.push(VectorSegment { p0: a, p1: b, stroke_width: pl.stroke_width, dashed: false }); }
            }
        }
    }
    let page_area = (prims.page_width * prims.page_height).max(1.0);
    let polys: Vec<&VectorPolygon> = prims.polygons.iter().filter(|pg| {
        let (lo, hi) = pts_bbox(&pg.points);
        !((hi.x - lo.x) * (hi.y - lo.y) > 0.55 * page_area && pg.points.len() <= 5 && !pg.has_curves)
    }).collect();
    if segs.is_empty() && polys.is_empty() { return Err(CaptureError::EmptyGeometry); }

    let (mut used_s, mut used_p) = (vec![false; segs.len()], vec![false; polys.len()]);
    let (mut raw_bonds, mut arrows, mut flags) = (Vec::new(), Vec::new(), Vec::new());

    detect_hashed_wedges(&segs, &mut used_s, &mut raw_bonds);
    let bond_len = estimate_bond_length(&segs, &used_s, &polys);
    detect_arrows(&segs, &curved_arcs, &polys, bond_len, &mut used_s, &mut used_p, &mut arrows);
    detect_solid_wedges(&polys, &segs, &used_s, bond_len, &mut used_p, &mut raw_bonds);
    let crossings = detect_parallel_bonds(&segs, &used_s, bond_len, &mut raw_bonds);
    if raw_bonds.is_empty() && arrows.is_empty() { return Err(CaptureError::EmptyGeometry); }

    let mut anchors = Vec::new();
    for t in &prims.texts {
        let c = text_visual_center(t);
        if is_near_edge(c, prims.page_width, prims.page_height) {
            flags.push(CaptureFlag::new(CaptureFlagKind::ClippedLabel, None, None, Point2D::new(c.x, -c.y), 0.70, format!("label `{}` near canvas edge", t.text)));
        }
        if assign_text_to_arrow(t, c, bond_len, &mut arrows) { continue; }
        let ew = (t.text.chars().count() as f64 * t.font_size * 0.56).max(t.font_size * 0.5);
        anchors.push(LabelAnchor { center: c, half_w: 0.5 * ew, half_h: 0.5 * t.font_size, text: Some(t.text.clone()), unresolved: false });
    }
    cluster_outlined_glyphs(&polys, &used_p, bond_len, &mut anchors);

    let tol = (0.28 * bond_len).clamp(1.6, 6.0);
    let (mut verts, mut vcnt, mut vlbl) = (Vec::new(), Vec::new(), Vec::new());
    for (li, la) in anchors.iter().enumerate() {
        let max_d = (0.62 * bond_len).max(la.half_w.hypot(la.half_h) + 0.30 * bond_len);
        let hit = raw_bonds.iter().any(|rb| [(rb.p0, rb.p1), (rb.p1, rb.p0)].into_iter().any(|(a, b)| a.dist(la.center) <= max_d && a.dist(la.center) < b.dist(la.center)));
        if hit { verts.push(la.center); vcnt.push(1usize); vlbl.push(Some(li)); }
    }

    let mut snap = |pt: VecPt, other: VecPt| -> usize {
        let (dir, slen) = (pt.sub(other).norm(), pt.dist(other));
        if let Some((vi, _)) = verts.iter().enumerate().filter_map(|(vi, &vp)| {
            let la = &anchors[vlbl[vi]?];
            let d = pt.dist(vp);
            let max_d = (0.62 * bond_len).max(la.half_w.hypot(la.half_h) + 0.30 * bond_len);
            let to = vp.sub(other);
            let ok = d <= max_d && (d <= tol || (to.dot(dir) >= slen * 0.70 && to.cross(dir).abs() <= la.half_w.max(la.half_h) + 0.28 * bond_len));
            ok.then_some((vi, d))
        }).min_by(|a, b| a.1.total_cmp(&b.1)) { return vi; }
        if let Some((vi, _)) = verts.iter().enumerate()
            .filter(|&(vi, &vp)| vlbl[vi].is_none() && pt.dist(vp) <= tol)
            .map(|(vi, &vp)| (vi, pt.dist(vp)))
            .min_by(|a, b| a.1.total_cmp(&b.1))
        {
            let n = vcnt[vi] as f64;
            verts[vi] = VecPt::new((verts[vi].x * n + pt.x) / (n + 1.0), (verts[vi].y * n + pt.y) / (n + 1.0));
            vcnt[vi] += 1;
            return vi;
        }
        verts.push(pt); vcnt.push(1); vlbl.push(None);
        verts.len() - 1
    };

    let edges: Vec<(usize, usize, &RawBondEdge)> = raw_bonds.iter()
        .filter_map(|rb| { let (u, v) = (snap(rb.p0, rb.p1), snap(rb.p1, rb.p0)); (u != v).then_some((u, v, rb)) }).collect();

    let scale = if bond_len > 1e-3 { DEFAULT_ACS_BOND_LENGTH_PT / bond_len } else { 1.0 };
    let origin = verts.first().copied().or_else(|| arrows.first().map(|a| VecPt::new(a.start.x, a.start.y))).unwrap_or_default();
    let to_scene = |p: VecPt| Point2D::new((p.x - origin.x) * scale, -(p.y - origin.y) * scale);

    let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
    let used_v: BTreeSet<usize> = edges.iter().flat_map(|&(u, v, _)| [u, v]).collect();
    let mut v2a = BTreeMap::new();
    for (idx, &vi) in used_v.iter().enumerate() {
        let (id, pos) = (AtomId((idx + 1) as u64), to_scene(verts[vi]));
        v2a.insert(vi, id);
        let mut atom = SceneAtom::new(id, "C", pos.x, pos.y);
        if let Some(li) = vlbl[vi] {
            if let Some(ref txt) = anchors[li].text { apply_chemical_label(&mut atom, txt); }
            else if anchors[li].unresolved {
                flags.push(CaptureFlag::new(CaptureFlagKind::OutlinedGlyphUnresolved, Some(id), None, pos, 0.45, "outlined vector glyph cluster requires label verification"));
            }
        }
        scene.atoms.push(atom);
    }

    let (mut seen, mut stereo_min) = (BTreeMap::<(AtomId, AtomId), usize>::new(), 1.0_f64);
    for (u, v, rb) in edges {
        let (a, b) = (v2a[&u], v2a[&v]);
        let key = if a < b { (a, b) } else { (b, a) };
        if let Some(&ei) = seen.get(&key) {
            if bond_rank(rb.order) > bond_rank(scene.bonds[ei].order) { scene.bonds[ei].order = rb.order; }
            continue;
        }
        let bid = BondId((scene.bonds.len() + 1) as u64);
        let mut bond = SceneBond::new(bid, a, b, rb.order);
        if let Some(c) = rb.cert {
            stereo_min = stereo_min.min(c);
            if c >= STEREO_CERTAINTY_THRESHOLD { bond.stereo = rb.stereo; }
            else {
                bond.stereo = BondStereo::None; // ADV-1/ADV-4: never silently invent a stereocenter
                let mid = to_scene(rb.p0.mid(rb.p1));
                flags.push(CaptureFlag::new(CaptureFlagKind::AmberVerifyStereo, None, Some(bid), mid, c, format!("wedge certainty {c:.2} < {STEREO_CERTAINTY_THRESHOLD:.2}; left flat")));
                if rb.ambig {
                    flags.push(CaptureFlag::new(CaptureFlagKind::AmbiguousWedgeApex, None, Some(bid), mid, c, "taper insufficient to resolve narrow vs. wide wedge apex"));
                }
            }
        }
        seen.insert(key, scene.bonds.len());
        scene.bonds.push(bond);
    }
    for cp in crossings { flags.push(CaptureFlag::new(CaptureFlagKind::DenseCrossing, None, None, to_scene(cp), 0.75, "interior bond crossing")); }
    for (idx, mut arr) in arrows.into_iter().enumerate() {
        arr.id = ArrowId((idx + 1) as u64);
        arr.start = to_scene(VecPt::new(arr.start.x, arr.start.y));
        arr.end = to_scene(VecPt::new(arr.end.x, arr.end.y));
        arr.control = arr.control.map(|c| to_scene(VecPt::new(c.x, c.y)));
        scene.arrows.push(arr);
    }
    scene.validate().map_err(|e| CaptureError::SceneValidation(e.to_string()))?;
    let overall = if flags.is_empty() { 0.96 } else { flags.iter().map(|f| f.certainty).fold(0.95_f64, f64::min).clamp(0.30, 0.89) };
    Ok(CapturedStructure {
        scene,
        confidence: CaptureConfidence { overall, stereo_min_certainty: stereo_min, used_embedded_scene_ir: false, requires_amber_review: !flags.is_empty() },
        amber_flags: flags, detected_bond_length_pt: bond_len, primitives_extracted: prims.total_count(),
    })
}

fn estimate_bond_length(segs: &[VectorSegment], used: &[bool], polys: &[&VectorPolygon]) -> f64 {
    let mut lens: Vec<f64> = segs.iter().enumerate().filter(|(i, _)| !used[*i]).map(|(_, s)| s.p0.dist(s.p1)).filter(|&l| l >= 2.0).collect();
    if lens.is_empty() {
        lens.extend(polys.iter().filter(|p| !p.has_curves && (3..=4).contains(&p.points.len())).filter_map(|p| {
            let (lo, hi) = pts_bbox(&p.points);
            let d = (hi.x - lo.x).hypot(hi.y - lo.y);
            (d >= 3.0).then_some(d)
        }));
    }
    if lens.is_empty() { return DEFAULT_ACS_BOND_LENGTH_PT; }
    lens.sort_by(f64::total_cmp);
    let q65 = lens[((lens.len() - 1) * 65) / 100];
    let no_arr: Vec<f64> = lens.iter().copied().filter(|&l| l <= 1.80 * q65).collect();
    let base = if no_arr.is_empty() { &lens } else { &no_arr };
    let q80 = base[((base.len() - 1) * 80) / 100];
    let untrimmed: Vec<f64> = base.iter().copied().filter(|&l| l >= 0.75 * q80 && l <= 1.25 * q80).collect();
    let pool = if untrimmed.is_empty() { base } else { &untrimmed };
    pool[pool.len() / 2]
}

fn detect_hashed_wedges(segs: &[VectorSegment], used: &mut [bool], out: &mut Vec<RawBondEdge>) {
    for i in 0..segs.len() {
        let li = segs[i].p0.dist(segs[i].p1);
        if used[i] || !(0.2..=6.0).contains(&li) { continue; }
        let (ui, ci) = (segs[i].p1.sub(segs[i].p0).norm(), segs[i].p0.mid(segs[i].p1));
        let ni = VecPt::new(-ui.y, ui.x);
        let mut grp = vec![i];
        for j in (i + 1)..segs.len() {
            let lj = segs[j].p0.dist(segs[j].p1);
            if used[j] || !(0.2..=6.0).contains(&lj) || ui.dot(segs[j].p1.sub(segs[j].p0).norm()).abs() < 0.96 { continue; }
            let d = segs[j].p0.mid(segs[j].p1).sub(ci);
            if d.dot(ui).abs() <= li.max(lj) * 0.45 + 0.8 && d.dot(ni).abs() <= 30.0 { grp.push(j); }
        }
        if grp.len() < 3 { continue; }
        let mut keyed: Vec<(f64, f64, VecPt, usize)> = grp.into_iter().map(|k| {
            let c = segs[k].p0.mid(segs[k].p1);
            (c.sub(ci).dot(ni), segs[k].p0.dist(segs[k].p1), c, k)
        }).collect();
        keyed.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut runs: Vec<Vec<(f64, f64, VecPt, usize)>> = Vec::new();
        for it in keyed {
            if let Some(r) = runs.last_mut() && (it.0 - r.last().expect("r").0) <= 6.5 { r.push(it); } else { runs.push(vec![it]); }
        }
        for run in runs {
            if run.len() < 3 { continue; }
            let span = (run.last().expect("3").0 - run[0].0).abs();
            let (max_b, min_b) = (run.iter().map(|r| r.1).fold(0.0_f64, f64::max), run.iter().map(|r| r.1).fold(f64::INFINITY, f64::min));
            if span < max_b * 1.4 || span < 2.5 { continue; }
            for &(_, _, _, k) in &run { used[k] = true; }
            let m = run.len() as f64;
            let (mt, ml) = (run.iter().map(|r| r.0).sum::<f64>() / m, run.iter().map(|r| r.1).sum::<f64>() / m);
            let (mut stt, mut sll, mut stl) = (0.0, 0.0, 0.0);
            for &(t, l, _, _) in &run { stt += (t - mt).powi(2); sll += (l - ml).powi(2); stl += (t - mt) * (l - ml); }
            let r_corr = if stt > 1e-12 && sll > 1e-12 { stl / (stt * sll).sqrt() } else { 0.0 };
            let taper = max_b / min_b.max(0.15);
            let (p0, p1) = if stl >= 0.0 { (run[0].2, run.last().expect("3").2) } else { (run.last().expect("3").2, run[0].2) };
            let cert = if taper >= 1.55 && r_corr.abs() >= 0.85 {
                (0.91 + 0.08 * ((taper - 1.55) / 1.5).clamp(0.0, 1.0)).min(0.99)
            } else { (0.35 + 0.35 * r_corr.abs()).min(0.82) };
            out.push(RawBondEdge::stereo(p0, p1, BondStereo::HashedWedge, cert));
        }
    }
}

fn detect_arrows(segs: &[VectorSegment], arcs: &[&VectorPolyline], polys: &[&VectorPolygon], bl: f64, used_s: &mut [bool], used_p: &mut [bool], arrows: &mut Vec<SchemeArrow>) {
    let mut heads = Vec::new();
    for (pi, pg) in polys.iter().enumerate() {
        if used_p[pi] || pg.has_curves { continue; }
        let pts = dedup_polygon_pts(&pg.points);
        if pts.len() == 4 {
            if let Some((t, d, l)) = classify_barbed_head(&pts, bl) { heads.push((pi, t, d, l)); }
        } else if pts.len() == 3 {
            let e = [(0, 1, 2, pts[0].dist(pts[1])), (1, 2, 0, pts[1].dist(pts[2])), (2, 0, 1, pts[2].dist(pts[0]))];
            let s = e.iter().min_by(|a, b| a.3.total_cmp(&b.3)).expect("3");
            let (bm, tip) = (pts[s.0].mid(pts[s.1]), pts[s.2]);
            let len = tip.dist(bm);
            if len >= 1.0 && len <= bl * 0.70 && s.3 / len >= 0.42 { heads.push((pi, tip, tip.sub(bm).norm(), len)); }
        }
    }
    let mut used_h = vec![false; heads.len()];
    let mk = |id: usize, kind: ArrowKind, s: VecPt, e: VecPt, ctrl: Option<VecPt>| SchemeArrow {
        id: ArrowId(id as u64), kind, start: Point2D::new(s.x, s.y), end: Point2D::new(e.x, e.y),
        control: ctrl.map(|c| Point2D::new(c.x, c.y)), color: None, width_pt: None, fill_hex: None,
        above_label: None, below_label: None, above_offset_pt: 0.0, below_offset_pt: 0.0,
    };
    for (hi, &(pi, tip, dir, hl)) in heads.iter().enumerate() {
        if used_h[hi] { continue; }
        let mut best: Option<(usize, VecPt, f64)> = None;
        for (si, seg) in segs.iter().enumerate() {
            if used_s[si] || seg.p0.dist(seg.p1) < bl * 0.85 { continue; }
            for (tail, hend) in [(seg.p0, seg.p1), (seg.p1, seg.p0)] {
                let (sd, dt) = (hend.sub(tail).norm(), hend.dist(tip));
                if sd.dot(dir) >= 0.94 && dt <= hl * 1.45 && tip.sub(tail).cross(sd).abs() <= hl * 0.45 && best.is_none_or(|(_, _, bd)| dt < bd) {
                    best = Some((si, tail, dt));
                }
            }
        }
        if let Some((si, tail, _)) = best {
            used_s[si] = true; used_h[hi] = true; used_p[pi] = true;
            let mut kind = ArrowKind::Straight;
            for (hj, &(pi2, tip2, dir2, hl2)) in heads.iter().enumerate() {
                if !used_h[hj] && dir2.dot(dir) <= -0.94 && tail.dist(tip2) <= hl2 * 1.45 {
                    used_h[hj] = true; used_p[pi2] = true; kind = ArrowKind::Resonance; break;
                }
            }
            arrows.push(mk(arrows.len() + 1, kind, tail, tip, None));
            continue;
        }
        for arc in arcs {
            let n = arc.points.len();
            if n < 3 { continue; }
            let (f, l, m) = (arc.points[0], arc.points[n - 1], arc.points[n / 2]);
            let end_ok = l.dist(tip) <= hl * 1.6 && l.sub(arc.points[n - 2]).norm().dot(dir) >= 0.80;
            let start_ok = f.dist(tip) <= hl * 1.6 && f.sub(arc.points[1]).norm().dot(dir) >= 0.80;
            if end_ok || start_ok {
                used_h[hi] = true; used_p[pi] = true;
                arrows.push(mk(arrows.len() + 1, ArrowKind::CurvedMechanism, if end_ok { f } else { l }, tip, Some(m)));
                break;
            }
        }
    }
}

fn classify_barbed_head(pts: &[VecPt], bl: f64) -> Option<(VecPt, VecPt, f64)> {
    let mut sg = [0.0; 4];
    for i in 0..4 { sg[(i + 1) % 4] = pts[(i + 1) % 4].sub(pts[i]).cross(pts[(i + 2) % 4].sub(pts[(i + 1) % 4])); }
    let (pos, neg) = (sg.iter().filter(|&&s| s > 1e-6).count(), sg.iter().filter(|&&s| s < -1e-6).count());
    let r = if pos == 3 && neg == 1 { sg.iter().position(|&s| s < -1e-6)? }
        else if neg == 3 && pos == 1 { sg.iter().position(|&s| s > 1e-6)? } else { return None };
    let (tip, notch, w1, w2) = (pts[(r + 2) % 4], pts[r], pts[(r + 1) % 4], pts[(r + 3) % 4]);
    let (len, w) = (tip.dist(w1.mid(w2)), w1.dist(w2));
    (len >= 1.5 && len <= bl * 0.9 && (0.30..=1.8).contains(&(w / len))).then(|| (tip, tip.sub(notch).norm(), len))
}

fn detect_solid_wedges(polys: &[&VectorPolygon], segs: &[VectorSegment], used_s: &[bool], bl: f64, used_p: &mut [bool], out: &mut Vec<RawBondEdge>) {
    for (pi, pg) in polys.iter().enumerate() {
        if used_p[pi] || pg.has_curves { continue; }
        let pts = dedup_polygon_pts(&pg.points);
        if pts.len() == 3 {
            let e = [pts[0].dist(pts[1]), pts[1].dist(pts[2]), pts[2].dist(pts[0])];
            let s = (0..3).min_by(|&a, &b| e[a].total_cmp(&e[b])).unwrap_or(0);
            let (narrow, wide) = (pts[(s + 2) % 3], pts[s].mid(pts[(s + 1) % 3]));
            let len = narrow.dist(wide);
            if !(bl * 0.28..=bl * 2.1).contains(&len) || e[s] > len * 0.90 { continue; }
            let (s1, s2) = (e[(s + 1) % 3], e[(s + 2) % 3]);
            let (sym, ar) = (s1.min(s2) / s1.max(s2).max(1e-6), e[s] / len.max(1e-6));
            let cert = if ar <= 0.45 && sym >= 0.82 && len >= bl * 0.45 { 0.97 } else { (0.45 + 0.35 * (1.0 - ar).max(0.0)).min(0.84) };
            used_p[pi] = true;
            out.push(RawBondEdge::stereo(narrow, wide, BondStereo::SolidWedge, cert));
        } else if pts.len() == 4 {
            let (pa, pb) = ((pts[0].dist(pts[1]), pts[2].dist(pts[3])), (pts[1].dist(pts[2]), pts[3].dist(pts[0])));
            let ((a0, a1, la), (b0, b1, lb)) = if pa.0 + pa.1 <= pb.0 + pb.1 { ((pts[0], pts[1], pa.0), (pts[2], pts[3], pa.1)) } else { ((pts[1], pts[2], pb.0), (pts[3], pts[0], pb.1)) };
            let (narrow, wide, w_min, w_max) = if la <= lb { (a0.mid(a1), b0.mid(b1), la, lb) } else { (b0.mid(b1), a0.mid(a1), lb, la) };
            let len = narrow.dist(wide);
            if !(bl * 0.25..=bl * 2.1).contains(&len) || w_max > len * 0.65 { continue; }
            let taper = (w_max - w_min) / w_max.max(1e-6);
            if taper < 0.05 && len < bl * 0.72 { continue; }
            let near_bond = segs.iter().enumerate().filter(|(i, _)| !used_s[*i])
                .any(|(_, s)| [s.p0.dist(narrow), s.p1.dist(narrow), s.p0.dist(wide), s.p1.dist(wide)].into_iter().any(|d| d < bl * 0.45));
            if taper < 0.08 && !near_bond { continue; }
            let caps_par = a1.sub(a0).norm().dot(b1.sub(b0).norm()).abs();
            let cert = if taper >= 0.42 && caps_par >= 0.88 && len >= bl * 0.38 {
                (0.91 + 0.08 * ((taper - 0.42) / 0.35).clamp(0.0, 1.0)).min(0.99)
            } else { (0.35 + taper).clamp(0.25, 0.85) };
            used_p[pi] = true;
            out.push(RawBondEdge::stereo(narrow, wide, BondStereo::SolidWedge, cert));
        }
    }
}

fn detect_parallel_bonds(segs: &[VectorSegment], used_s: &[bool], bl: f64, out: &mut Vec<RawBondEdge>) -> Vec<VecPt> {
    let act: Vec<usize> = (0..segs.len()).filter(|&i| !used_s[i] && segs[i].p0.dist(segs[i].p1) >= bl * 0.22).collect();
    let (mut vis, mut crossings) = (vec![false; act.len()], Vec::new());
    for a in 0..act.len() {
        for b in (a + 1)..act.len() {
            if let Some(ip) = interior_crossing(segs[act[a]].p0, segs[act[a]].p1, segs[act[b]].p0, segs[act[b]].p1, bl * 0.18) {
                crossings.push(ip);
            }
        }
    }
    let (min_sep, max_sep) = ((0.055 * bl).max(0.6), (0.34 * bl).max(2.5));
    for i in 0..act.len() {
        if vis[i] { continue; }
        let (mut comp, mut h) = (vec![i], 0usize);
        vis[i] = true;
        while h < comp.len() {
            let sc = &segs[act[comp[h]]]; h += 1;
            let (uc, lc) = (sc.p1.sub(sc.p0).norm(), sc.p0.dist(sc.p1));
            for j in 0..act.len() {
                if vis[j] { continue; }
                let sj = &segs[act[j]];
                if uc.dot(sj.p1.sub(sj.p0).norm()).abs() < 0.985 || !(min_sep..=max_sep).contains(&sj.p0.sub(sc.p0).cross(uc).abs()) { continue; }
                let (t0, t1) = (sj.p0.sub(sc.p0).dot(uc), sj.p1.sub(sc.p0).dot(uc));
                if t0.max(t1).min(lc) - t0.min(t1).max(0.0) >= 0.48 * lc.min(sj.p0.dist(sj.p1)) { vis[j] = true; comp.push(j); }
            }
        }
        let edge = if comp.len() == 1 {
            let s = &segs[act[comp[0]]];
            RawBondEdge::plain(s.p0, s.p1, BondOrder::Single)
        } else if comp.len() == 2 {
            let (s0, s1) = (&segs[act[comp[0]]], &segs[act[comp[1]]]);
            let (l0, l1) = (s0.p0.dist(s0.p1), s1.p0.dist(s1.p1));
            let (p0, p1) = if (l0 - l1).abs() <= 0.14 * l0.max(l1) {
                let (q0, q1) = if s0.p1.sub(s0.p0).dot(s1.p1.sub(s1.p0)) >= 0.0 { (s1.p0, s1.p1) } else { (s1.p1, s1.p0) };
                (s0.p0.mid(q0), s0.p1.mid(q1))
            } else if l0 >= l1 { (s0.p0, s0.p1) } else { (s1.p0, s1.p1) };
            RawBondEdge::plain(p0, p1, BondOrder::Double)
        } else {
            let r = &segs[act[comp[0]]];
            let u = r.p1.sub(r.p0).norm();
            let mut sorted: Vec<(f64, &VectorSegment)> = comp.iter().map(|&k| { let s = &segs[act[k]]; (s.p0.sub(r.p0).cross(u), s) }).collect();
            sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
            let ms = sorted[sorted.len() / 2].1;
            RawBondEdge::plain(ms.p0, ms.p1, BondOrder::Triple)
        };
        out.push(edge);
    }
    crossings
}

fn cluster_outlined_glyphs(polys: &[&VectorPolygon], used_p: &[bool], bl: f64, anchors: &mut Vec<LabelAnchor>) {
    let boxes: Vec<(VecPt, VecPt)> = polys.iter().enumerate().filter(|(i, _)| !used_p[*i]).map(|(_, p)| pts_bbox(&p.points))
        .filter(|&(lo, hi)| { let (w, h) = (hi.x - lo.x, hi.y - lo.y); w <= bl * 2.2 && h <= bl * 1.6 && (w + h) >= 1.5 }).collect();
    let (mut vis, gap) = (vec![false; boxes.len()], (0.36 * bl).clamp(2.5, 8.0));
    for i in 0..boxes.len() {
        if vis[i] { continue; }
        vis[i] = true;
        let (mut lo, mut hi, mut changed) = (boxes[i].0, boxes[i].1, true);
        while changed {
            changed = false;
            for j in 0..boxes.len() {
                let (jl, jh) = boxes[j];
                if !vis[j] && jl.x <= hi.x + gap && jh.x >= lo.x - gap && jl.y <= hi.y + gap * 0.7 && jh.y >= lo.y - gap * 0.7 {
                    vis[j] = true; changed = true;
                    (lo.x, lo.y, hi.x, hi.y) = (lo.x.min(jl.x), lo.y.min(jl.y), hi.x.max(jh.x), hi.y.max(jh.y));
                }
            }
        }
        let c = lo.mid(hi);
        if !anchors.iter().any(|a| a.text.is_some() && a.center.dist(c) <= bl * 0.45) {
            anchors.push(LabelAnchor { center: c, half_w: 0.5 * (hi.x - lo.x).max(2.0), half_h: 0.5 * (hi.y - lo.y).max(2.0), text: None, unresolved: true });
        }
    }
}

fn assign_text_to_arrow(t: &VectorText, c: VecPt, bl: f64, arrows: &mut [SchemeArrow]) -> bool {
    for arr in arrows.iter_mut() {
        let (s, e) = (VecPt::new(arr.start.x, arr.start.y), VecPt::new(arr.end.x, arr.end.y));
        let len = s.dist(e);
        if len < 1e-3 { continue; }
        let u = e.sub(s).norm();
        let (proj, perp) = (c.sub(s).dot(u), c.sub(s).cross(u));
        if proj >= -0.25 * len && proj <= 1.25 * len && perp.abs() <= bl * 1.4 {
            let slot = if perp < 0.0 { &mut arr.above_label } else { &mut arr.below_label };
            *slot = Some(match slot.take() { Some(ex) => RichText::plain(format!("{} {}", ex.plain_text(), t.text)), None => RichText::plain(&t.text) });
            return true;
        }
    }
    false
}

fn apply_chemical_label(atom: &mut SceneAtom, raw: &str) {
    let s = raw.trim();
    match s {
        "N" | "O" | "S" | "P" | "F" | "Cl" | "Br" | "I" | "B" | "Si" | "C" | "H" | "D" | "Se" | "Li" | "Na" | "K" | "Mg" | "Zn" | "Cu" | "Pd" | "Fe" | "Pt" => atom.element = s.to_owned(),
        "OH" | "HO" => { atom.element = "O".to_owned(); atom.implicit_h = 1; }
        "NH" | "HN" => { atom.element = "N".to_owned(); atom.implicit_h = 1; }
        "NH2" | "H2N" => { atom.element = "N".to_owned(); atom.implicit_h = 2; }
        "SH" | "HS" => { atom.element = "S".to_owned(); atom.implicit_h = 1; }
        "CH" | "HC" => { atom.element = "C".to_owned(); atom.implicit_h = 1; }
        "CH2" | "H2C" => { atom.element = "C".to_owned(); atom.implicit_h = 2; }
        "CH3" | "H3C" => { atom.element = "C".to_owned(); atom.implicit_h = 3; }
        "OCH3" | "H3CO" | "OMe" | "MeO" | "OEt" | "EtO" | "OBn" | "BnO" | "OAc" | "AcO" | "OTBS" | "TBSO" | "OTMS" | "TMSO" | "OTf" | "TfO" | "OTs" | "TsO" => { atom.element = "O".to_owned(); atom.label_override = Some(s.to_owned()); }
        "NHBoc" | "BocHN" | "NBoc" | "NO2" | "O2N" | "NHAc" | "AcHN" => { atom.element = "N".to_owned(); atom.label_override = Some(s.to_owned()); }
        "CO2Me" | "MeO2C" | "CO2Et" | "EtO2C" | "CO2H" | "HO2C" | "COOH" | "HOOC" | "CHO" | "OHC" | "CN" | "NC" | "CF3" | "F3C" => { atom.element = "C".to_owned(); atom.label_override = Some(s.to_owned()); }
        _ => { atom.element = "*".to_owned(); atom.label_override = Some(s.to_owned()); }
    }
}

// --- 4. Born-Digital 1D NMR Vector Spectrum Digitizer (`ADV-4` Guarded) ---
/// Digitizes a born-digital 1D NMR spectrum from SVG (`<= 0.01 ppm`, unconditionally non-quantitative).
pub fn digitize_spectrum_from_svg(svg: &str) -> Result<DigitizedSpectrum, CaptureError> { digitize_spectrum_from_primitives(&extract_svg_primitives(svg)?) }
/// Digitizes a born-digital 1D NMR spectrum from PDF 1.4+ (`<= 0.01 ppm`, unconditionally non-quantitative).
pub fn digitize_spectrum_from_pdf(pdf_bytes: &[u8]) -> Result<DigitizedSpectrum, CaptureError> { digitize_spectrum_from_primitives(&extract_pdf_primitives(pdf_bytes)?) }
/// Digitizes a 1D NMR spectrum directly from extracted [`VectorPrimitives`].
pub fn digitize_spectrum_from_primitives(prims: &VectorPrimitives) -> Result<DigitizedSpectrum, CaptureError> {
    let (mut horiz, mut vticks) = (Vec::<(f64, f64, f64)>::new(), Vec::<(f64, f64, f64)>::new());
    let mut push_seg = |a: VecPt, b: VecPt| {
        let (dx, dy) = ((b.x - a.x).abs(), (b.y - a.y).abs());
        if dy <= 1.0 && dx >= 40.0 { horiz.push((a.x.min(b.x), a.x.max(b.x), 0.5 * (a.y + b.y))); }
        else if dx <= 0.8 && (1.0..=12.0).contains(&dy) { vticks.push((0.5 * (a.x + b.x), a.y.min(b.y), a.y.max(b.y))); }
    };
    for s in &prims.segments { push_seg(s.p0, s.p1); }
    for pl in prims.polylines.iter().filter(|pl| pl.points.len() <= 6) {
        let n = pl.points.len();
        for k in 0..n.saturating_sub(1) + usize::from(pl.closed && n >= 3) { push_seg(pl.points[k], pl.points[(k + 1) % n]); }
    }
    let max_span = horiz.iter().map(|&(a, b, _)| b - a).fold(0.0_f64, f64::max);
    let (ax0, ax1, ay) = horiz.iter().copied()
        .filter(|&(a, b, y)| (b - a) >= max_span * 0.65 && y >= prims.page_height * 0.45 && y <= prims.page_height - 2.0)
        .max_by(|a, b| (a.1 - a.0).total_cmp(&(b.1 - b.0)).then(a.2.total_cmp(&b.2)))
        .or_else(|| horiz.iter().copied().max_by(|a, b| (a.1 - a.0).total_cmp(&(b.1 - b.0))))
        .ok_or(CaptureError::MissingPpmAxis)?;
    let axis_w = (ax1 - ax0).max(1.0);
    let tick_xs: Vec<f64> = vticks.iter().filter(|&&(tx, y0, y1)| tx >= ax0 - 2.0 && tx <= ax1 + 2.0 && (y0 - ay).abs() <= 2.0 && y1 > ay + 0.8).map(|&(tx, _, _)| tx).collect();
    let mut cands = Vec::new();
    for t in &prims.texts {
        let norm = t.text.trim().replace('\u{2212}', "-");
        let Ok(val) = norm.parse::<f64>() else { continue };
        if !val.is_finite() || !(t.y > ay - 1.5 && t.y <= ay + 32.0 && t.x >= ax0 - 15.0 && t.x <= ax1 + 15.0) { continue; }
        let rx = if t.anchor_center { t.x } else { t.x + 0.27 * t.font_size * norm.len() as f64 };
        let sx = tick_xs.iter().copied().filter(|&tx| (tx - rx).abs() <= (t.font_size * 1.6).max(8.0))
            .min_by(|a, b| (a - rx).abs().total_cmp(&(b - rx).abs())).unwrap_or(rx);
        cands.push((sx, t.y, val));
    }
    let mut best_row: Vec<(f64, f64)> = Vec::new();
    for &(_, ry, _) in &cands {
        let mut row: Vec<(f64, f64)> = cands.iter().filter(|&&(_, y, _)| (y - ry).abs() <= 3.5).map(|&(x, _, v)| (x, v)).collect();
        row.sort_by(|a, b| a.0.total_cmp(&b.0));
        let dec = longest_decreasing_ppm(&row);
        if dec.len() > best_row.len() { best_row = dec; }
    }
    if best_row.len() < 2 { return Err(CaptureError::InsufficientAxisTicks(best_row.len())); }
    let n = best_row.len() as f64;
    let (mx, mp) = (best_row.iter().map(|p| p.0).sum::<f64>() / n, best_row.iter().map(|p| p.1).sum::<f64>() / n);
    let (mut sxx, mut sxp) = (0.0, 0.0);
    for &(x, p) in &best_row { sxx += (x - mx).powi(2); sxp += (x - mx) * (p - mp); }
    if sxx <= 1e-12 || sxp >= 0.0 { return Err(CaptureError::InsufficientAxisTicks(best_row.len())); }
    let (slope, intercept) = (sxp / sxx, mp - (sxp / sxx) * mx);
    let rms = (best_row.iter().map(|&(x, p)| (slope * x + intercept - p).powi(2)).sum::<f64>() / n).sqrt();
    let trace = prims.polylines.iter().filter(|pl| {
        if pl.points.len() < 16 || pl.closed { return false; }
        let in_box = pl.points.iter().filter(|p| p.x >= ax0 - 3.0 && p.x <= ax1 + 3.0 && p.y <= ay + 3.0 && p.y >= -2.0).count();
        let (lo, hi) = pts_bbox(&pl.points);
        in_box * 5 >= pl.points.len() * 4 && (hi.x - lo.x) >= axis_w * 0.50
    }).max_by(|a, b| a.points.len().cmp(&b.points.len())).ok_or(CaptureError::MissingSpectralTrace)?;
    let mut ys: Vec<f64> = trace.points.iter().map(|p| p.y).collect();
    ys.sort_by(f64::total_cmp);
    let y_base = ys[(ys.len() * 85 / 100).min(ys.len() - 1)];
    let norm_div = trace.points.iter().map(|p| (y_base - p.y).max(0.0)).fold(0.0_f64, f64::max).max(1e-9);
    let (pl, pr) = (slope * ax0 + intercept, slope * ax1 + intercept);
    Ok(DigitizedSpectrum {
        ppm: trace.points.iter().map(|p| slope * p.x + intercept).collect(),
        intensity: trace.points.iter().map(|p| (y_base - p.y) / norm_div).collect(),
        ppm_min: pl.min(pr), ppm_max: pl.max(pr), axis_ticks: best_row, calibration_rms_ppm: rms,
        provenance_watermark: SPECTRUM_PROVENANCE_WATERMARK.to_owned(), allow_quantitative_analysis: false,
    })
}
fn longest_decreasing_ppm(pts: &[(f64, f64)]) -> Vec<(f64, f64)> {
    if pts.is_empty() { return Vec::new(); }
    let (mut dp, mut prev, mut best) = (vec![1usize; pts.len()], vec![usize::MAX; pts.len()], 0usize);
    for i in 0..pts.len() {
        for j in 0..i { if pts[i].0 > pts[j].0 + 1.0 && pts[i].1 < pts[j].1 - 1e-6 && dp[j] + 1 > dp[i] { dp[i] = dp[j] + 1; prev[i] = j; } }
        if dp[i] > dp[best] { best = i; }
    }
    let (mut res, mut cur) = (Vec::new(), best);
    while cur != usize::MAX { res.push(pts[cur]); cur = prev[cur]; }
    res.reverse();
    res
}
// --- 5. Compact Geometry & Parsing Helpers ---
fn bond_rank(o: BondOrder) -> u8 { match o { BondOrder::Single => 1, BondOrder::Aromatic => 2, BondOrder::Double => 3, BondOrder::Triple => 4, BondOrder::Quadruple => 5 } }
fn text_visual_center(t: &VectorText) -> VecPt { let ew = t.text.chars().count() as f64 * t.font_size * 0.54; VecPt::new(if t.anchor_center { t.x } else { t.x + 0.5 * ew }, t.y - 0.35 * t.font_size) }
fn is_near_edge(p: VecPt, w: f64, h: f64) -> bool { w > 20.0 && h > 20.0 && (p.x < 1.2 || p.y < 1.2 || p.x > w - 1.2 || p.y > h - 1.2) }
fn dedup_polygon_pts(pts: &[VecPt]) -> Vec<VecPt> {
    let mut out = Vec::with_capacity(pts.len());
    for &p in pts { if out.last().is_none_or(|&prev: &VecPt| prev.dist(p) > 1e-3) { out.push(p); } }
    if out.len() > 1 && out[0].dist(*out.last().expect("2")) <= 1e-3 { out.pop(); }
    out
}
fn interior_crossing(a0: VecPt, a1: VecPt, b0: VecPt, b1: VecPt, margin: f64) -> Option<VecPt> {
    let (r, s) = (a1.sub(a0), b1.sub(b0));
    let denom = r.cross(s);
    if denom.abs() < 1e-6 { return None; }
    let (t, u) = (b0.sub(a0).cross(s) / denom, b0.sub(a0).cross(r) / denom);
    let (ta, tb) = ((margin / r.len().max(1e-6)).min(0.45), (margin / s.len().max(1e-6)).min(0.45));
    (t > ta && t < 1.0 - ta && u > tb && u < 1.0 - tb).then(|| a0.add(r.scale(t)))
}
fn pts_bbox(pts: &[VecPt]) -> (VecPt, VecPt) {
    let (mut lo, mut hi) = (VecPt::new(f64::INFINITY, f64::INFINITY), VecPt::new(f64::NEG_INFINITY, f64::NEG_INFINITY));
    for &p in pts { (lo.x, lo.y, hi.x, hi.y) = (lo.x.min(p.x), lo.y.min(p.y), hi.x.max(p.x), hi.y.max(p.y)); }
    (lo, hi)
}
fn prims_max_xy(p: &VectorPrimitives) -> (f64, f64) {
    let (mut mx, mut my) = (0.0_f64, 0.0_f64);
    for s in &p.segments { mx = mx.max(s.p0.x).max(s.p1.x); my = my.max(s.p0.y).max(s.p1.y); }
    for pt in p.polylines.iter().flat_map(|l| &l.points).chain(p.polygons.iter().flat_map(|g| &g.points)) { mx = mx.max(pt.x); my = my.max(pt.y); }
    for t in &p.texts { mx = mx.max(t.x); my = my.max(t.y); }
    (mx, my)
}
fn infer_page_bounds(p: &mut VectorPrimitives) {
    if p.page_width > 0.0 && p.page_height > 0.0 { return; }
    let (mx, my) = prims_max_xy(p);
    if p.page_width <= 0.0 { p.page_width = mx; }
    if p.page_height <= 0.0 { p.page_height = my; }
}
fn find_xml_tag_end(s: &str, start: usize) -> Option<usize> {
    let (b, mut i, mut q) = (s.as_bytes(), start + 1, None::<u8>);
    while i < b.len() {
        if let Some(qc) = q { if b[i] == qc { q = None; } }
        else if matches!(b[i], b'"' | b'\'') { q = Some(b[i]); }
        else if b[i] == b'>' { return Some(i); }
        i += 1;
    }
    None
}
fn parse_xml_attrs(input: &str) -> BTreeMap<String, String> {
    let (mut map, b, mut i) = (BTreeMap::new(), input.as_bytes(), 0usize);
    while i < b.len() {
        while i < b.len() && b[i].is_ascii_whitespace() { i += 1; }
        let ns = i;
        while i < b.len() && !b[i].is_ascii_whitespace() && b[i] != b'=' { i += 1; }
        let name = input[ns..i].trim();
        while i < b.len() && b[i].is_ascii_whitespace() { i += 1; }
        if i >= b.len() || b[i] != b'=' { continue; }
        i += 1;
        while i < b.len() && b[i].is_ascii_whitespace() { i += 1; }
        if i < b.len() && matches!(b[i], b'"' | b'\'') {
            let q = b[i]; i += 1; let vs = i;
            while i < b.len() && b[i] != q { i += 1; }
            if !name.is_empty() { map.insert(name.to_owned(), unescape_xml(&input[vs..i])); }
            if i < b.len() { i += 1; }
        }
    }
    map
}
fn attr_f64(attrs: &BTreeMap<String, String>, k: &str) -> Option<f64> {
    let t = attrs.get(k)?.trim();
    t.strip_suffix("pt").or_else(|| t.strip_suffix("px")).unwrap_or(t).trim().parse::<f64>().ok().filter(|v| v.is_finite())
}
fn parse_number_list(s: &str) -> Vec<f64> { let (mut out, mut i) = (Vec::new(), 0usize); while let Some(n) = next_path_f64(s, &mut i) { out.push(n); } out }
fn skip_path_sep(b: &[u8], i: &mut usize) { while *i < b.len() && (b[*i].is_ascii_whitespace() || b[*i] == b',') { *i += 1; } }
fn next_path_f64(s: &str, i: &mut usize) -> Option<f64> {
    let b = s.as_bytes();
    skip_path_sep(b, i);
    if *i >= b.len() { return None; }
    let start = *i;
    if matches!(b[*i], b'+' | b'-') { *i += 1; }
    let (mut dot, mut digit) = (false, false);
    while *i < b.len() {
        match b[*i] {
            b'0'..=b'9' => { digit = true; *i += 1; }
            b'.' if !dot => { dot = true; *i += 1; }
            b'e' | b'E' if digit => { *i += 1; if *i < b.len() && matches!(b[*i], b'+' | b'-') { *i += 1; } }
            _ => break,
        }
    }
    if !digit { *i = start; return None; }
    s[start..*i].parse::<f64>().ok().filter(|v| v.is_finite())
}
fn next_n_path_f64<const N: usize>(s: &str, i: &mut usize) -> Option<[f64; N]> { let mut a = [0.0; N]; for slot in &mut a { *slot = next_path_f64(s, i)?; } Some(a) }
fn strip_inner_tags(s: &str) -> String { let (mut o, mut t) = (String::with_capacity(s.len()), false); for ch in s.chars() { match ch { '<' => t = true, '>' => t = false, _ if !t => o.push(ch), _ => {} } } o }
fn unescape_xml(s: &str) -> String { if !s.contains('&') { s.to_owned() } else { s.replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", "\"").replace("&apos;", "'").replace("&amp;", "&") } }
