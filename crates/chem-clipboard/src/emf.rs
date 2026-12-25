//! Clean-room, pure-Rust `[MS-EMF]` vector encoder plus `CF_DIB` packer.
//!
//! Everything here is plain byte serialization, so it is compiled and tested on every host OS and
//! only the hand-off to Win32 lives in the Windows backend.
//!
//! The metafile contains classic GDI records only (no `EMF+` comment records). It therefore fits
//! the `emf_plus_dual` payload slot, but it carries no alpha channel: translucent colors are
//! composited over the page background (white when none is given) before being written.
//!
//! Curves must be flattened by the caller, and dashes split into separate strokes.

#![forbid(unsafe_code)]

use std::borrow::Cow;

use crate::emf_comment::{
    EMR_EOF_RECORD_TYPE, EMR_HEADER_RECORD_TYPE, MAX_EMR_COMMENT_V2_SCENE_BYTES,
    encode_emr_comment_record_with_bounds, extract_emf_header_bounds_pt,
    extract_scene_from_emf_bytes, inject_scene_comment_into_emf,
    inject_scene_comment_with_bounds_into_emf,
};
pub use crate::emf_comment::{
    EmfPhysicalBounds, EmfSceneWithBounds, extract_emf_scene_with_bounds,
};
use crate::types::{ClipboardError, CopyProfile};

/// `[MS-EMF]` header signature (`" EMF"` in little-endian byte order).
pub const EMF_SIGNATURE: u32 = 0x464D_4520;
/// Size of the `EMR_HEADER` record including both header extensions.
pub const EMF_HEADER_SIZE: usize = 108;
/// Size of the `CF_DIB` `BITMAPINFOHEADER`.
pub const DIB_HEADER_SIZE: usize = 40;

const EMF_VERSION: u32 = 0x0001_0000;

const EMR_SETWINDOWEXTEX: u32 = 9;
const EMR_SETWINDOWORGEX: u32 = 10;
const EMR_SETVIEWPORTEXTEX: u32 = 11;
const EMR_SETVIEWPORTORGEX: u32 = 12;
const EMR_SETMAPMODE: u32 = 17;
const EMR_SETBKMODE: u32 = 18;
const EMR_SETPOLYFILLMODE: u32 = 19;
const EMR_SELECTOBJECT: u32 = 37;
const EMR_CREATEPEN: u32 = 38;
const EMR_CREATEBRUSHINDIRECT: u32 = 39;
const EMR_DELETEOBJECT: u32 = 40;
const EMR_POLYGON16: u32 = 86;
const EMR_POLYLINE16: u32 = 87;
const EMR_POLYPOLYGON16: u32 = 91;
const EMR_EXTCREATEPEN: u32 = 95;

const MM_ANISOTROPIC: u32 = 8;
const BKMODE_TRANSPARENT: u32 = 1;
const POLYFILL_WINDING: u32 = 2;
const PS_GEOMETRIC: u32 = 0x0001_0000;
const STOCK_NULL_BRUSH: u32 = 0x8000_0005;
const STOCK_NULL_PEN: u32 = 0x8000_0008;

/// Reference device: 508 mm x 381 mm at exactly 600 DPI, so pixels and millimetres agree exactly.
const DEVICE_PX: [i32; 2] = [12_000, 9_000];
const DEVICE_MM: [i32; 2] = [508, 381];
const DEVICE_DPI: f64 = 600.0;
const PT_PER_INCH: f64 = 72.0;
const HIMETRIC_PER_INCH: f64 = 2_540.0;

/// Finest logical resolution (1/100 pt, i.e. 7200 units per inch).
const MAX_UNITS_PER_PT: f64 = 100.0;
/// Largest coordinate magnitude written, leaving headroom inside `i16`.
const MAX_LOGICAL_COORD: f64 = 32_000.0;
/// Largest supported page dimension or coordinate (keeps at least one logical unit per point).
const MAX_EXTENT_PT: f64 = MAX_LOGICAL_COORD;

const WHITE: [u8; 3] = [255, 255, 255];

/// Stroke end-cap style.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum EmfLineCap {
    #[default]
    Round,
    Butt,
    Square,
}

/// One stroked polyline in page space (`pt`, y-down). Joins are always round.
#[derive(Clone, Debug, PartialEq)]
pub struct EmfStroke {
    pub points: Vec<[f64; 2]>,
    /// Stroke width in points; `0.0` requests a one-pixel cosmetic hairline.
    pub width_pt: f64,
    pub color_rgba: [u8; 4],
    pub cap: EmfLineCap,
}

impl EmfStroke {
    /// Creates a round-capped stroke.
    #[must_use]
    pub fn new(points: Vec<[f64; 2]>, width_pt: f64, color_rgba: [u8; 4]) -> Self {
        Self {
            points,
            width_pt,
            color_rgba,
            cap: EmfLineCap::Round,
        }
    }
}

/// One filled shape in page space (`pt`, y-down), using the non-zero winding rule.
///
/// Glyphs with counters ("O", "B", "R") need every contour of the glyph in the same `EmfFill`.
#[derive(Clone, Debug, PartialEq)]
pub struct EmfFill {
    pub contours: Vec<Vec<[f64; 2]>>,
    pub color_rgba: [u8; 4],
}

impl EmfFill {
    /// Creates a single-contour fill such as a solid wedge.
    #[must_use]
    pub fn polygon(points: Vec<[f64; 2]>, color_rgba: [u8; 4]) -> Self {
        Self {
            contours: vec![points],
            color_rgba,
        }
    }
}

/// One paint operation for [`encode_emf_from_primitives`].
#[derive(Clone, Debug, PartialEq)]
pub enum EmfPrimitive {
    Stroke(EmfStroke),
    Fill(EmfFill),
}

/// Vector page painted as background, then `polylines`, then `polygons`.
///
/// Use [`encode_emf_from_primitives`] when fills must sit behind strokes (e.g. ring shading).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct EmfVectorDoc {
    pub width_pt: f64,
    pub height_pt: f64,
    pub background_rgba: Option<[u8; 4]>,
    pub polylines: Vec<EmfStroke>,
    pub polygons: Vec<EmfFill>,
}

/// Encodes `doc` as an EMF, embedding `scene_json` and exact physical bounding-box dimensions
/// (`width_pt`, `height_pt`, origin `(0.0, 0.0)`) losslessly in a v2 `BFHS` `EMR_COMMENT` when
/// `scene_json` is given.
pub fn encode_emf_vector_document(
    doc: &EmfVectorDoc,
    scene_json: Option<&[u8]>,
) -> Result<Vec<u8>, ClipboardError> {
    encode_emf_vector_document_with_origin(doc, 0.0, 0.0, scene_json)
}

/// Encodes `doc` as an EMF, embedding `scene_json` and exact physical bounding-box dimensions
/// (`width_pt`, `height_pt`, `origin_x_pt`, `origin_y_pt`) losslessly in a v2 `BFHS`
/// `EMR_COMMENT` when `scene_json` is given.
pub fn encode_emf_vector_document_with_origin(
    doc: &EmfVectorDoc,
    origin_x_pt: f64,
    origin_y_pt: f64,
    scene_json: Option<&[u8]>,
) -> Result<Vec<u8>, ClipboardError> {
    let ops: Vec<PaintOp<'_>> = doc
        .polylines
        .iter()
        .map(PaintOp::Stroke)
        .chain(doc.polygons.iter().map(PaintOp::Fill))
        .collect();
    encode_page(
        EmfPhysicalBounds::new(doc.width_pt, doc.height_pt, origin_x_pt, origin_y_pt),
        doc.background_rgba,
        &ops,
        scene_json,
    )
}

/// Encodes `primitives` in exactly the order given (first = bottom-most), embedding `scene_json`
/// and exact physical bounding-box dimensions (`width_pt`, `height_pt`, origin `(0.0, 0.0)`)
/// losslessly in a v2 `BFHS` `EMR_COMMENT` when `scene_json` is given.
///
/// Strokes with fewer than two points, contours with fewer than three, and fully transparent
/// primitives paint nothing and are skipped.
pub fn encode_emf_from_primitives(
    width_pt: f64,
    height_pt: f64,
    background_rgba: Option<[u8; 4]>,
    primitives: &[EmfPrimitive],
    scene_json: Option<&[u8]>,
) -> Result<Vec<u8>, ClipboardError> {
    encode_emf_from_primitives_with_bounds(
        EmfPhysicalBounds::from_size(width_pt, height_pt),
        background_rgba,
        primitives,
        scene_json,
    )
}

/// Encodes `primitives` in paint order, embedding `scene_json` alongside exact physical
/// bounding-box dimensions (`width_pt`, `height_pt`, `origin_x_pt`, `origin_y_pt`) in a v2 `BFHS`
/// `EMR_COMMENT` record for exact-scale PowerPoint / Word round-tripping.
pub fn encode_emf_from_primitives_with_bounds(
    bounds: EmfPhysicalBounds,
    background_rgba: Option<[u8; 4]>,
    primitives: &[EmfPrimitive],
    scene_json: Option<&[u8]>,
) -> Result<Vec<u8>, ClipboardError> {
    let ops: Vec<PaintOp<'_>> = primitives
        .iter()
        .map(|p| match p {
            EmfPrimitive::Stroke(s) => PaintOp::Stroke(s),
            EmfPrimitive::Fill(f) => PaintOp::Fill(f),
        })
        .collect();
    encode_page(bounds, background_rgba, &ops, scene_json)
}

/// Returns `emf` with `scene_json` embedded (carrying physical bounds from `EMR_HEADER.rclFrame`
/// when available), leaving an EMF that already carries a scene untouched.
/// A stream too malformed to annotate is also returned unchanged.
#[must_use]
pub fn ensure_scene_comment<'a>(emf: &'a [u8], scene_json: &[u8]) -> Cow<'a, [u8]> {
    if extract_scene_from_emf_bytes(emf).is_some() {
        return Cow::Borrowed(emf);
    }
    if let Some(bounds) = extract_emf_header_bounds_pt(emf)
        && let Some(annotated) = inject_scene_comment_with_bounds_into_emf(emf, scene_json, bounds)
    {
        return Cow::Owned(annotated);
    }
    inject_scene_comment_into_emf(emf, scene_json).map_or(Cow::Borrowed(emf), Cow::Owned)
}

enum PaintOp<'a> {
    Stroke(&'a EmfStroke),
    Fill(&'a EmfFill),
}

fn invalid(message: impl Into<String>) -> ClipboardError {
    ClipboardError::InvalidPayload(message.into())
}

fn encode_page(
    bounds: EmfPhysicalBounds,
    background_rgba: Option<[u8; 4]>,
    ops: &[PaintOp<'_>],
    scene_json: Option<&[u8]>,
) -> Result<Vec<u8>, ClipboardError> {
    if !bounds.origin_x_pt.is_finite() || !bounds.origin_y_pt.is_finite() {
        return Err(invalid(format!(
            "EMF origin must be finite, got ({}, {}) pt",
            bounds.origin_x_pt, bounds.origin_y_pt
        )));
    }
    let size_pt = [bounds.width_pt, bounds.height_pt];
    let page = PageMap::new(size_pt, ops)?;
    let backdrop = background_rgba.map_or(WHITE, |c| blend_over(c, WHITE));

    let mut w = EmfWriter::new(page);
    w.record(EMR_SETMAPMODE, &[MM_ANISOTROPIC]);
    w.record(EMR_SETWINDOWORGEX, &[0, 0]);
    w.record(EMR_SETWINDOWEXTEX, &w.page.window.map(|v| v as u32));
    w.record(EMR_SETVIEWPORTORGEX, &[0, 0]);
    w.record(EMR_SETVIEWPORTEXTEX, &w.page.viewport.map(|v| v as u32));
    w.record(EMR_SETBKMODE, &[BKMODE_TRANSPARENT]);
    w.record(EMR_SETPOLYFILLMODE, &[POLYFILL_WINDING]);

    if background_rgba.is_some_and(|c| c[3] != 0) {
        let [pw, ph] = size_pt;
        let rect = vec![[0.0, 0.0], [pw, 0.0], [pw, ph], [0.0, ph]];
        w.fill(&[rect], backdrop)?;
    }
    for op in ops {
        match op {
            PaintOp::Stroke(s) if s.color_rgba[3] != 0 => {
                w.stroke(s, blend_over(s.color_rgba, backdrop))?;
            }
            PaintOp::Fill(f) if f.color_rgba[3] != 0 => {
                w.fill(&f.contours, blend_over(f.color_rgba, backdrop))?;
            }
            PaintOp::Stroke(_) | PaintOp::Fill(_) => {}
        }
    }
    w.finish(scene_json, bounds)
}

/// Source-over compositing of a straight-alpha color onto an opaque backdrop.
fn blend_over(rgba: [u8; 4], backdrop: [u8; 3]) -> [u8; 3] {
    let a = u32::from(rgba[3]);
    std::array::from_fn(|i| {
        let mixed = u32::from(rgba[i]) * a + u32::from(backdrop[i]) * (255 - a);
        ((mixed + 127) / 255) as u8
    })
}

/// `COLORREF` layout (`0x00BBGGRR`).
fn colorref([r, g, b]: [u8; 3]) -> u32 {
    u32::from_le_bytes([r, g, b, 0])
}

/// Mapping from page points to 16-bit logical units, device pixels, and 0.01 mm frame units.
struct PageMap {
    units_per_pt: f64,
    window: [i32; 2],
    viewport: [i32; 2],
    frame: [i32; 2],
}

impl PageMap {
    fn new(size_pt: [f64; 2], ops: &[PaintOp<'_>]) -> Result<Self, ClipboardError> {
        if !size_pt.iter().all(|v| v.is_finite() && *v > 0.0) {
            return Err(invalid(format!(
                "EMF page size must be finite and positive, got {}x{} pt",
                size_pt[0], size_pt[1]
            )));
        }

        let mut extent = size_pt[0].max(size_pt[1]);
        let mut include = |points: &[[f64; 2]]| {
            for v in points.iter().flatten() {
                if !v.is_finite() {
                    return Err(invalid("EMF coordinates must be finite"));
                }
                extent = extent.max(v.abs());
            }
            Ok(())
        };
        for op in ops {
            match op {
                PaintOp::Stroke(s) => {
                    if !(0.0..=MAX_EXTENT_PT).contains(&s.width_pt) {
                        return Err(invalid(format!(
                            "EMF stroke width {} pt is out of range",
                            s.width_pt
                        )));
                    }
                    include(&s.points)?;
                }
                PaintOp::Fill(f) => f.contours.iter().try_for_each(|c| include(c))?,
            }
        }
        if extent > MAX_EXTENT_PT {
            return Err(invalid(format!(
                "EMF extent {extent} pt exceeds the {MAX_EXTENT_PT} pt limit"
            )));
        }

        let units_per_pt = MAX_UNITS_PER_PT.min(MAX_LOGICAL_COORD / extent);
        let scaled = |factor: f64| size_pt.map(|v| ((v * factor).round() as i32).max(1));
        Ok(Self {
            units_per_pt,
            window: scaled(units_per_pt),
            viewport: scaled(DEVICE_DPI / PT_PER_INCH),
            frame: scaled(HIMETRIC_PER_INCH / PT_PER_INCH),
        })
    }

    /// Page point to logical units; `new` proved every coordinate fits in `i16`.
    fn logical(&self, p: [f64; 2]) -> [i16; 2] {
        p.map(|v| (v * self.units_per_pt).round() as i16)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct PenKey {
    /// Width in logical units; zero is a cosmetic hairline.
    width: u32,
    cap: EmfLineCap,
    color: u32,
}

/// Appends records while tracking the object table and current selections.
struct EmfWriter {
    page: PageMap,
    out: Vec<u8>,
    records: u32,
    /// Object handles handed out so far (index 0 is reserved for the metafile itself).
    handles: u32,
    pen: Option<(PenKey, u32)>,
    brush: Option<(u32, u32)>,
    selected_pen: u32,
    selected_brush: u32,
}

impl EmfWriter {
    fn new(page: PageMap) -> Self {
        Self {
            page,
            // The header is patched in by `finish`, once all totals are known.
            out: vec![0; EMF_HEADER_SIZE],
            records: 1,
            handles: 0,
            pen: None,
            brush: None,
            selected_pen: 0,
            selected_brush: 0,
        }
    }

    fn record(&mut self, kind: u32, words: &[u32]) {
        let size = (8 + words.len() * 4) as u32;
        for v in [kind, size].iter().chain(words) {
            self.out.extend_from_slice(&v.to_le_bytes());
        }
        self.records += 1;
    }

    fn next_handle(&mut self) -> u32 {
        self.handles += 1;
        self.handles
    }

    fn select_pen(&mut self, handle: u32) {
        if self.selected_pen != handle {
            self.record(EMR_SELECTOBJECT, &[handle]);
            self.selected_pen = handle;
        }
    }

    fn select_brush(&mut self, handle: u32) {
        if self.selected_brush != handle {
            self.record(EMR_SELECTOBJECT, &[handle]);
            self.selected_brush = handle;
        }
    }

    /// Selects a pen for `key`, recycling the single pen slot. GDI refuses to delete a selected
    /// object, so a stock pen is selected first.
    fn use_pen(&mut self, key: PenKey) {
        let handle = match self.pen {
            Some((current, handle)) if current == key => handle,
            previous => {
                let handle = if let Some((_, handle)) = previous {
                    self.select_pen(STOCK_NULL_PEN);
                    self.record(EMR_DELETEOBJECT, &[handle]);
                    handle
                } else {
                    self.next_handle()
                };
                self.create_pen(handle, key);
                self.pen = Some((key, handle));
                handle
            }
        };
        self.select_pen(handle);
    }

    fn create_pen(&mut self, handle: u32, key: PenKey) {
        if key.width == 0 {
            // LOGPEN: PS_SOLID, width (x, unused y), color.
            self.record(EMR_CREATEPEN, &[handle, 0, 0, 0, key.color]);
            return;
        }
        let cap = match key.cap {
            EmfLineCap::Round => 0x000,
            EmfLineCap::Square => 0x100,
            EmfLineCap::Butt => 0x200,
        };
        // No DIB brush (four zero words), then EXTLOGPEN32: style, width, BS_SOLID, color, hatch,
        // zero style entries, and the struct's one unused style-entry slot.
        let style = PS_GEOMETRIC | cap;
        self.record(
            EMR_EXTCREATEPEN,
            &[handle, 0, 0, 0, 0, style, key.width, 0, key.color, 0, 0, 0],
        );
    }

    fn use_brush(&mut self, color: u32) {
        let handle = match self.brush {
            Some((current, handle)) if current == color => handle,
            previous => {
                let handle = if let Some((_, handle)) = previous {
                    self.select_brush(STOCK_NULL_BRUSH);
                    self.record(EMR_DELETEOBJECT, &[handle]);
                    handle
                } else {
                    self.next_handle()
                };
                // LOGBRUSH32: BS_SOLID, color, hatch.
                self.record(EMR_CREATEBRUSHINDIRECT, &[handle, 0, color, 0]);
                self.brush = Some((color, handle));
                handle
            }
        };
        self.select_brush(handle);
    }

    fn stroke(&mut self, stroke: &EmfStroke, color: [u8; 3]) -> Result<(), ClipboardError> {
        if stroke.points.len() < 2 {
            return Ok(());
        }
        let width = if stroke.width_pt == 0.0 {
            0
        } else {
            ((stroke.width_pt * self.page.units_per_pt).round() as u32).max(1)
        };
        self.use_pen(PenKey {
            width,
            cap: stroke.cap,
            color: colorref(color),
        });
        // A square cap reaches sqrt(2) half-widths from its endpoint.
        let reach = f64::from(width) * std::f64::consts::FRAC_1_SQRT_2;
        self.poly(EMR_POLYLINE16, &[&stroke.points], reach)
    }

    fn fill(&mut self, contours: &[Vec<[f64; 2]>], color: [u8; 3]) -> Result<(), ClipboardError> {
        let contours: Vec<&[[f64; 2]]> = contours
            .iter()
            .map(Vec::as_slice)
            .filter(|c| c.len() >= 3)
            .collect();
        if contours.is_empty() {
            return Ok(());
        }
        self.select_pen(STOCK_NULL_PEN);
        self.use_brush(colorref(color));
        let kind = if contours.len() == 1 {
            EMR_POLYGON16
        } else {
            EMR_POLYPOLYGON16
        };
        self.poly(kind, &contours, 0.0)
    }

    /// Writes one 16-bit poly record: bounds, counts, then packed `POINTS`.
    fn poly(
        &mut self,
        kind: u32,
        contours: &[&[[f64; 2]]],
        reach: f64,
    ) -> Result<(), ClipboardError> {
        let too_large = || invalid("EMF polygon has too many points");
        let counts = contours
            .iter()
            .map(|c| u32::try_from(c.len()).ok())
            .collect::<Option<Vec<u32>>>()
            .ok_or_else(too_large)?;
        let total = counts
            .iter()
            .try_fold(0u32, |acc, n| acc.checked_add(*n))
            .ok_or_else(too_large)?;
        let points: Vec<[i16; 2]> = contours
            .iter()
            .flat_map(|c| c.iter().map(|p| self.page.logical(*p)))
            .collect();

        let mut words = self
            .device_bounds(&points, reach)
            .map(|v| v as u32)
            .to_vec();
        if kind == EMR_POLYPOLYGON16 {
            words.push(counts.len() as u32);
            words.push(total);
            words.extend_from_slice(&counts);
        } else {
            words.push(total);
        }
        words.extend(points.iter().map(|&[x, y]| {
            let ([x0, x1], [y0, y1]) = (x.to_le_bytes(), y.to_le_bytes());
            u32::from_le_bytes([x0, x1, y0, y1])
        }));
        if words.len() > (u32::MAX / 4 - 2) as usize {
            return Err(too_large());
        }
        self.record(kind, &words);
        Ok(())
    }

    /// Conservative inclusive device-pixel bounds of `points` grown by `reach` logical units.
    fn device_bounds(&self, points: &[[i16; 2]], reach: f64) -> [i32; 4] {
        let axis = |i: usize| {
            let to_px = f64::from(self.page.viewport[i]) / f64::from(self.page.window[i]);
            let min = points.iter().map(|p| p[i]).min().unwrap_or(0);
            let max = points.iter().map(|p| p[i]).max().unwrap_or(0);
            [
                ((f64::from(min) - reach) * to_px).floor() as i32,
                ((f64::from(max) + reach) * to_px).ceil() as i32,
            ]
        };
        let ([left, right], [top, bottom]) = (axis(0), axis(1));
        [left, top, right, bottom]
    }

    fn finish(
        mut self,
        scene_json: Option<&[u8]>,
        bounds: EmfPhysicalBounds,
    ) -> Result<Vec<u8>, ClipboardError> {
        if let Some((_, handle)) = self.pen {
            self.select_pen(STOCK_NULL_PEN);
            self.record(EMR_DELETEOBJECT, &[handle]);
        }
        if let Some((_, handle)) = self.brush {
            self.select_brush(STOCK_NULL_BRUSH);
            self.record(EMR_DELETEOBJECT, &[handle]);
        }
        if let Some(scene) = scene_json {
            if scene.is_empty() || scene.len() > MAX_EMR_COMMENT_V2_SCENE_BYTES {
                return Err(invalid("embedded scene JSON is empty or exceeds 4 GiB"));
            }
            let comment = encode_emr_comment_record_with_bounds(scene, bounds)
                .ok_or_else(|| invalid("invalid EMF physical bounds or oversized scene JSON"))?;
            self.out.extend_from_slice(&comment);
            self.records += 1;
        }
        // No palette: entry count, offset to the (empty) entries, and the trailing record size.
        self.record(EMR_EOF_RECORD_TYPE, &[0, 16, 20]);

        let total =
            u32::try_from(self.out.len()).map_err(|_| invalid("encoded EMF exceeds 4 GiB"))?;
        let page = &self.page;
        let handles = self.handles as u16 + 1;
        let mut header: Vec<u8> = Vec::with_capacity(EMF_HEADER_SIZE);
        let mut put = |words: &[i32]| {
            for v in words {
                header.extend_from_slice(&v.to_le_bytes());
            }
        };
        put(&[EMR_HEADER_RECORD_TYPE as i32, EMF_HEADER_SIZE as i32]);
        // rclBounds is inclusive device pixels; rclFrame is the same page in 0.01 mm.
        put(&[0, 0, page.viewport[0] - 1, page.viewport[1] - 1]);
        put(&[0, 0, page.frame[0], page.frame[1]]);
        put(&[EMF_SIGNATURE as i32, EMF_VERSION as i32]);
        put(&[total as i32, self.records as i32]);
        // nHandles (u16) + reserved (u16), then description length/offset and palette entries.
        put(&[i32::from(handles), 0, 0, 0]);
        put(&DEVICE_PX);
        put(&DEVICE_MM);
        // Pixel format size/offset, OpenGL flag, then the device size in micrometres.
        put(&[0, 0, 0]);
        put(&DEVICE_MM.map(|mm| mm * 1_000));
        self.out[..EMF_HEADER_SIZE].copy_from_slice(&header);
        Ok(self.out)
    }
}

/// Clipboard representations offered on Windows for a vector copy.
///
/// Strictly passive formats (native scene, binary CDX, CDXML, `CF_ENHMETAFILE`, SVG, PNG,
/// `CF_DIB`); never registers Windows COM/OLE2 `IOleObject` formats.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum WindowsVectorFormat {
    /// Native editable scene JSON (`org.bioforhumanity.bondsmith.scene`).
    Scene,
    /// Passive binary CDX interchange format (`WIN_FORMAT_CDX`, `VjCD0100`).
    Cdx,
    /// Passive CDXML format (`WIN_FORMAT_CDXML`).
    Cdxml,
    /// Passive alternate CDXML format (`CDXML`).
    CdxmlAlt,
    /// `CF_ENHMETAFILE`.
    EnhMetafile,
    Svg,
    Png,
    /// `CF_DIB`.
    Dib,
}

/// Offer order on the Windows clipboard; consumers usually take the first format they understand.
#[must_use]
pub const fn windows_vector_format_order(profile: CopyProfile) -> [WindowsVectorFormat; 8] {
    use WindowsVectorFormat::{Cdx, Cdxml, CdxmlAlt, Dib, EnhMetafile, Png, Scene, Svg};
    match profile {
        CopyProfile::UniversalMac => [Scene, Cdx, Cdxml, CdxmlAlt, EnhMetafile, Svg, Png, Dib],
        CopyProfile::MsOfficeSvgFirst => [Scene, Cdx, Cdxml, CdxmlAlt, Svg, EnhMetafile, Png, Dib],
    }
}

/// Packs straight-alpha RGBA rows (top-down) into a bottom-up 32-bit `CF_DIB`.
///
/// Consumers disagree on whether `BI_RGB` carries alpha and many would show transparent pixels as
/// black, so the image is composited over white and written fully opaque.
pub fn encode_dib_from_rgba(
    width: u32,
    height: u32,
    rgba: &[u8],
) -> Result<Vec<u8>, ClipboardError> {
    encode_dib(width, height, rgba, [0, 0])
}

/// Decodes an 8-bit RGB/RGBA PNG and packs it as `CF_DIB`, keeping its physical resolution.
pub fn encode_dib_from_png(png: &[u8]) -> Result<Vec<u8>, ClipboardError> {
    let image = decode_png(png)?;
    encode_dib(
        image.width,
        image.height,
        &image.rgba,
        image.pixels_per_meter,
    )
}

/// Cheap header check: whether [`encode_dib_from_png`] supports this kind of PNG.
#[must_use]
pub fn png_supports_dib(png: &[u8]) -> bool {
    PngHeader::parse(png).is_ok()
}

fn encode_dib(
    width: u32,
    height: u32,
    rgba: &[u8],
    pixels_per_meter: [i32; 2],
) -> Result<Vec<u8>, ClipboardError> {
    let too_large = || invalid(format!("DIB dimensions {width}x{height} are out of range"));
    let (w, h) = match (i32::try_from(width), i32::try_from(height)) {
        (Ok(w), Ok(h)) if w > 0 && h > 0 => (w, h),
        _ => return Err(too_large()),
    };
    let image_size = u64::from(width) * u64::from(height) * 4;
    let size_field = u32::try_from(image_size).map_err(|_| too_large())?;
    if rgba.len() as u64 != image_size {
        return Err(invalid(format!(
            "RGBA buffer is {} bytes, expected {image_size} for {width}x{height}",
            rgba.len()
        )));
    }

    let mut out = Vec::with_capacity(DIB_HEADER_SIZE + rgba.len());
    out.extend_from_slice(&(DIB_HEADER_SIZE as u32).to_le_bytes());
    out.extend_from_slice(&w.to_le_bytes());
    out.extend_from_slice(&h.to_le_bytes()); // positive height = bottom-up rows
    out.extend_from_slice(&1u16.to_le_bytes()); // biPlanes
    out.extend_from_slice(&32u16.to_le_bytes()); // biBitCount
    out.extend_from_slice(&0u32.to_le_bytes()); // BI_RGB
    out.extend_from_slice(&size_field.to_le_bytes());
    for ppm in pixels_per_meter {
        out.extend_from_slice(&ppm.to_le_bytes());
    }
    out.extend_from_slice(&[0; 8]); // no palette
    for row in rgba.chunks_exact(width as usize * 4).rev() {
        for px in row.as_chunks::<4>().0 {
            let [r, g, b] = blend_over(*px, WHITE);
            out.extend_from_slice(&[b, g, r, 0xFF]);
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------------------------
// Minimal PNG reader, sized for our own renderer's output (8-bit RGB/RGBA, non-interlaced).
// ---------------------------------------------------------------------------------------------

const PNG_SIGNATURE: &[u8; 8] = b"\x89PNG\r\n\x1a\n";
/// Matches the renderer's raster budget and caps the memory a hostile header can request.
const MAX_PNG_PIXELS: u64 = 64_000_000;
/// DEFLATE cannot expand its input by more than this factor.
const MAX_DEFLATE_RATIO: usize = 1_032;

fn bad_png(what: &str) -> ClipboardError {
    invalid(format!("PNG cannot be converted to CF_DIB: {what}"))
}

struct PngHeader {
    width: u32,
    height: u32,
    channels: usize,
}

impl PngHeader {
    fn parse(png: &[u8]) -> Result<Self, ClipboardError> {
        let ihdr = png
            .strip_prefix(PNG_SIGNATURE)
            .and_then(|rest| rest.strip_prefix(b"\x00\x00\x00\x0dIHDR"))
            .and_then(|rest| rest.first_chunk::<13>())
            .ok_or_else(|| bad_png("missing IHDR"))?;
        let [
            w0,
            w1,
            w2,
            w3,
            h0,
            h1,
            h2,
            h3,
            depth,
            color,
            compression,
            filter,
            interlace,
        ] = *ihdr;
        let (width, height) = (
            u32::from_be_bytes([w0, w1, w2, w3]),
            u32::from_be_bytes([h0, h1, h2, h3]),
        );
        let channels = match color {
            2 => 3,
            6 => 4,
            _ => return Err(bad_png("unsupported color type")),
        };
        if depth != 8 || compression != 0 || filter != 0 || interlace != 0 {
            return Err(bad_png(
                "unsupported bit depth, filter method, or interlacing",
            ));
        }
        if !(1..=MAX_PNG_PIXELS).contains(&(u64::from(width) * u64::from(height))) {
            return Err(bad_png("empty or oversized image"));
        }
        Ok(Self {
            width,
            height,
            channels,
        })
    }
}

struct PngImage {
    width: u32,
    height: u32,
    rgba: Vec<u8>,
    pixels_per_meter: [i32; 2],
}

fn decode_png(png: &[u8]) -> Result<PngImage, ClipboardError> {
    let PngHeader {
        width,
        height,
        channels,
    } = PngHeader::parse(png)?;

    let mut idat = Vec::new();
    let mut pixels_per_meter = [0; 2];
    let mut rest = &png[PNG_SIGNATURE.len()..];
    while let Some((len, tail)) = rest.split_first_chunk::<4>() {
        let len = u32::from_be_bytes(*len) as usize;
        let (kind, tail) = tail
            .split_first_chunk::<4>()
            .ok_or_else(|| bad_png("truncated chunk"))?;
        // Chunk data is followed by a 4-byte CRC; pixel integrity is covered by Adler-32 below.
        if tail.len().checked_sub(4).is_none_or(|room| room < len) {
            return Err(bad_png("truncated chunk"));
        }
        let data = &tail[..len];
        match kind {
            b"IDAT" => idat.extend_from_slice(data),
            b"pHYs" => {
                if let [x0, x1, x2, x3, y0, y1, y2, y3, 1] = *data {
                    pixels_per_meter =
                        [[x0, x1, x2, x3], [y0, y1, y2, y3]].map(|v| i32::from_be_bytes(v).max(0));
                }
            }
            b"IEND" => break,
            _ => {}
        }
        rest = &tail[len + 4..];
    }

    let stride = width as usize * channels;
    let mut raw = zlib_decompress(&idat, (stride + 1) * height as usize)?;
    unfilter(&mut raw, stride, channels)?;

    let mut rgba = Vec::with_capacity(width as usize * height as usize * 4);
    for row in raw.chunks_exact(stride + 1) {
        for px in row[1..].chunks_exact(channels) {
            rgba.extend_from_slice(&px[..3]);
            rgba.push(px.get(3).copied().unwrap_or(0xFF));
        }
    }
    Ok(PngImage {
        width,
        height,
        rgba,
        pixels_per_meter,
    })
}

/// Reverses PNG scanline filtering in place. Each row is one filter byte plus `stride` samples.
fn unfilter(raw: &mut [u8], stride: usize, bpp: usize) -> Result<(), ClipboardError> {
    let zero_row = vec![0u8; stride];
    let mut done: &[u8] = &zero_row;
    for row in raw.chunks_exact_mut(stride + 1) {
        let (filter, cur) = row.split_first_mut().ok_or_else(|| bad_png("empty row"))?;
        match *filter {
            0 => {}
            1 => {
                for i in bpp..stride {
                    cur[i] = cur[i].wrapping_add(cur[i - bpp]);
                }
            }
            2 => {
                for i in 0..stride {
                    cur[i] = cur[i].wrapping_add(done[i]);
                }
            }
            3 => {
                for i in 0..stride {
                    let left = if i >= bpp { cur[i - bpp] } else { 0 };
                    cur[i] = cur[i].wrapping_add(left.midpoint(done[i]));
                }
            }
            4 => {
                for i in 0..stride {
                    let (left, diag) = if i >= bpp {
                        (cur[i - bpp], done[i - bpp])
                    } else {
                        (0, 0)
                    };
                    cur[i] = cur[i].wrapping_add(paeth(left, done[i], diag));
                }
            }
            _ => return Err(bad_png("unknown row filter")),
        }
        done = cur;
    }
    Ok(())
}

fn paeth(left: u8, up: u8, diag: u8) -> u8 {
    let (a, b, c) = (i16::from(left), i16::from(up), i16::from(diag));
    let (da, db, dc) = ((b - c).abs(), (a - c).abs(), (a + b - 2 * c).abs());
    if da <= db && da <= dc {
        left
    } else if db <= dc {
        up
    } else {
        diag
    }
}

/// Inflates a zlib stream that must decode to exactly `expected` bytes.
fn zlib_decompress(data: &[u8], expected: usize) -> Result<Vec<u8>, ClipboardError> {
    let &[cmf, flg, ref body @ ..] = data else {
        return Err(bad_png("missing image data"));
    };
    if cmf & 0x0F != 8 || flg & 0x20 != 0 || !u16::from_be_bytes([cmf, flg]).is_multiple_of(31) {
        return Err(bad_png("invalid zlib header"));
    }
    if expected / MAX_DEFLATE_RATIO > body.len() {
        return Err(bad_png("image data is too short for its dimensions"));
    }
    let mut bits = BitReader::new(body);
    let out = inflate(&mut bits, expected)?;
    bits.align_to_byte();
    let mut stored = 0u32;
    for _ in 0..4 {
        stored = stored << 8 | bits.take(8)?;
    }
    if out.len() != expected || adler32(&out) != stored {
        return Err(bad_png("image data failed its integrity check"));
    }
    Ok(out)
}

fn adler32(data: &[u8]) -> u32 {
    let (mut a, mut b) = (1u32, 0u32);
    // 5552 is the longest run that cannot overflow `b` before the modulo.
    for chunk in data.chunks(5_552) {
        for &v in chunk {
            a += u32::from(v);
            b += a;
        }
        a %= 65_521;
        b %= 65_521;
    }
    b << 16 | a
}

struct BitReader<'a> {
    data: &'a [u8],
    buffer: u64,
    available: u32,
}

impl<'a> BitReader<'a> {
    fn new(data: &'a [u8]) -> Self {
        Self {
            data,
            buffer: 0,
            available: 0,
        }
    }

    /// Next `count <= 16` bits without consuming them; bits past the end read as zero.
    fn peek(&mut self, count: u32) -> u32 {
        while self.available <= 56 {
            let Some((&byte, rest)) = self.data.split_first() else {
                break;
            };
            self.buffer |= u64::from(byte) << self.available;
            self.available += 8;
            self.data = rest;
        }
        (self.buffer & ((1 << count) - 1)) as u32
    }

    fn consume(&mut self, count: u32) -> Result<(), ClipboardError> {
        if count > self.available {
            return Err(bad_png("truncated image data"));
        }
        self.buffer >>= count;
        self.available -= count;
        Ok(())
    }

    fn take(&mut self, count: u32) -> Result<u32, ClipboardError> {
        let value = self.peek(count);
        self.consume(count)?;
        Ok(value)
    }

    fn align_to_byte(&mut self) {
        let partial = self.available % 8;
        self.buffer >>= partial;
        self.available -= partial;
    }
}

/// Canonical Huffman decoder backed by one direct-lookup table.
struct Huffman {
    /// `(symbol, code length)` indexed by the next `max_len` bits; length 0 marks an unused code.
    table: Vec<(u16, u8)>,
    max_len: u32,
}

impl Huffman {
    fn new(lengths: &[u8]) -> Result<Self, ClipboardError> {
        let max_len = u32::from(lengths.iter().copied().max().unwrap_or(0));
        let mut table = vec![(0u16, 0u8); 1 << max_len];
        let mut code = 0u32;
        for len in 1..=max_len {
            for (symbol, _) in lengths
                .iter()
                .enumerate()
                .filter(|(_, l)| u32::from(**l) == len)
            {
                if code >= 1 << len {
                    return Err(bad_png("over-subscribed Huffman code"));
                }
                // Codes are stored most-significant bit first in an LSB-first bit stream.
                let first = (code.reverse_bits() >> (32 - len)) as usize;
                for slot in table[first..].iter_mut().step_by(1 << len) {
                    *slot = (symbol as u16, len as u8);
                }
                code += 1;
            }
            code <<= 1;
        }
        Ok(Self { table, max_len })
    }

    fn decode(&self, bits: &mut BitReader<'_>) -> Result<usize, ClipboardError> {
        let (symbol, len) = self.table[bits.peek(self.max_len) as usize];
        if len == 0 {
            return Err(bad_png("invalid Huffman code"));
        }
        bits.consume(u32::from(len))?;
        Ok(usize::from(symbol))
    }
}

const LENGTH_BASE: [u16; 29] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131,
    163, 195, 227, 258,
];
const LENGTH_EXTRA: [u8; 29] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];
const DISTANCE_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
    2049, 3073, 4097, 6145, 8193, 12_289, 16_385, 24_577,
];
const DISTANCE_EXTRA: [u8; 30] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13,
    13,
];
const CODE_LENGTH_ORDER: [usize; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];

/// Decodes DEFLATE blocks, refusing to produce more than `limit` bytes.
fn inflate(bits: &mut BitReader<'_>, limit: usize) -> Result<Vec<u8>, ClipboardError> {
    let mut out = Vec::with_capacity(limit);
    loop {
        let last = bits.take(1)? == 1;
        match bits.take(2)? {
            0 => {
                bits.align_to_byte();
                let len = bits.take(16)?;
                if bits.take(16)? != len ^ 0xFFFF {
                    return Err(bad_png("corrupt stored block"));
                }
                if len as usize > limit - out.len() {
                    return Err(bad_png("image data is longer than its dimensions"));
                }
                for _ in 0..len {
                    out.push(bits.take(8)? as u8);
                }
            }
            1 => {
                let mut lengths = [8u8; 288];
                lengths[144..256].fill(9);
                lengths[256..280].fill(7);
                let (literals, distances) = (Huffman::new(&lengths)?, Huffman::new(&[5; 30])?);
                inflate_block(bits, &literals, &distances, &mut out, limit)?;
            }
            2 => {
                let (literals, distances) = read_dynamic_tables(bits)?;
                inflate_block(bits, &literals, &distances, &mut out, limit)?;
            }
            _ => return Err(bad_png("invalid DEFLATE block")),
        }
        if last {
            return Ok(out);
        }
    }
}

fn read_dynamic_tables(bits: &mut BitReader<'_>) -> Result<(Huffman, Huffman), ClipboardError> {
    let literal_count = bits.take(5)? as usize + 257;
    let distance_count = bits.take(5)? as usize + 1;
    let code_length_count = bits.take(4)? as usize + 4;
    let mut code_lengths = [0u8; 19];
    for &slot in &CODE_LENGTH_ORDER[..code_length_count] {
        code_lengths[slot] = bits.take(3)? as u8;
    }
    let code_lengths = Huffman::new(&code_lengths)?;

    let total = literal_count + distance_count;
    let mut lengths: Vec<u8> = Vec::with_capacity(total);
    while lengths.len() < total {
        let (value, repeat) = match code_lengths.decode(bits)? {
            16 => {
                let previous = *lengths
                    .last()
                    .ok_or_else(|| bad_png("invalid code lengths"))?;
                (previous, bits.take(2)? + 3)
            }
            17 => (0, bits.take(3)? + 3),
            18 => (0, bits.take(7)? + 11),
            literal => (literal as u8, 1),
        };
        lengths.resize(lengths.len() + repeat as usize, value);
    }
    if lengths.len() != total {
        return Err(bad_png("invalid code lengths"));
    }
    let (literals, distances) = lengths.split_at(literal_count);
    Ok((Huffman::new(literals)?, Huffman::new(distances)?))
}

fn inflate_block(
    bits: &mut BitReader<'_>,
    literals: &Huffman,
    distances: &Huffman,
    out: &mut Vec<u8>,
    limit: usize,
) -> Result<(), ClipboardError> {
    loop {
        let symbol = literals.decode(bits)?;
        if symbol == 256 {
            return Ok(());
        }
        let room = limit - out.len();
        if symbol < 256 {
            if room == 0 {
                return Err(bad_png("image data is longer than its dimensions"));
            }
            out.push(symbol as u8);
            continue;
        }

        let extended = |bits: &mut BitReader<'_>, base: &[u16], extra: &[u8], code: usize| {
            let (base, extra) = base
                .get(code)
                .zip(extra.get(code))
                .ok_or_else(|| bad_png("invalid match code"))?;
            Ok::<_, ClipboardError>(usize::from(*base) + bits.take(u32::from(*extra))? as usize)
        };
        let mut remaining = extended(bits, &LENGTH_BASE, &LENGTH_EXTRA, symbol - 257)?;
        let code = distances.decode(bits)?;
        let distance = extended(bits, &DISTANCE_BASE, &DISTANCE_EXTRA, code)?;
        if distance > out.len() || remaining > room {
            return Err(bad_png("match reaches outside the image data"));
        }
        // A match may overlap its own output, repeating with period `distance`.
        while remaining > 0 {
            let run = remaining.min(distance);
            let start = out.len() - distance;
            out.extend_from_within(start..start + run);
            remaining -= run;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const BLACK: [u8; 4] = [0, 0, 0, 255];
    const SCENE: &[u8] =
        br#"{"schema_version":1,"atoms":[{"id":"a_1","element":"O"}],"note":"\u00b5"}"#;

    /// 24x10 RGBA PNG written by CPython's `zlib`: dynamic Huffman, every row filter, two `IDAT`
    /// chunks, and a 600-DPI `pHYs`. Pixels follow [`fixture_pixel`].
    const PNG_FIXTURE: &str = concat!(
        "89504e470d0a1a0a0000000d49484452000000180000000a0806000000ae699e68000000097048597300005c",
        "4600005c460114944341000000324944415478da95d2ad8fc2301806f0b77c885d72271a92cba509414c7002",
        "338122391439899e4612927398f7daa1d1d368349ab36834b2e8318400000108494441549a7f63f774dda054",
        "b1253fd6364fd3a50f4444c50bf4a00f432c24308119cc894c0a0b58c11a990d6c21871d327b38c0114ec89c",
        "e1025710f44184037c2698eb602e9ae45b38c0dc459676640d1fa13cb1b91b59da19d790f9ba69e33efebaaf",
        "3475baf62d20c338736f32d57a9dd14df21d7cb9a0db13d91fe3c6b25ed4ded8ae7b79f9449e7187d0833e4b",
        "3364592430e1b898c19c634a794c0b58c19abfcd06b690736a769c167b38f0b238c2899774e65fbac01504e5",
        "e5bfa82a4579252aaf44e595a874937cabbca24726a0038df26dfab1a5d4a5bd5725da921444164a1ca0bcb7",
        "4a8cbc9c3a9f768f76fb46d51e857c92b93d83ac539ef4f888606e8279a3fc3fb5cb7983e56f2b8600000000",
        "49454e44ae426082",
    );

    fn fixture_pixel(x: u32, y: u32) -> [u8; 4] {
        let alpha = [255, 0, 128][((x / 4 + y) % 3) as usize];
        [
            (x * 10) as u8,
            (y * 25) as u8,
            ((x / 3) * (y / 2) * 9) as u8,
            alpha,
        ]
    }

    fn unhex(hex: &str) -> Vec<u8> {
        (0..hex.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
            .collect()
    }

    fn u32_at(bytes: &[u8], at: usize) -> u32 {
        u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap())
    }

    fn i32_at(bytes: &[u8], at: usize) -> i32 {
        u32_at(bytes, at) as i32
    }

    /// Walks the stream, asserting structural validity, and returns `(type, record bytes)`.
    fn walk(emf: &[u8]) -> Vec<(u32, &[u8])> {
        let mut records = Vec::new();
        let mut at = 0;
        while at < emf.len() {
            let size = u32_at(emf, at + 4) as usize;
            assert!(size >= 8 && size.is_multiple_of(4), "record size {size}");
            records.push((u32_at(emf, at), &emf[at..at + size]));
            at += size;
        }
        assert_eq!(at, emf.len(), "records must cover the stream exactly");
        assert_eq!(u32_at(emf, 48) as usize, emf.len(), "nBytes");
        assert_eq!(u32_at(emf, 52) as usize, records.len(), "nRecords");
        let (last, eof) = records.last().unwrap();
        assert_eq!(*last, EMR_EOF_RECORD_TYPE);
        assert_eq!(eof.len(), 20);
        assert_eq!(u32_at(eof, 16), 20, "nSizeLast");
        let eofs = records.iter().filter(|r| r.0 == EMR_EOF_RECORD_TYPE);
        assert_eq!(eofs.count(), 1);
        records
    }

    fn kinds(emf: &[u8]) -> Vec<u32> {
        walk(emf).iter().map(|r| r.0).collect()
    }

    fn position(emf: &[u8], kind: u32) -> usize {
        kinds(emf).iter().position(|k| *k == kind).unwrap()
    }

    /// Replays object records like GDI would, checking handle hygiene, and returns the
    /// `(kind, pen, brush)` in effect for every drawing record.
    fn replay_objects(emf: &[u8]) -> Vec<(u32, Option<u32>, Option<u32>)> {
        let handles = u16::from_le_bytes(emf[56..58].try_into().unwrap());
        // slot -> (is_pen, color)
        let mut table: Vec<Option<(bool, u32)>> = vec![None; usize::from(handles)];
        let (mut pen, mut brush) = (0u32, 0u32);
        let mut draws = Vec::new();
        for (kind, rec) in walk(emf) {
            let slot = || u32_at(rec, 8) as usize;
            match kind {
                EMR_CREATEPEN | EMR_EXTCREATEPEN | EMR_CREATEBRUSHINDIRECT => {
                    let (is_pen, color_at) = match kind {
                        EMR_CREATEPEN => (true, 24),
                        EMR_EXTCREATEPEN => (true, 40),
                        _ => (false, 16),
                    };
                    assert_ne!(slot(), 0, "handle 0 is reserved");
                    assert!(table[slot()].is_none(), "slot reused before delete");
                    table[slot()] = Some((is_pen, u32_at(rec, color_at)));
                }
                EMR_SELECTOBJECT => match u32_at(rec, 8) {
                    STOCK_NULL_PEN => pen = STOCK_NULL_PEN,
                    STOCK_NULL_BRUSH => brush = STOCK_NULL_BRUSH,
                    h => match table[h as usize].expect("select of a dead handle") {
                        (true, _) => pen = h,
                        (false, _) => brush = h,
                    },
                },
                EMR_DELETEOBJECT => {
                    let h = u32_at(rec, 8);
                    assert!(pen != h && brush != h, "deleting a selected object");
                    assert!(table[slot()].take().is_some(), "double delete");
                }
                EMR_POLYLINE16 | EMR_POLYGON16 | EMR_POLYPOLYGON16 => {
                    let color = |h: u32| {
                        table
                            .get(h as usize)
                            .and_then(|o| o.map(|(_, color)| color))
                    };
                    draws.push((kind, color(pen), color(brush)));
                }
                _ => {}
            }
        }
        assert!(table.iter().all(Option::is_none), "leaked GDI objects");
        draws
    }

    fn sample_doc() -> EmfVectorDoc {
        EmfVectorDoc {
            width_pt: 144.0,
            height_pt: 72.0,
            background_rgba: Some([255, 255, 255, 255]),
            polylines: vec![
                EmfStroke::new(vec![[10.0, 10.0], [50.0, 30.0], [90.0, 10.0]], 0.6, BLACK),
                EmfStroke {
                    cap: EmfLineCap::Butt,
                    ..EmfStroke::new(vec![[10.0, 40.0], [50.0, 40.0]], 2.0, [200, 0, 0, 255])
                },
            ],
            polygons: vec![
                EmfFill::polygon(vec![[90.0, 10.0], [120.0, 28.0], [118.0, 32.0]], BLACK),
                // An "O": outer contour and an oppositely wound counter.
                EmfFill {
                    contours: vec![
                        vec![[20.0, 50.0], [40.0, 50.0], [40.0, 70.0], [20.0, 70.0]],
                        vec![[25.0, 55.0], [25.0, 65.0], [35.0, 65.0], [35.0, 55.0]],
                    ],
                    color_rgba: [0, 0, 255, 255],
                },
            ],
        }
    }

    #[test]
    fn header_fields_describe_the_same_page_in_every_unit() {
        let emf = encode_emf_vector_document(&sample_doc(), Some(SCENE)).unwrap();
        let records = walk(&emf);
        assert_eq!(u32_at(&emf, 0), EMR_HEADER_RECORD_TYPE);
        assert_eq!(u32_at(&emf, 4), 108);
        assert_eq!(&emf[40..44], b" EMF");
        assert_eq!(u32_at(&emf, 40), 0x464D_4520);
        assert_eq!(u32_at(&emf, 44), 0x0001_0000);

        // 144x72 pt = 2x1 in = 5080x2540 (0.01 mm) = 1200x600 px at 600 DPI (inclusive bounds).
        let ints = |at: usize, n: usize| -> Vec<i32> {
            (0..n).map(|i| i32_at(&emf, at + 4 * i)).collect()
        };
        assert_eq!(ints(8, 4), [0, 0, 1199, 599], "rclBounds");
        assert_eq!(ints(24, 4), [0, 0, 5080, 2540], "rclFrame");
        assert_eq!(&emf[56..60], &[3, 0, 0, 0], "nHandles + reserved");
        assert_eq!(ints(60, 3), [0, 0, 0], "description and palette");
        let (px, mm, um) = (ints(72, 2), ints(80, 2), ints(100, 2));
        assert_eq!(ints(88, 3), [0, 0, 0], "pixel format and OpenGL");
        for axis in 0..2 {
            assert_eq!(um[axis], mm[axis] * 1000);
            // Frame converted through the reference device must equal the viewport.
            let device =
                i64::from(ints(32, 2)[axis]) * i64::from(px[axis]) / (i64::from(mm[axis]) * 100);
            assert_eq!(device, [1200, 600][axis]);
        }

        let find = |kind| records.iter().find(|r| r.0 == kind).unwrap().1;
        assert_eq!(u32_at(find(EMR_SETMAPMODE), 8), 8);
        let window = find(EMR_SETWINDOWEXTEX);
        assert_eq!([i32_at(window, 8), i32_at(window, 12)], [14_400, 7_200]);
        let viewport = find(EMR_SETVIEWPORTEXTEX);
        assert_eq!([i32_at(viewport, 8), i32_at(viewport, 12)], [1200, 600]);
    }

    #[test]
    fn strokes_and_fills_use_the_right_records_objects_and_coordinates() {
        let emf = encode_emf_vector_document(&sample_doc(), None).unwrap();
        // COLORREF is 0x00BBGGRR; fills run with a null pen so outlines are not doubled.
        let draws = replay_objects(&emf);
        assert_eq!(draws.len(), 5);
        assert_eq!(draws[0], (EMR_POLYGON16, None, Some(0x00FF_FFFF)));
        assert_eq!((draws[1].0, draws[1].1), (EMR_POLYLINE16, Some(0)));
        assert_eq!((draws[2].0, draws[2].1), (EMR_POLYLINE16, Some(200)));
        assert_eq!(draws[3], (EMR_POLYGON16, None, Some(0)));
        assert_eq!(draws[4], (EMR_POLYPOLYGON16, None, Some(0x00FF_0000)));

        let records = walk(&emf);
        let (_, line) = records.iter().find(|r| r.0 == EMR_POLYLINE16).unwrap();
        assert_eq!(u32_at(line, 24), 3);
        assert_eq!(line.len(), 28 + 3 * 4);
        let point = |rec: &[u8], at: usize| {
            [0, 2].map(|o| i16::from_le_bytes(rec[at + o..at + o + 2].try_into().unwrap()))
        };
        assert_eq!(point(line, 28), [1000, 1000]);
        assert_eq!(point(line, 32), [5000, 3000]);
        // 0.6 pt of ink around x = 10..90 pt, y = 10..30 pt at 600 DPI.
        let bounds: Vec<i32> = (0..4).map(|i| i32_at(line, 8 + 4 * i)).collect();
        assert!((79..=81).contains(&bounds[0]) && (752..=755).contains(&bounds[2]));
        assert!((79..=81).contains(&bounds[1]) && (252..=255).contains(&bounds[3]));

        let pens: Vec<&[u8]> = records
            .iter()
            .filter(|r| r.0 == EMR_EXTCREATEPEN)
            .map(|r| r.1)
            .collect();
        assert_eq!(pens.len(), 2);
        assert_eq!([u32_at(pens[0], 28), u32_at(pens[0], 32)], [0x1_0000, 60]);
        assert_eq!([u32_at(pens[1], 28), u32_at(pens[1], 32)], [0x1_0200, 200]);

        let (_, glyph) = records.iter().find(|r| r.0 == EMR_POLYPOLYGON16).unwrap();
        let header: Vec<u32> = (0..4).map(|i| u32_at(glyph, 24 + 4 * i)).collect();
        assert_eq!(header, [2, 8, 4, 4], "polygon count, total, per-contour");
        assert_eq!(glyph.len(), 40 + 8 * 4);
        assert_eq!(point(glyph, 40), [2000, 5000]);
        let (_, mode) = records.iter().find(|r| r.0 == EMR_SETPOLYFILLMODE).unwrap();
        assert_eq!(
            u32_at(mode, 8),
            2,
            "non-zero winding, like the PDF renderer"
        );
    }

    #[test]
    fn primitives_keep_caller_paint_order_and_reuse_objects() {
        let line =
            || EmfPrimitive::Stroke(EmfStroke::new(vec![[0.0, 0.0], [9.0, 9.0]], 1.0, BLACK));
        let fill = |c| {
            EmfPrimitive::Fill(EmfFill::polygon(
                vec![[0.0, 0.0], [9.0, 0.0], [9.0, 9.0]],
                c,
            ))
        };
        let ops = [
            fill([255, 0, 0, 255]),
            line(),
            fill([0, 255, 0, 255]),
            line(),
        ];
        let emf = encode_emf_from_primitives(20.0, 20.0, None, &ops, None).unwrap();
        let order: Vec<u32> = replay_objects(&emf).iter().map(|d| d.0).collect();
        assert_eq!(
            order,
            [EMR_POLYGON16, EMR_POLYLINE16, EMR_POLYGON16, EMR_POLYLINE16]
        );
        let pens = kinds(&emf)
            .iter()
            .filter(|k| **k == EMR_EXTCREATEPEN)
            .count();
        assert_eq!(pens, 1, "an unchanged pen is reselected, not recreated");
    }

    #[test]
    fn hairlines_translucency_and_invisible_primitives() {
        let tri = vec![[0.0, 0.0], [9.0, 0.0], [9.0, 9.0]];
        let ops = [
            EmfPrimitive::Stroke(EmfStroke::new(vec![[0.0, 0.0], [5.0, 5.0]], 0.0, BLACK)),
            EmfPrimitive::Fill(EmfFill::polygon(tri.clone(), [0, 0, 0, 128])),
            EmfPrimitive::Fill(EmfFill::polygon(tri, [255, 0, 0, 0])),
            EmfPrimitive::Stroke(EmfStroke::new(vec![[1.0, 1.0]], 1.0, BLACK)),
            EmfPrimitive::Fill(EmfFill::polygon(vec![[0.0, 0.0], [1.0, 1.0]], BLACK)),
        ];
        let draws = |bg| {
            let emf = encode_emf_from_primitives(10.0, 10.0, bg, &ops, None).unwrap();
            assert!(kinds(&emf).contains(&EMR_CREATEPEN));
            replay_objects(&emf)
        };
        let on_none = draws(None);
        assert_eq!(
            on_none.len(),
            2,
            "transparent and degenerate shapes are skipped"
        );
        assert_eq!(on_none[1].2, Some(0x007F_7F7F), "50% black over white");
        let on_red = draws(Some([255, 0, 0, 255]));
        assert_eq!(on_red[2].2, Some(0x0000_007F), "50% black over red");
    }

    #[test]
    fn embedded_scene_round_trips_losslessly_for_every_padding() {
        for pad in 0..5 {
            let mut scene = SCENE.to_vec();
            scene.extend(std::iter::repeat_n(b' ', pad));
            let emf = encode_emf_vector_document(&sample_doc(), Some(&scene)).unwrap();
            walk(&emf);
            assert_eq!(extract_scene_from_emf_bytes(&emf), Some(scene));
        }
        let bare = encode_emf_vector_document(&sample_doc(), None).unwrap();
        assert_eq!(extract_scene_from_emf_bytes(&bare), None);
        assert!(encode_emf_vector_document(&sample_doc(), Some(b"")).is_err());
    }

    #[test]
    fn ensure_scene_comment_annotates_once() {
        let bare = encode_emf_vector_document(&sample_doc(), None).unwrap();
        let tagged = ensure_scene_comment(&bare, SCENE);
        walk(&tagged);
        assert_eq!(
            extract_scene_from_emf_bytes(&tagged).as_deref(),
            Some(SCENE)
        );
        assert!(matches!(
            ensure_scene_comment(&tagged, b"{}"),
            Cow::Borrowed(_)
        ));
        assert_eq!(&*ensure_scene_comment(b"junk", SCENE), b"junk");
    }

    #[test]
    fn large_pages_stay_inside_i16_and_invalid_geometry_is_rejected() {
        let far = EmfStroke::new(vec![[-31_000.0, 0.0], [31_999.0, 20_000.0]], 3.0, BLACK);
        let doc = EmfVectorDoc {
            width_pt: 20_000.0,
            height_pt: 20_000.0,
            polylines: vec![far],
            ..EmfVectorDoc::default()
        };
        let emf = encode_emf_vector_document(&doc, None).unwrap();
        let line = &emf[..];
        let records = walk(line);
        let (_, rec) = records[position(&emf, EMR_POLYLINE16)];
        let x = |at: usize| i16::from_le_bytes(rec[at..at + 2].try_into().unwrap());
        assert!((-31_002..=-30_999).contains(&x(28)), "{}", x(28));
        assert!((31_998..=32_001).contains(&x(32)), "{}", x(32));

        let page = |w, h| encode_emf_from_primitives(w, h, None, &[], None);
        assert!(page(1.0, 1.0).is_ok());
        for (w, h) in [
            (0.0, 1.0),
            (1.0, -1.0),
            (f64::NAN, 1.0),
            (f64::INFINITY, 1.0),
            (40_000.0, 1.0),
        ] {
            assert!(page(w, h).is_err(), "{w}x{h}");
        }
        let stroke = |p: [f64; 2], width| {
            let ops = [EmfPrimitive::Stroke(EmfStroke::new(
                vec![[0.0, 0.0], p],
                width,
                BLACK,
            ))];
            encode_emf_from_primitives(9.0, 9.0, None, &ops, None)
        };
        assert!(stroke([1.0, 1.0], 1.0).is_ok());
        for (p, width) in [
            ([f64::NAN, 1.0], 1.0),
            ([1e9, 1.0], 1.0),
            ([1.0, 1.0], -1.0),
            ([1.0, 1.0], f64::NAN),
        ] {
            assert!(stroke(p, width).is_err(), "{p:?} {width}");
        }
    }

    #[test]
    fn windows_offer_order_follows_the_copy_profile() {
        use WindowsVectorFormat::{Cdx, Cdxml, CdxmlAlt, Dib, EnhMetafile, Png, Scene, Svg};
        assert_eq!(
            windows_vector_format_order(CopyProfile::UniversalMac),
            [Scene, Cdx, Cdxml, CdxmlAlt, EnhMetafile, Svg, Png, Dib]
        );
        assert_eq!(
            windows_vector_format_order(CopyProfile::MsOfficeSvgFirst),
            [Scene, Cdx, Cdxml, CdxmlAlt, Svg, EnhMetafile, Png, Dib]
        );
    }

    #[test]
    fn dib_is_bottom_up_bgra_composited_over_white() {
        // Top row: red, transparent black. Bottom row: half-transparent black, blue.
        let rgba = [255, 0, 0, 255, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 255, 255];
        let dib = encode_dib_from_rgba(2, 2, &rgba).unwrap();
        assert_eq!(dib.len(), 40 + 16);
        assert_eq!(u32_at(&dib, 0), 40, "biSize");
        assert_eq!(
            [i32_at(&dib, 4), i32_at(&dib, 8)],
            [2, 2],
            "positive height"
        );
        assert_eq!(&dib[12..16], &[1, 0, 32, 0], "biPlanes, biBitCount");
        assert_eq!(
            [u32_at(&dib, 16), u32_at(&dib, 20)],
            [0, 16],
            "BI_RGB, biSizeImage"
        );
        assert_eq!(&dib[24..40], &[0; 16]);
        assert_eq!(
            &dib[40..48],
            &[127, 127, 127, 255, 255, 0, 0, 255],
            "bottom row first"
        );
        assert_eq!(&dib[48..56], &[0, 0, 255, 255, 255, 255, 255, 255]);

        assert!(encode_dib_from_rgba(0, 1, &[]).is_err());
        assert!(encode_dib_from_rgba(2, 2, &rgba[..15]).is_err());
        assert!(encode_dib_from_rgba(u32::MAX, u32::MAX, &rgba).is_err());
        assert!(encode_dib_from_rgba(40_000, 40_000, &rgba).is_err());
    }

    #[test]
    fn png_converts_to_dib_with_exact_pixels_and_resolution() {
        let png = unhex(PNG_FIXTURE);
        assert!(png_supports_dib(&png));
        let expected: Vec<u8> = (0..10)
            .flat_map(|y| (0..24).flat_map(move |x| fixture_pixel(x, y)))
            .collect();
        assert_eq!(decode_png(&png).unwrap().rgba, expected);

        let dib = encode_dib_from_png(&png).unwrap();
        assert_eq!(
            [i32_at(&dib, 24), i32_at(&dib, 28)],
            [23_622, 23_622],
            "600 DPI"
        );
        let plain = encode_dib_from_rgba(24, 10, &expected).unwrap();
        assert_eq!(dib[..24], plain[..24]);
        assert_eq!(dib[40..], plain[40..]);
    }

    #[test]
    fn stored_and_fixed_huffman_blocks_decode() {
        // zlib.compress(b"abcabcabcabc!") with level 0 and with the fixed-Huffman strategy.
        let stored = unhex("7801010d00f2ff61626361626361626361626321229a04ba");
        let fixed = unhex("78014b4c4a4e84214500229a04ba");
        for stream in [stored, fixed] {
            assert_eq!(zlib_decompress(&stream, 13).unwrap(), b"abcabcabcabc!");
            assert!(
                zlib_decompress(&stream, 12).is_err(),
                "longer than expected"
            );
            assert!(
                zlib_decompress(&stream, 14).is_err(),
                "shorter than expected"
            );
        }
    }

    #[test]
    fn hostile_pngs_are_rejected_without_panicking() {
        let png = unhex(PNG_FIXTURE);
        for cut in 0..png.len() - 12 {
            assert!(encode_dib_from_png(&png[..cut]).is_err(), "cut {cut}");
        }
        for at in 0..png.len() {
            for flip in [0x01, 0x80, 0xFF] {
                let mut bad = png.clone();
                bad[at] ^= flip;
                let _ = encode_dib_from_png(&bad);
            }
        }
        // A tiny file claiming a huge raster must fail before allocating it.
        let mut bomb = png.clone();
        bomb[16..24].copy_from_slice(&[0, 0, 0x1F, 0x40, 0, 0, 0x1F, 0x40]);
        assert!(png_supports_dib(&bomb));
        assert!(encode_dib_from_png(&bomb).is_err());
        let mut oversized = png;
        oversized[16..20].copy_from_slice(&[0x7F, 0xFF, 0xFF, 0xFF]);
        assert!(!png_supports_dib(&oversized));
        assert!(!png_supports_dib(b"\x89PNG\r\n\x1a\n\x00\x00\x00\x0dIHDR"));
    }
}
