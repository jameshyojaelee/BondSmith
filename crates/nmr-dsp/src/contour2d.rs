//! 2D contour extraction, `NMR2` wire codec, and cross-peak picking.
//!
//! All matrices are row-major `data[row_f1 * cols_f2 + col_f2]`; contour `x` is F2 ppm and `y` is
//! F1 ppm. Both ppm axes may run in either direction but must be strictly monotonic.
//!
//! * [`TilePyramid2D`] is built once per spectrum and reused for every zoom/pan. It picks a mip
//!   level that keeps the visible grid within [`MAX_VIEW_NODES`] per axis and rejects background
//!   tiles from their min/max alone.
//! * [`TilePyramid2D::extract_contours`] is the interactive path; [`extract_contours_2d`] is the
//!   one-shot equivalent for callers that hold no pyramid.
//! * [`encode_nmr2`] / [`decode_nmr2`] carry a frame to a `Float32Array`-friendly buffer.
//! * [`pick_cross_peaks_2d`] always works on the full-resolution matrix.
//!
//! Geometry is exact (linear interpolation of the samples) at mip level 0. Coarser levels contour
//! the pooled block maximum (positive levels) or minimum (negative levels), so a peak narrower
//! than one block is never lost, at the cost of widening outlines by up to half a block. Their
//! grid runs between block centres, so it stops half a block short of the matrix border.

use serde::{Deserialize, Serialize};

use crate::error::NmrDspError;

/// Marching-squares cells per tile edge. A tile therefore spans `TILE_CELLS + 1` grid nodes, the
/// last of which is shared with the next tile.
pub const TILE_CELLS: usize = 64;
/// Mip levels available to the pyramid (`1x`, `2x`, `4x`, `8x`).
pub const MAX_MIP_LEVELS: usize = 4;
/// Target upper bound on visible grid nodes per axis after mip selection.
pub const MAX_VIEW_NODES: usize = 512;
/// Upper bound on contour levels per sign.
pub const MAX_CONTOUR_LEVELS: usize = 24;
/// Default segment budget per frame.
pub const DEFAULT_MAX_SEGMENTS: usize = 120_000;

/// `NMR2` magic, written as these literal bytes.
pub const NMR2_MAGIC: [u8; 4] = *b"NMR2";
/// `NMR2` format version.
pub const NMR2_VERSION: u16 = 1;
/// Header flag bit 0: the frame carries negative levels.
pub const NMR2_FLAG_HAS_NEGATIVE: u16 = 1;
/// Fixed `NMR2` header size in bytes.
pub const NMR2_HEADER_BYTES: usize = 32;
/// Size of one `NMR2` level descriptor in bytes.
pub const NMR2_LEVEL_BYTES: usize = 12;
/// Size of one `NMR2` segment (`4 x f32`) in bytes.
pub const NMR2_SEGMENT_BYTES: usize = 16;
/// Most levels an `NMR2` buffer may declare (positive and negative together).
pub const NMR2_MAX_LEVELS: usize = 2 * MAX_CONTOUR_LEVELS;

fn invalid(param: &'static str, reason: impl Into<String>) -> NmrDspError {
    NmrDspError::InvalidParameter {
        param,
        reason: reason.into(),
    }
}

// ============================================================================
// Input validation
// ============================================================================

fn validate_dims(data: &[f64], rows_f1: usize, cols_f2: usize) -> Result<(), NmrDspError> {
    if data.is_empty() {
        return Err(NmrDspError::EmptyInput {
            what: "2D spectrum",
        });
    }
    if rows_f1.checked_mul(cols_f2) != Some(data.len()) {
        return Err(invalid(
            "data",
            format!("length {} does not match {rows_f1} x {cols_f2}", data.len()),
        ));
    }
    Ok(())
}

fn validate_finite(data: &[f64], cols_f2: usize) -> Result<(), NmrDspError> {
    // `v * 0.0` is zero for finite samples and NaN otherwise, so one accumulator covers the matrix.
    let mut probe = 0.0;
    let (blocks, rest) = data.as_chunks::<8>();
    for b in blocks {
        probe += b[0] * 0.0 + b[1] * 0.0 + b[2] * 0.0 + b[3] * 0.0;
        probe += b[4] * 0.0 + b[5] * 0.0 + b[6] * 0.0 + b[7] * 0.0;
    }
    for v in rest {
        probe += v * 0.0;
    }
    if probe == 0.0 {
        return Ok(());
    }
    let at = data.iter().position(|v| !v.is_finite()).unwrap_or(0);
    Err(invalid(
        "data",
        format!(
            "non-finite sample at row {}, column {}",
            at / cols_f2,
            at % cols_f2
        ),
    ))
}

fn validate_axis(param: &'static str, axis: &[f64], len: usize) -> Result<(), NmrDspError> {
    if axis.len() != len {
        return Err(invalid(
            param,
            format!("length {} does not match {len}", axis.len()),
        ));
    }
    if axis.iter().any(|v| !fits_f32(*v)) {
        return Err(invalid(
            param,
            "values must be finite and representable as f32",
        ));
    }
    let ascending = axis.windows(2).all(|w| w[0] < w[1]);
    if !ascending && !axis.windows(2).all(|w| w[0] > w[1]) {
        return Err(invalid(param, "values must be strictly monotonic"));
    }
    Ok(())
}

#[allow(clippy::cast_possible_truncation)]
fn fits_f32(v: f64) -> bool {
    (v as f32).is_finite()
}

// ============================================================================
// Tile pyramid
// ============================================================================

/// Sample range covered by one tile, shared border nodes included.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TileMinMax {
    /// Smallest sample.
    pub min: f64,
    /// Largest sample.
    pub max: f64,
}

impl TileMinMax {
    const EMPTY: Self = Self {
        min: f64::INFINITY,
        max: f64::NEG_INFINITY,
    };

    /// True when no contour at `|level| >= threshold` can cross this tile.
    #[must_use]
    pub fn is_background(&self, threshold: f64) -> bool {
        self.max < threshold && self.min > -threshold
    }

    /// Range of the pooled minima and maxima of the same nodes. The indexed loop keeps
    /// unoptimized builds usable.
    fn of(min: &[f64], max: &[f64]) -> Self {
        let mut span = Self::EMPTY;
        let mut i = 0;
        while i < min.len() {
            let (a, b) = (min[i], max[i]);
            if a < span.min {
                span.min = a;
            }
            if b > span.max {
                span.max = b;
            }
            i += 1;
        }
        span
    }

    fn merge(&mut self, other: Self) {
        if other.min < self.min {
            self.min = other.min;
        }
        if other.max > self.max {
            self.max = other.max;
        }
    }
}

#[derive(Debug, Clone)]
struct MipLevel {
    dec_f1: usize,
    dec_f2: usize,
    rows: usize,
    cols: usize,
    /// Pooled block minima; empty at `1x`, where the caller's matrix is used directly.
    min: Vec<f64>,
    /// Pooled block maxima; empty at `1x`.
    max: Vec<f64>,
    tile_cols: usize,
    tiles: Vec<TileMinMax>,
}

impl MipLevel {
    fn base(data: &[f64], rows: usize, cols: usize) -> Self {
        let (tile_cols, tiles) = tile_min_max(data, data, rows, cols);
        Self {
            dec_f1: 1,
            dec_f2: 1,
            rows,
            cols,
            min: Vec::new(),
            max: Vec::new(),
            tile_cols,
            tiles,
        }
    }

    /// Pool `df1 x df2` blocks of a finer `rows x cols` grid. `dec` is the resulting total
    /// decimation relative to the full matrix.
    fn pooled(
        (src_min, src_max): (&[f64], &[f64]),
        (rows, cols): (usize, usize),
        (df1, df2): (usize, usize),
        dec: (usize, usize),
    ) -> Self {
        let (out_rows, out_cols) = (rows.div_ceil(df1), cols.div_ceil(df2));
        let mut min = vec![f64::INFINITY; out_rows * out_cols];
        let mut max = vec![f64::NEG_INFINITY; out_rows * out_cols];
        for r in 0..rows {
            let row_min = &src_min[r * cols..(r + 1) * cols];
            let row_max = &src_max[r * cols..(r + 1) * cols];
            let start = (r / df1) * out_cols;
            let out_min = &mut min[start..start + out_cols];
            let out_max = &mut max[start..start + out_cols];
            let mut c = 0;
            for k in 0..out_cols {
                let end = (c + df2).min(cols);
                let (mut lo, mut hi) = (out_min[k], out_max[k]);
                while c < end {
                    let (a, b) = (row_min[c], row_max[c]);
                    if a < lo {
                        lo = a;
                    }
                    if b > hi {
                        hi = b;
                    }
                    c += 1;
                }
                out_min[k] = lo;
                out_max[k] = hi;
            }
        }
        let (tile_cols, tiles) = tile_min_max(&min, &max, out_rows, out_cols);
        Self {
            dec_f1: dec.0,
            dec_f2: dec.1,
            rows: out_rows,
            cols: out_cols,
            min,
            max,
            tile_cols,
            tiles,
        }
    }

    /// Build one level straight from the full matrix.
    fn direct(data: &[f64], rows: usize, cols: usize, dec: (usize, usize)) -> Self {
        if dec == (1, 1) {
            Self::base(data, rows, cols)
        } else {
            Self::pooled((data, data), (rows, cols), dec, dec)
        }
    }

    /// `(min, max)` grids of this level.
    fn grids<'a>(&'a self, data: &'a [f64]) -> (&'a [f64], &'a [f64]) {
        if self.max.is_empty() {
            (data, data)
        } else {
            (&self.min, &self.max)
        }
    }
}

/// Per-tile min/max over `TILE_CELLS + 1` nodes per axis. Returns `(tile_cols, tiles)`.
fn tile_min_max(min: &[f64], max: &[f64], rows: usize, cols: usize) -> (usize, Vec<TileMinMax>) {
    let tile_rows = (rows - 1).div_ceil(TILE_CELLS);
    let tile_cols = (cols - 1).div_ceil(TILE_CELLS);
    let mut tiles = vec![TileMinMax::EMPTY; tile_rows * tile_cols];
    for r in 0..rows {
        let row_min = &min[r * cols..(r + 1) * cols];
        let row_max = &max[r * cols..(r + 1) * cols];
        let tr = r / TILE_CELLS;
        for tc in 0..tile_cols {
            let first = tc * TILE_CELLS;
            let last = (first + TILE_CELLS).min(cols - 1);
            let span = TileMinMax::of(&row_min[first..=last], &row_max[first..=last]);
            if tr < tile_rows {
                tiles[tr * tile_cols + tc].merge(span);
            }
            // A row on a tile boundary also closes the cells of the tile above it.
            if r > 0 && r % TILE_CELLS == 0 {
                tiles[(tr - 1) * tile_cols + tc].merge(span);
            }
        }
    }
    (tile_cols, tiles)
}

/// Per-level `(F1, F2)` decimation for a matrix.
///
/// Each axis stops decimating once the whole axis fits [`MAX_VIEW_NODES`]. A `2048 x 256`
/// spectrum therefore coarsens F2 only, instead of reducing 256 F1 points to 64.
fn mip_decimations(rows_f1: usize, cols_f2: usize) -> Vec<(usize, usize)> {
    let coarsest = 1 << (MAX_MIP_LEVELS - 1);
    let needed = |n: usize| {
        let mut d = 1;
        while d < coarsest && n.div_ceil(d) > MAX_VIEW_NODES {
            d *= 2;
        }
        d
    };
    let (need_f1, need_f2) = (needed(rows_f1), needed(cols_f2));
    let mut out: Vec<(usize, usize)> = (0..MAX_MIP_LEVELS)
        .map(|l| ((1 << l).min(need_f1), (1 << l).min(need_f2)))
        .collect();
    out.dedup();
    out
}

/// Min/max mip pyramid of a 2D spectrum, split into tiles of 64 x 64 marching-squares cells.
///
/// Holds up to [`MAX_MIP_LEVELS`] levels (`1x`, `2x`, `4x`, `8x`). Levels that no viewport could
/// select are not stored, so a matrix of at most 512 x 512 has only `1x`. The full-resolution
/// samples are not copied: pass the same matrix to [`Self::extract_contours`].
#[derive(Debug, Clone)]
pub struct TilePyramid2D {
    rows_f1: usize,
    cols_f2: usize,
    levels: Vec<MipLevel>,
}

impl TilePyramid2D {
    /// Build the pyramid for a row-major `rows_f1 x cols_f2` matrix.
    ///
    /// # Errors
    /// Empty input, a length that does not match the dimensions, or a non-finite sample.
    pub fn build(data: &[f64], rows_f1: usize, cols_f2: usize) -> Result<Self, NmrDspError> {
        validate_dims(data, rows_f1, cols_f2)?;
        validate_finite(data, cols_f2)?;
        let mut levels = vec![MipLevel::base(data, rows_f1, cols_f2)];
        for dec in mip_decimations(rows_f1, cols_f2).into_iter().skip(1) {
            let finer = &levels[levels.len() - 1];
            let factor = (dec.0 / finer.dec_f1, dec.1 / finer.dec_f2);
            let next = MipLevel::pooled(finer.grids(data), (finer.rows, finer.cols), factor, dec);
            levels.push(next);
        }
        Ok(Self {
            rows_f1,
            cols_f2,
            levels,
        })
    }

    /// Full-resolution F1 size.
    #[must_use]
    pub fn rows_f1(&self) -> usize {
        self.rows_f1
    }

    /// Full-resolution F2 size.
    #[must_use]
    pub fn cols_f2(&self) -> usize {
        self.cols_f2
    }

    /// Number of stored mip levels.
    #[must_use]
    pub fn num_levels(&self) -> usize {
        self.levels.len()
    }

    /// `(F1, F2)` decimation of a stored level.
    #[must_use]
    pub fn decimation(&self, level: usize) -> Option<(usize, usize)> {
        self.levels.get(level).map(|l| (l.dec_f1, l.dec_f2))
    }

    /// Row-major tile ranges of a stored level.
    #[must_use]
    pub fn tiles(&self, level: usize) -> Option<&[TileMinMax]> {
        self.levels.get(level).map(|l| l.tiles.as_slice())
    }

    /// Heap footprint of the pooled grids and tile tables in bytes.
    #[must_use]
    pub fn estimated_bytes(&self) -> usize {
        self.levels
            .iter()
            .map(|l| {
                (l.min.len() + l.max.len()) * size_of::<f64>()
                    + l.tiles.len() * size_of::<TileMinMax>()
            })
            .sum()
    }

    /// Extract contours for the viewport in `config`, reusing this pyramid.
    ///
    /// `data` must be the matrix the pyramid was built from; only its length is checked.
    ///
    /// # Errors
    /// Mismatched dimensions, a non-monotonic or non-finite axis, or an invalid `config`.
    pub fn extract_contours(
        &self,
        data: &[f64],
        f2_ppm_axis: &[f64],
        f1_ppm_axis: &[f64],
        config: &ContourConfig2D,
    ) -> Result<(ContourFrame2D, ContourStats2D), NmrDspError> {
        validate_dims(data, self.rows_f1, self.cols_f2)?;
        validate_axis("f2_ppm_axis", f2_ppm_axis, self.cols_f2)?;
        validate_axis("f1_ppm_axis", f1_ppm_axis, self.rows_f1)?;
        let levels = config.level_values()?;
        let decimations: Vec<_> = self.levels.iter().map(|l| (l.dec_f1, l.dec_f2)).collect();
        let view = View::plan(f2_ppm_axis, f1_ppm_axis, &decimations, config)?;
        Ok(march_view(
            &self.levels[view.level],
            data,
            &view,
            &levels,
            config,
        ))
    }
}

// ============================================================================
// Contour configuration and output
// ============================================================================

/// Contour levels, viewport, and segment budget.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ContourConfig2D {
    /// Lowest contour level, typically `5 x` the noise sigma. Must be positive.
    pub base_level: f64,
    /// Ratio between successive levels. Must exceed 1.
    pub level_factor: f64,
    /// Levels per sign, capped at [`MAX_CONTOUR_LEVELS`].
    pub num_levels: usize,
    /// Also contour `-base_level`, `-base_level * level_factor`, and so on.
    pub include_negative: bool,
    /// Viewport F2 lower bound (ppm).
    pub f2_min_ppm: f64,
    /// Viewport F2 upper bound (ppm).
    pub f2_max_ppm: f64,
    /// Viewport F1 lower bound (ppm).
    pub f1_min_ppm: f64,
    /// Viewport F1 upper bound (ppm).
    pub f1_max_ppm: f64,
    /// Segment budget for the whole frame. A frame that would exceed it loses whole levels,
    /// starting nearest the noise floor, so the contours that remain are complete.
    pub max_segments: usize,
}

impl ContourConfig2D {
    /// Full-spectrum view starting at `5 x noise_sigma` with factor `1.4`, 16 levels per sign,
    /// negative levels on, and the default budget.
    #[must_use]
    pub fn full_view(noise_sigma: f64, f2_ppm_axis: &[f64], f1_ppm_axis: &[f64]) -> Self {
        let extent = |axis: &[f64]| match (axis.first(), axis.last()) {
            (Some(&a), Some(&b)) => (a.min(b), a.max(b)),
            _ => (0.0, 0.0),
        };
        let (f2_min_ppm, f2_max_ppm) = extent(f2_ppm_axis);
        let (f1_min_ppm, f1_max_ppm) = extent(f1_ppm_axis);
        Self {
            base_level: 5.0 * noise_sigma,
            level_factor: 1.4,
            num_levels: 16,
            include_negative: true,
            f2_min_ppm,
            f2_max_ppm,
            f1_min_ppm,
            f1_max_ppm,
            max_segments: DEFAULT_MAX_SEGMENTS,
        }
    }

    /// Ascending level magnitudes. Each is rounded to `f32` first, so the level contoured is
    /// exactly the level the wire format reports.
    #[allow(clippy::cast_possible_truncation)]
    fn level_values(&self) -> Result<Vec<f64>, NmrDspError> {
        if !(self.base_level >= f64::from(f32::MIN_POSITIVE) && fits_f32(self.base_level)) {
            return Err(invalid(
                "base_level",
                "must be positive and representable as f32",
            ));
        }
        let count = self.num_levels.min(MAX_CONTOUR_LEVELS);
        if count > 1 && !(self.level_factor > 1.0 && self.level_factor.is_finite()) {
            return Err(invalid("level_factor", "must be finite and greater than 1"));
        }
        let mut out: Vec<f64> = Vec::with_capacity(count);
        let mut level = self.base_level;
        // Levels past the f32 range are left out.
        while out.len() < count && fits_f32(level) {
            let rounded = f64::from(level as f32);
            if out.last().is_some_and(|&prev| rounded <= prev) {
                return Err(invalid("level_factor", "too close to 1 to separate levels"));
            }
            out.push(rounded);
            level *= self.level_factor;
        }
        Ok(out)
    }
}

/// Segments of one contour level.
#[derive(Debug, Clone, PartialEq)]
pub struct ContourLevelSegments {
    /// True for a positive level.
    pub is_positive: bool,
    /// Signed level value (negative for negative levels), exactly representable as `f32`.
    pub level_value: f64,
    /// Unordered line segments `[x0_ppm, y0_ppm, x1_ppm, y1_ppm]` (`x` = F2, `y` = F1).
    pub segments: Vec<[f32; 4]>,
}

/// One extracted contour frame.
///
/// `levels` holds positive levels by ascending magnitude, then negative levels by ascending
/// magnitude. Levels without a crossing are present with no segments; levels dropped to meet the
/// segment budget are absent.
#[derive(Debug, Clone, PartialEq)]
pub struct ContourFrame2D {
    /// Viewport F2 lower bound (ppm).
    pub f2_min: f32,
    /// Viewport F2 upper bound (ppm).
    pub f2_max: f32,
    /// Viewport F1 lower bound (ppm).
    pub f1_min: f32,
    /// Viewport F1 upper bound (ppm).
    pub f1_max: f32,
    /// Contour levels.
    pub levels: Vec<ContourLevelSegments>,
}

impl ContourFrame2D {
    /// Segments across all levels.
    #[must_use]
    pub fn total_segments(&self) -> usize {
        self.levels.iter().map(|l| l.segments.len()).sum()
    }
}

/// How a frame was produced.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ContourStats2D {
    /// Selected mip level (0 = full resolution).
    pub mip_level: usize,
    /// F1 decimation of the selected level.
    pub decimation_f1: usize,
    /// F2 decimation of the selected level.
    pub decimation_f2: usize,
    /// F1 grid nodes inside the viewport at the selected level.
    pub visible_nodes_f1: usize,
    /// F2 grid nodes inside the viewport at the selected level.
    pub visible_nodes_f2: usize,
    /// Tiles overlapping the viewport.
    pub tiles_in_view: usize,
    /// Tiles rejected from their min/max without reading a sample.
    pub tiles_skipped: usize,
    /// Lowest-magnitude levels (per sign) dropped whole to meet the segment budget.
    pub levels_dropped: usize,
    /// True when even a single remaining level exceeded the budget and was cut short.
    pub truncated: bool,
}

/// One-shot contour extraction from plain slices.
///
/// Gives the same frame as [`TilePyramid2D::extract_contours`], but builds only the mip level it
/// needs. Keep a [`TilePyramid2D`] instead when the same spectrum is redrawn.
///
/// # Errors
/// Empty or mismatched input, a non-finite sample, a non-monotonic axis, or an invalid `config`.
pub fn extract_contours_2d(
    data: &[f64],
    rows_f1: usize,
    cols_f2: usize,
    f2_ppm_axis: &[f64],
    f1_ppm_axis: &[f64],
    config: &ContourConfig2D,
) -> Result<ContourFrame2D, NmrDspError> {
    validate_dims(data, rows_f1, cols_f2)?;
    validate_axis("f2_ppm_axis", f2_ppm_axis, cols_f2)?;
    validate_axis("f1_ppm_axis", f1_ppm_axis, rows_f1)?;
    validate_finite(data, cols_f2)?;
    let levels = config.level_values()?;
    let decimations = mip_decimations(rows_f1, cols_f2);
    let view = View::plan(f2_ppm_axis, f1_ppm_axis, &decimations, config)?;
    let mip = MipLevel::direct(data, rows_f1, cols_f2, decimations[view.level]);
    Ok(march_view(&mip, data, &view, &levels, config).0)
}

// ============================================================================
// Viewport planning
// ============================================================================

/// Ppm of node `k` after decimating `axis` by `dec`: the centre of the block it pools.
fn node_ppm(axis: &[f64], dec: usize, k: usize) -> f64 {
    let first = k * dec;
    let last = (first + dec).min(axis.len()) - 1;
    0.5 * (axis[first] + axis[last])
}

/// Nodes of one axis that matter for a viewport.
#[derive(Debug, Clone, Copy)]
struct NodeSpan {
    /// First and last node of the cells overlapping the viewport (equal when there are none).
    first: usize,
    last: usize,
    /// Nodes inside the viewport bounds, without the one-node margin.
    visible: usize,
}

fn node_span(axis: &[f64], dec: usize, (lo, hi): (f64, f64)) -> NodeSpan {
    let n = axis.len().div_ceil(dec);
    let partition = |before: &dyn Fn(f64) -> bool| {
        let (mut a, mut b) = (0, n);
        while a < b {
            let mid = a + (b - a) / 2;
            if before(node_ppm(axis, dec, mid)) {
                a = mid + 1;
            } else {
                b = mid;
            }
        }
        a
    };
    let (start, end) = if axis[0] <= axis[axis.len() - 1] {
        (partition(&|v| v < lo), partition(&|v| v <= hi))
    } else {
        (partition(&|v| v > hi), partition(&|v| v >= lo))
    };
    NodeSpan {
        first: start.saturating_sub(1),
        last: end.min(n - 1),
        visible: end - start,
    }
}

#[derive(Debug)]
struct View {
    level: usize,
    f1: NodeSpan,
    f2: NodeSpan,
    /// Node ppm for `f2.first..=f2.last`.
    xs: Vec<f64>,
    /// Node ppm for `f1.first..=f1.last`.
    ys: Vec<f64>,
    x_bounds: (f64, f64),
    y_bounds: (f64, f64),
}

impl View {
    /// Choose the finest level whose visible grid fits [`MAX_VIEW_NODES`] per axis, or the
    /// coarsest level when none does (axes longer than 4096 points in full view).
    fn plan(
        f2_ppm_axis: &[f64],
        f1_ppm_axis: &[f64],
        decimations: &[(usize, usize)],
        config: &ContourConfig2D,
    ) -> Result<Self, NmrDspError> {
        let ordered = |param, a: f64, b: f64| {
            if fits_f32(a) && fits_f32(b) {
                Ok((a.min(b), a.max(b)))
            } else {
                Err(invalid(
                    param,
                    "viewport bounds must be finite and representable as f32",
                ))
            }
        };
        let x_bounds = ordered("f2_viewport", config.f2_min_ppm, config.f2_max_ppm)?;
        let y_bounds = ordered("f1_viewport", config.f1_min_ppm, config.f1_max_ppm)?;
        let spans = |level: usize| {
            let (dec_f1, dec_f2) = decimations[level];
            (
                node_span(f1_ppm_axis, dec_f1, y_bounds),
                node_span(f2_ppm_axis, dec_f2, x_bounds),
            )
        };
        let mut level = 0;
        let (mut f1, mut f2) = spans(0);
        while level + 1 < decimations.len() && f1.visible.max(f2.visible) > MAX_VIEW_NODES {
            level += 1;
            (f1, f2) = spans(level);
        }
        let (dec_f1, dec_f2) = decimations[level];
        Ok(Self {
            level,
            f1,
            f2,
            xs: (f2.first..=f2.last)
                .map(|k| node_ppm(f2_ppm_axis, dec_f2, k))
                .collect(),
            ys: (f1.first..=f1.last)
                .map(|k| node_ppm(f1_ppm_axis, dec_f1, k))
                .collect(),
            x_bounds,
            y_bounds,
        })
    }

    /// Clip a segment to the viewport (Liang-Barsky). Untouched endpoints keep their exact bits,
    /// so neighbouring cells still agree on shared vertices.
    fn clip(&self, p: [f64; 2], q: [f64; 2]) -> Option<([f64; 2], [f64; 2])> {
        let (x_lo, x_hi) = self.x_bounds;
        let (y_lo, y_hi) = self.y_bounds;
        let inside = |v: [f64; 2]| v[0] >= x_lo && v[0] <= x_hi && v[1] >= y_lo && v[1] <= y_hi;
        if inside(p) && inside(q) {
            return Some((p, q));
        }
        let (dx, dy) = (q[0] - p[0], q[1] - p[1]);
        let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
        for (d, room) in [
            (-dx, p[0] - x_lo),
            (dx, x_hi - p[0]),
            (-dy, p[1] - y_lo),
            (dy, y_hi - p[1]),
        ] {
            if d == 0.0 {
                if room < 0.0 {
                    return None;
                }
            } else if d < 0.0 {
                t0 = t0.max(room / d);
            } else {
                t1 = t1.min(room / d);
            }
        }
        if t0 > t1 {
            return None;
        }
        let at = |t: f64| {
            [
                (p[0] + t * dx).clamp(x_lo, x_hi),
                (p[1] + t * dy).clamp(y_lo, y_hi),
            ]
        };
        Some((
            if t0 > 0.0 { at(t0) } else { p },
            if t1 < 1.0 { at(t1) } else { q },
        ))
    }
}

// ============================================================================
// Marching squares
// ============================================================================

/// Collects segments per level and enforces the frame budget.
#[derive(Debug)]
struct SegmentSink {
    positive: Vec<Vec<[f32; 4]>>,
    negative: Vec<Vec<[f32; 4]>>,
    total: usize,
    budget: usize,
    /// Levels below this index have been dropped.
    floor: usize,
    /// Highest level index holding a segment.
    highest: usize,
    truncated: bool,
}

impl SegmentSink {
    fn push(&mut self, k: usize, negative: bool, segment: [f32; 4]) {
        if k < self.floor {
            return;
        }
        // Dropping the lowest level only once the levels above it overflow the budget by
        // themselves gives the same result as counting every level first.
        while self.total >= self.budget && self.floor < k.max(self.highest) {
            self.total -= self.positive[self.floor].len() + self.negative[self.floor].len();
            self.positive[self.floor] = Vec::new();
            self.negative[self.floor] = Vec::new();
            self.floor += 1;
            self.truncated = false;
        }
        if k < self.floor {
            return;
        }
        if self.total >= self.budget {
            self.truncated = true;
            return;
        }
        let side = if negative {
            &mut self.negative
        } else {
            &mut self.positive
        };
        side[k].push(segment);
        self.total += 1;
        self.highest = self.highest.max(k);
    }
}

/// One tile's worth of work for one sign.
#[derive(Debug)]
struct TilePass<'a> {
    grid: &'a [f64],
    cols: usize,
    /// `-1.0` contours the negated grid, so negative levels share the positive code path.
    sign: f64,
    /// Cell ranges in level coordinates (end exclusive).
    rows_f1: (usize, usize),
    cols_f2: (usize, usize),
    /// Index range of the levels that cross this tile.
    k_range: (usize, usize),
}

fn march_view(
    mip: &MipLevel,
    data: &[f64],
    view: &View,
    levels: &[f64],
    config: &ContourConfig2D,
) -> (ContourFrame2D, ContourStats2D) {
    let mut sink = SegmentSink {
        positive: vec![Vec::new(); levels.len()],
        negative: vec![Vec::new(); levels.len()],
        total: 0,
        budget: config.max_segments,
        floor: 0,
        highest: 0,
        truncated: false,
    };
    let (grid_min, grid_max) = mip.grids(data);
    let (r0, r1) = (view.f1.first, view.f1.last);
    let (c0, c1) = (view.f2.first, view.f2.last);
    let (mut tiles_in_view, mut tiles_skipped) = (0, 0);
    // Levels in `(lo, hi]` have at least one node on each side.
    let crossing = |lo: f64, hi: f64| {
        (
            levels.partition_point(|&l| l <= lo),
            levels.partition_point(|&l| l <= hi),
        )
    };
    if r1 > r0 && c1 > c0 {
        for tr in r0 / TILE_CELLS..=(r1 - 1) / TILE_CELLS {
            for tc in c0 / TILE_CELLS..=(c1 - 1) / TILE_CELLS {
                tiles_in_view += 1;
                let tile = mip.tiles[tr * mip.tile_cols + tc];
                let mut touched = false;
                let passes = [
                    (grid_max, 1.0, crossing(tile.min, tile.max)),
                    (grid_min, -1.0, crossing(-tile.max, -tile.min)),
                ];
                for (grid, sign, k_range) in passes {
                    if k_range.0 >= k_range.1 || (sign < 0.0 && !config.include_negative) {
                        continue;
                    }
                    touched = true;
                    let pass = TilePass {
                        grid,
                        cols: mip.cols,
                        sign,
                        rows_f1: (r0.max(tr * TILE_CELLS), r1.min((tr + 1) * TILE_CELLS)),
                        cols_f2: (c0.max(tc * TILE_CELLS), c1.min((tc + 1) * TILE_CELLS)),
                        k_range,
                    };
                    march_tile(&pass, view, levels, &mut sink);
                }
                if !touched {
                    tiles_skipped += 1;
                }
            }
        }
    }

    let floor = sink.floor;
    let collect = |side: Vec<Vec<[f32; 4]>>, is_positive: bool| {
        side.into_iter()
            .zip(levels)
            .skip(floor)
            .map(move |(segments, &level)| {
                let level_value = if is_positive { level } else { -level };
                ContourLevelSegments {
                    is_positive,
                    level_value,
                    segments,
                }
            })
    };
    let mut out: Vec<ContourLevelSegments> = collect(sink.positive, true).collect();
    if config.include_negative {
        out.extend(collect(sink.negative, false));
    }
    #[allow(clippy::cast_possible_truncation)]
    let frame = ContourFrame2D {
        f2_min: view.x_bounds.0 as f32,
        f2_max: view.x_bounds.1 as f32,
        f1_min: view.y_bounds.0 as f32,
        f1_max: view.y_bounds.1 as f32,
        levels: out,
    };
    let stats = ContourStats2D {
        mip_level: view.level,
        decimation_f1: mip.dec_f1,
        decimation_f2: mip.dec_f2,
        visible_nodes_f1: view.f1.visible,
        visible_nodes_f2: view.f2.visible,
        tiles_in_view,
        tiles_skipped,
        levels_dropped: floor,
        truncated: sink.truncated,
    };
    (frame, stats)
}

fn march_tile(pass: &TilePass<'_>, view: &View, levels: &[f64], sink: &mut SegmentSink) {
    let (c_lo, c_hi) = pass.cols_f2;
    let sign = pass.sign;
    let lowest = levels[pass.k_range.0];
    for r in pass.rows_f1.0..pass.rows_f1.1 {
        let upper = &pass.grid[r * pass.cols + c_lo..=r * pass.cols + c_hi];
        let lower = &pass.grid[(r + 1) * pass.cols + c_lo..=(r + 1) * pass.cols + c_hi];
        let mut tl = sign * upper[0];
        let mut bl = sign * lower[0];
        for i in 1..upper.len() {
            let tr = sign * upper[i];
            let br = sign * lower[i];
            if tl >= lowest || tr >= lowest || bl >= lowest || br >= lowest {
                let at = (r - view.f1.first, c_lo + i - 1 - view.f2.first);
                march_cell([tl, tr, br, bl], at, pass, view, levels, sink);
            }
            tl = tr;
            bl = br;
        }
    }
}

/// Emit every level crossing one cell. Corners run clockwise from the lowest row and column.
#[allow(clippy::cast_possible_truncation)]
fn march_cell(
    corners: [f64; 4],
    (row, col): (usize, usize),
    pass: &TilePass<'_>,
    view: &View,
    levels: &[f64],
    sink: &mut SegmentSink,
) {
    let (mut lo, mut hi) = (corners[0], corners[0]);
    for v in corners {
        // `build` rejects non-finite samples, but the 1x matrix is supplied again per call.
        if !v.is_finite() {
            return;
        }
        if v < lo {
            lo = v;
        }
        if v > hi {
            hi = v;
        }
    }
    let (x0, x1) = (view.xs[col], view.xs[col + 1]);
    let (y0, y1) = (view.ys[row], view.ys[row + 1]);
    let negative = pass.sign < 0.0;
    let mut k = pass.k_range.0.max(sink.floor);
    while k < pass.k_range.1 && levels[k] <= lo {
        k += 1;
    }
    while k < pass.k_range.1 && levels[k] <= hi {
        let level = levels[k];
        let [tl, tr, br, bl] = [
            corners[0] - level,
            corners[1] - level,
            corners[2] - level,
            corners[3] - level,
        ];
        // Each edge is interpolated from its lower-index node, so both cells sharing the edge
        // compute the same bits. Halve on overflow when opposite-sign corners span > f64::MAX.
        let edge_frac = |a: f64, b: f64| -> f64 {
            let d = a - b;
            if d.is_finite() {
                a / d
            } else {
                (0.5 * a) / (0.5 * a - 0.5 * b)
            }
        };
        let top = || [x0 + (x1 - x0) * edge_frac(tl, tr), y0];
        let bottom = || [x0 + (x1 - x0) * edge_frac(bl, br), y1];
        let left = || [x0, y0 + (y1 - y0) * edge_frac(tl, bl)];
        let right = || [x1, y0 + (y1 - y0) * edge_frac(tr, br)];
        let case = u8::from(tl >= 0.0)
            | u8::from(tr >= 0.0) << 1
            | u8::from(br >= 0.0) << 2
            | u8::from(bl >= 0.0) << 3;
        // Asymptotic decider: the bilinear saddle lies at or above the level exactly when the
        // product of the corners above it is at least the product of the corners below it.
        // Fall back to log-magnitudes if either product overflows f64 (> ~1.34e154).
        let prod_ge = |a: f64, b: f64, c: f64, d: f64| -> bool {
            let lhs = a * b;
            let rhs = c * d;
            if lhs.is_finite() && rhs.is_finite() {
                lhs >= rhs
            } else {
                let (aa, bb, cc, dd) = (a.abs(), b.abs(), c.abs(), d.abs());
                let lhs_zero = aa == 0.0 || bb == 0.0;
                let rhs_zero = cc == 0.0 || dd == 0.0;
                if lhs_zero {
                    rhs_zero
                } else if rhs_zero {
                    true
                } else {
                    aa.ln() + bb.ln() >= cc.ln() + dd.ln()
                }
            }
        };
        let split_tr_bl = match case {
            5 => prod_ge(tl, br, tr, bl),
            10 => !prod_ge(tr, bl, tl, br),
            _ => false,
        };
        let (first, second) = match case {
            1 | 14 => ((top(), left()), None),
            2 | 13 => ((top(), right()), None),
            3 | 12 => ((left(), right()), None),
            4 | 11 => ((right(), bottom()), None),
            6 | 9 => ((top(), bottom()), None),
            7 | 8 => ((left(), bottom()), None),
            _ if split_tr_bl => ((top(), right()), Some((left(), bottom()))),
            _ => ((top(), left()), Some((right(), bottom()))),
        };
        for (p, q) in std::iter::once(first).chain(second) {
            if let Some((p, q)) = view.clip(p, q) {
                let segment = [p[0] as f32, p[1] as f32, q[0] as f32, q[1] as f32];
                // A level passing exactly through a corner yields a zero-length segment.
                if segment[0] != segment[2] || segment[1] != segment[3] {
                    sink.push(k, negative, segment);
                }
            }
        }
        k += 1;
    }
}

// ============================================================================
// NMR2 wire codec
// ============================================================================

/// Encode a frame as `NMR2` (little-endian):
///
/// | offset | field |
/// |---|---|
/// | 0 | magic `b"NMR2"` |
/// | 4 | `version: u16`, `flags: u16` (bit 0: has negative levels) |
/// | 8 | `f2_min`, `f2_max`, `f1_min`, `f1_max`: `f32` |
/// | 24 | `level_count: u32`, `total_segments: u32` |
/// | 32 | per level: `level_value: f32`, `sign: i8`, `pad: [u8; 3]`, `segment_count: u32` |
/// | `32 + 12 * level_count` | per segment, in level order: `x0`, `y0`, `x1`, `y1`: `f32` |
///
/// Every field after the magic is naturally aligned, so a `Float32Array` can view the segment
/// block in place. `level_value` is signed and stored as `f32`.
///
/// # Errors
/// A frame that [`decode_nmr2`] would reject, such as one with a non-finite coordinate.
#[allow(clippy::cast_possible_truncation)]
pub fn encode_nmr2(frame: &ContourFrame2D) -> Result<Vec<u8>, NmrDspError> {
    let bounds = [frame.f2_min, frame.f2_max, frame.f1_min, frame.f1_max];
    validate_bounds(bounds)?;
    if frame.levels.len() > NMR2_MAX_LEVELS {
        return Err(invalid(
            "nmr2_level_count",
            format!("exceeds {NMR2_MAX_LEVELS}"),
        ));
    }
    let total = frame.total_segments();
    let total_u32 = u32::try_from(total)
        .map_err(|_| invalid("nmr2_total_segments", "exceeds the u32 range"))?;
    let has_negative = frame.levels.iter().any(|l| !l.is_positive);
    let flags = if has_negative {
        NMR2_FLAG_HAS_NEGATIVE
    } else {
        0
    };

    let mut out = Vec::with_capacity(
        NMR2_HEADER_BYTES + frame.levels.len() * NMR2_LEVEL_BYTES + total * NMR2_SEGMENT_BYTES,
    );
    out.extend_from_slice(&NMR2_MAGIC);
    out.extend_from_slice(&NMR2_VERSION.to_le_bytes());
    out.extend_from_slice(&flags.to_le_bytes());
    for v in bounds {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out.extend_from_slice(&(frame.levels.len() as u32).to_le_bytes());
    out.extend_from_slice(&total_u32.to_le_bytes());
    for level in &frame.levels {
        let value = level.level_value as f32;
        let sign: i8 = if level.is_positive { 1 } else { -1 };
        validate_level(value, sign)?;
        out.extend_from_slice(&value.to_le_bytes());
        out.extend_from_slice(&[sign.to_le_bytes()[0], 0, 0, 0]);
        out.extend_from_slice(&(level.segments.len() as u32).to_le_bytes());
    }
    for segment in frame.levels.iter().flat_map(|l| &l.segments) {
        validate_segment(segment)?;
        for v in segment {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    Ok(out)
}

fn validate_bounds([f2_min, f2_max, f1_min, f1_max]: [f32; 4]) -> Result<(), NmrDspError> {
    let ok = [f2_min, f2_max, f1_min, f1_max]
        .into_iter()
        .all(f32::is_finite)
        && f2_min <= f2_max
        && f1_min <= f1_max;
    if ok {
        Ok(())
    } else {
        Err(invalid("nmr2_bounds", "must be finite with min <= max"))
    }
}

fn validate_level(value: f32, sign: i8) -> Result<(), NmrDspError> {
    let ok = value.is_finite() && ((sign == 1 && value > 0.0) || (sign == -1 && value < 0.0));
    if ok {
        Ok(())
    } else {
        Err(invalid(
            "nmr2_level",
            format!("value {value} is inconsistent with sign {sign}"),
        ))
    }
}

fn validate_segment(segment: &[f32; 4]) -> Result<(), NmrDspError> {
    if segment.iter().copied().all(f32::is_finite) {
        Ok(())
    } else {
        Err(invalid("nmr2_segment", "coordinates must be finite"))
    }
}

/// `N` bytes at `at`; callers have already checked the length.
fn bytes_at<const N: usize>(bytes: &[u8], at: usize) -> [u8; N] {
    std::array::from_fn(|i| bytes[at + i])
}

/// Decode an `NMR2` buffer. See [`encode_nmr2`] for the layout.
///
/// The declared sizes must account for the buffer exactly, and this is checked before anything is
/// allocated, so a corrupt header cannot trigger an oversized allocation.
///
/// # Errors
/// Wrong magic or version, unknown flags, truncated or trailing bytes, inconsistent counts, or
/// non-finite values.
pub fn decode_nmr2(bytes: &[u8]) -> Result<ContourFrame2D, NmrDspError> {
    if bytes.len() < NMR2_HEADER_BYTES {
        return Err(invalid(
            "nmr2_length",
            format!(
                "{} bytes is shorter than the {NMR2_HEADER_BYTES}-byte header",
                bytes.len()
            ),
        ));
    }
    if bytes[..4] != NMR2_MAGIC {
        return Err(invalid("nmr2_magic", "not an NMR2 buffer"));
    }
    let version = u16::from_le_bytes(bytes_at(bytes, 4));
    if version != NMR2_VERSION {
        return Err(invalid(
            "nmr2_version",
            format!("unsupported version {version}"),
        ));
    }
    let flags = u16::from_le_bytes(bytes_at(bytes, 6));
    if flags & !NMR2_FLAG_HAS_NEGATIVE != 0 {
        return Err(invalid(
            "nmr2_flags",
            format!("unknown flag bits {flags:#06x}"),
        ));
    }
    let bounds: [f32; 4] = std::array::from_fn(|i| f32::from_le_bytes(bytes_at(bytes, 8 + 4 * i)));
    validate_bounds(bounds)?;
    let level_count = u32::from_le_bytes(bytes_at(bytes, 24));
    let total_segments = u32::from_le_bytes(bytes_at(bytes, 28));
    if level_count as usize > NMR2_MAX_LEVELS {
        return Err(invalid(
            "nmr2_level_count",
            format!("{level_count} exceeds {NMR2_MAX_LEVELS}"),
        ));
    }
    // u64: the product overflows usize on wasm32.
    let expected = NMR2_HEADER_BYTES as u64
        + u64::from(level_count) * NMR2_LEVEL_BYTES as u64
        + u64::from(total_segments) * NMR2_SEGMENT_BYTES as u64;
    if bytes.len() as u64 != expected {
        return Err(invalid(
            "nmr2_length",
            format!(
                "header declares {expected} bytes, buffer has {}",
                bytes.len()
            ),
        ));
    }

    let mut descriptors = Vec::with_capacity(level_count as usize);
    let mut declared = 0_u64;
    for i in 0..level_count as usize {
        let at = NMR2_HEADER_BYTES + i * NMR2_LEVEL_BYTES;
        let value = f32::from_le_bytes(bytes_at(bytes, at));
        let sign = i8::from_le_bytes(bytes_at(bytes, at + 4));
        validate_level(value, sign)?;
        if bytes[at + 5..at + 8] != [0; 3] {
            return Err(invalid("nmr2_level", "padding must be zero"));
        }
        let count = u32::from_le_bytes(bytes_at(bytes, at + 8));
        declared += u64::from(count);
        descriptors.push((value, sign, count as usize));
    }
    if declared != u64::from(total_segments) {
        return Err(invalid(
            "nmr2_total_segments",
            format!("levels declare {declared}, header declares {total_segments}"),
        ));
    }
    let has_negative = descriptors.iter().any(|d| d.1 < 0);
    if has_negative != (flags & NMR2_FLAG_HAS_NEGATIVE != 0) {
        return Err(invalid(
            "nmr2_flags",
            "negative-level flag disagrees with the levels",
        ));
    }

    let mut at = NMR2_HEADER_BYTES + descriptors.len() * NMR2_LEVEL_BYTES;
    let mut levels = Vec::with_capacity(descriptors.len());
    for (value, sign, count) in descriptors {
        let mut segments = Vec::with_capacity(count);
        for _ in 0..count {
            let segment: [f32; 4] =
                std::array::from_fn(|i| f32::from_le_bytes(bytes_at(bytes, at + 4 * i)));
            validate_segment(&segment)?;
            segments.push(segment);
            at += NMR2_SEGMENT_BYTES;
        }
        levels.push(ContourLevelSegments {
            is_positive: sign > 0,
            level_value: f64::from(value),
            segments,
        });
    }
    let [f2_min, f2_max, f1_min, f1_max] = bounds;
    Ok(ContourFrame2D {
        f2_min,
        f2_max,
        f1_min,
        f1_max,
        levels,
    })
}

// ============================================================================
// Cross-peak picking
// ============================================================================

/// Integration boxes stop where the signal falls below this fraction of the apex.
const VOLUME_FLOOR_FRACTION: f64 = 0.01;
/// Integration boxes extend at most this many samples from the apex along each axis.
const VOLUME_MAX_HALF_WIDTH: usize = 64;

/// Cross-peak picking options.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrossPeakConfig2D {
    /// Noise standard deviation in data units. Must be positive.
    pub noise_sigma: f64,
    /// Peaks must exceed `min_snr * noise_sigma`.
    pub min_snr: f64,
    /// Also pick negative minima.
    pub include_negative: bool,
    /// Discard peaks with `|f2_ppm - f1_ppm|` up to this width (homonuclear diagonal).
    pub exclude_diagonal_ppm: Option<f64>,
    /// Keep at most this many peaks, strongest first.
    pub max_peaks: usize,
}

/// A picked 2D cross peak.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrossPeak2D {
    /// Interpolated F2 position (ppm).
    pub f2_ppm: f64,
    /// Interpolated F1 position (ppm).
    pub f1_ppm: f64,
    /// Interpolated apex height, negative for a negative peak.
    pub intensity: f64,
    /// Signed box integral in intensity x ppm x ppm. The box follows the peak from its apex along
    /// each axis down to 1% of the apex or the noise, whichever is higher, or to the valley before
    /// a neighbour. Overlapped peaks share intensity.
    pub volume: f64,
    /// `|intensity| / noise_sigma`.
    pub snr: f64,
    /// F1 index of the apex sample.
    pub row_f1: usize,
    /// F2 index of the apex sample.
    pub col_f2: usize,
}

/// Pick 2D cross peaks as local extrema over a 3 x 3 neighbourhood of the full matrix.
///
/// Positions are refined with separable 3-point parabolas. Peaks are sorted by `|intensity|`
/// descending, and the diagonal is excluded before `max_peaks` applies. Samples on the matrix
/// border lack a full neighbourhood and are never picked. Among equal adjacent samples the one
/// first in row-major order is reported.
///
/// # Errors
/// Empty or mismatched input, a non-finite sample, a non-monotonic axis, or an invalid `config`.
pub fn pick_cross_peaks_2d(
    data: &[f64],
    rows_f1: usize,
    cols_f2: usize,
    f2_ppm_axis: &[f64],
    f1_ppm_axis: &[f64],
    config: &CrossPeakConfig2D,
) -> Result<Vec<CrossPeak2D>, NmrDspError> {
    validate_dims(data, rows_f1, cols_f2)?;
    validate_axis("f2_ppm_axis", f2_ppm_axis, cols_f2)?;
    validate_axis("f1_ppm_axis", f1_ppm_axis, rows_f1)?;
    validate_finite(data, cols_f2)?;
    if !(config.noise_sigma > 0.0 && config.noise_sigma.is_finite()) {
        return Err(invalid("noise_sigma", "must be finite and positive"));
    }
    if !(config.min_snr >= 0.0 && config.min_snr.is_finite()) {
        return Err(invalid("min_snr", "must be finite and non-negative"));
    }
    if config
        .exclude_diagonal_ppm
        .is_some_and(|w| !(w >= 0.0 && w.is_finite()))
    {
        return Err(invalid(
            "exclude_diagonal_ppm",
            "must be finite and non-negative",
        ));
    }

    let threshold = config.min_snr * config.noise_sigma;
    let mut peaks = Vec::new();
    for r in 1..rows_f1.saturating_sub(1) {
        let above = &data[(r - 1) * cols_f2..r * cols_f2];
        let row = &data[r * cols_f2..(r + 1) * cols_f2];
        let below = &data[(r + 1) * cols_f2..(r + 2) * cols_f2];
        for c in 1..cols_f2.saturating_sub(1) {
            let v = row[c];
            let sign = if v > threshold {
                1.0
            } else if config.include_negative && v < -threshold {
                -1.0
            } else {
                continue;
            };
            let apex = sign * v;
            let earlier = [above[c - 1], above[c], above[c + 1], row[c - 1]];
            let later = [row[c + 1], below[c - 1], below[c], below[c + 1]];
            // Strict on one side only, so a flat top of equal samples is picked once.
            if earlier.iter().any(|n| sign * n >= apex) || later.iter().any(|n| sign * n > apex) {
                continue;
            }
            // If an equal-height neighbor exists in `later`, verify the entire 8-connected
            // plateau is a true interior local extremum whose lexicographical minimum is `(r, c)`.
            if later.iter().any(|&n| sign * n == apex)
                && !is_true_plateau_extremum(data, rows_f1, cols_f2, r, c, sign, apex)
            {
                continue;
            }
            let (offset_f2, gain_f2) = parabolic_apex(sign * row[c - 1], apex, sign * row[c + 1]);
            let (offset_f1, gain_f1) = parabolic_apex(sign * above[c], apex, sign * below[c]);
            let f2_ppm = ppm_at(f2_ppm_axis, c, offset_f2);
            let f1_ppm = ppm_at(f1_ppm_axis, r, offset_f1);
            if config
                .exclude_diagonal_ppm
                .is_some_and(|w| (f2_ppm - f1_ppm).abs() <= w)
            {
                continue;
            }
            let height = (apex + gain_f2 + gain_f1).min(f64::MAX);
            let snr_raw = height / config.noise_sigma;
            let snr = if snr_raw.is_finite() { snr_raw } else { f64::MAX };
            peaks.push(CrossPeak2D {
                f2_ppm,
                f1_ppm,
                intensity: sign * height,
                volume: 0.0,
                snr,
                row_f1: r,
                col_f2: c,
            });
        }
    }
    peaks.sort_by(|a, b| {
        let by_height = b.intensity.abs().total_cmp(&a.intensity.abs());
        by_height.then((a.row_f1, a.col_f2).cmp(&(b.row_f1, b.col_f2)))
    });
    peaks.truncate(config.max_peaks);
    for peak in &mut peaks {
        peak.volume = box_volume(data, f2_ppm_axis, f1_ppm_axis, config.noise_sigma, peak);
    }
    Ok(peaks)
}

/// Verify via 8-connected BFS that the equal-valued plateau containing `(start_r, start_c)`
/// has no higher neighbor (not a flat shoulder), does not touch the matrix border, and has
/// `(start_r, start_c)` as its unique lexicographically smallest cell.
fn is_true_plateau_extremum(
    data: &[f64],
    rows: usize,
    cols: usize,
    start_r: usize,
    start_c: usize,
    sign: f64,
    apex: f64,
) -> bool {
    let mut visited = std::collections::HashSet::new();
    let mut queue = std::collections::VecDeque::new();
    visited.insert((start_r, start_c));
    queue.push_back((start_r, start_c));

    while let Some((r, c)) = queue.pop_front() {
        for nr in r.saturating_sub(1)..=(r + 1).min(rows - 1) {
            for nc in c.saturating_sub(1)..=(c + 1).min(cols - 1) {
                if nr == r && nc == c {
                    continue;
                }
                let val = sign * data[nr * cols + nc];
                if val > apex {
                    return false;
                }
                if val == apex {
                    if nr == 0 || nr + 1 == rows || nc == 0 || nc + 1 == cols {
                        return false;
                    }
                    if (nr, nc) < (start_r, start_c) {
                        return false;
                    }
                    if visited.insert((nr, nc)) {
                        queue.push_back((nr, nc));
                    }
                }
            }
        }
    }
    true
}

/// Vertex of the parabola through three samples around a maximum: `(offset in samples, height
/// above the middle sample)`.
fn parabolic_apex(before: f64, apex: f64, after: f64) -> (f64, f64) {
    let curvature = before - 2.0 * apex + after;
    if !(curvature < 0.0 && curvature.is_finite()) {
        return (0.0, 0.0);
    }
    let offset = (0.5 * (before - after) / curvature).clamp(-0.5, 0.5);
    (offset, -0.25 * (before - after) * offset)
}

/// Ppm at a fractional offset from an interior sample, using the spacing on that side.
fn ppm_at(axis: &[f64], index: usize, offset: f64) -> f64 {
    let toward = if offset < 0.0 {
        axis[index - 1]
    } else {
        axis[index + 1]
    };
    axis[index] + offset.abs() * (toward - axis[index])
}

fn box_volume(
    data: &[f64],
    f2_ppm_axis: &[f64],
    f1_ppm_axis: &[f64],
    noise_sigma: f64,
    peak: &CrossPeak2D,
) -> f64 {
    let (rows, cols) = (f1_ppm_axis.len(), f2_ppm_axis.len());
    let (r, c) = (peak.row_f1, peak.col_f2);
    let sign = peak.intensity.signum();
    let along_f2 = |k: usize| sign * data[r * cols + k];
    let along_f1 = |k: usize| sign * data[k * cols + c];
    let (c0, c1) = box_extent(along_f2, c, cols, noise_sigma);
    let (r0, r1) = box_extent(along_f1, r, rows, noise_sigma);
    let sum: f64 = (r0..=r1)
        .map(|i| data[i * cols + c0..=i * cols + c1].iter().sum::<f64>())
        .sum();
    #[allow(clippy::cast_precision_loss)]
    let spacing = |axis: &[f64], a: usize, b: usize| (axis[b] - axis[a]).abs() / (b - a) as f64;
    let dx = spacing(f2_ppm_axis, c0, c1);
    let dy = spacing(f1_ppm_axis, r0, r1);
    let prod = (sum * dx) * dy;
    if prod.is_finite() {
        return prod;
    }
    let scaled: f64 = (r0..=r1)
        .flat_map(|i| &data[i * cols + c0..=i * cols + c1])
        .map(|&v| (v * dx) * dy)
        .sum();
    if scaled.is_finite() {
        scaled
    } else if scaled.is_nan() {
        0.0
    } else {
        scaled.signum() * f64::MAX
    }
}

/// Inclusive extent of a peak around an interior apex, at least one sample to each side.
fn box_extent(
    value: impl Fn(usize) -> f64,
    apex: usize,
    len: usize,
    noise_sigma: f64,
) -> (usize, usize) {
    let floor = noise_sigma.max(VOLUME_FLOOR_FRACTION * value(apex));
    let reach = |limit: usize, step: &dyn Fn(usize) -> usize| {
        let mut lowest = value(apex);
        let mut taken = 1;
        for n in 1..=limit.min(VOLUME_MAX_HALF_WIDTH) {
            let v = value(step(n));
            // A rise of more than the noise above the running minimum is the next peak.
            if v < floor || v > lowest + noise_sigma {
                break;
            }
            lowest = lowest.min(v);
            taken = n;
        }
        taken
    };
    let before = reach(apex, &|n| apex - n);
    let after = reach(len - 1 - apex, &|n| apex + n);
    (apex - before, apex + after)
}
