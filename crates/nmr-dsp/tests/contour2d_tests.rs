//! Tests for the 2D tile pyramid, contour extractor, `NMR2` codec, and cross-peak picker.

use std::collections::HashMap;
use std::hint::black_box;
use std::time::{Duration, Instant};

use nmr_dsp::contour2d::*;
use nmr_dsp::error::NmrDspError;

// ---------------------------------------------------------------------------
// Synthetic spectra
// ---------------------------------------------------------------------------

/// Gaussian peak; centres and widths in ppm.
#[derive(Debug, Clone, Copy)]
struct Gauss {
    f2: f64,
    f1: f64,
    sigma_f2: f64,
    sigma_f1: f64,
    height: f64,
}

#[derive(Debug)]
struct Spectrum {
    data: Vec<f64>,
    rows: usize,
    cols: usize,
    f2: Vec<f64>,
    f1: Vec<f64>,
}

impl Spectrum {
    fn contours(&self, cfg: &ContourConfig2D) -> (ContourFrame2D, ContourStats2D) {
        let pyramid = TilePyramid2D::build(&self.data, self.rows, self.cols).unwrap();
        pyramid
            .extract_contours(&self.data, &self.f2, &self.f1, cfg)
            .unwrap()
    }

    fn one_shot(&self, cfg: &ContourConfig2D) -> Result<ContourFrame2D, NmrDspError> {
        extract_contours_2d(&self.data, self.rows, self.cols, &self.f2, &self.f1, cfg)
    }

    fn picks(&self, cfg: &CrossPeakConfig2D) -> Vec<CrossPeak2D> {
        pick_cross_peaks_2d(&self.data, self.rows, self.cols, &self.f2, &self.f1, cfg).unwrap()
    }
}

/// `n` evenly spaced points from `from` to `to`, both included.
fn axis(n: usize, from: f64, to: f64) -> Vec<f64> {
    (0..n)
        .map(|i| from + (to - from) * i as f64 / (n - 1) as f64)
        .collect()
}

fn synth(f1: Vec<f64>, f2: Vec<f64>, peaks: &[Gauss], noise: f64) -> Spectrum {
    let (rows, cols) = (f1.len(), f2.len());
    let mut data = vec![0.0; rows * cols];
    for p in peaks {
        let profile = |ax: &[f64], mu: f64, s: f64| -> Vec<(usize, f64)> {
            let z = |v: f64| (v - mu) / s;
            ax.iter()
                .enumerate()
                .filter(|(_, v)| z(**v).abs() < 9.0)
                .map(|(i, v)| (i, (-0.5 * z(*v) * z(*v)).exp()))
                .collect()
        };
        let along_f2 = profile(&f2, p.f2, p.sigma_f2);
        for (r, gy) in profile(&f1, p.f1, p.sigma_f1) {
            for &(c, gx) in &along_f2 {
                data[r * cols + c] += p.height * gy * gx;
            }
        }
    }
    if noise > 0.0 {
        let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
        for v in &mut data {
            // Sum of four uniforms: near-Gaussian with sigma = `noise`.
            let u: f64 = (0..4).map(|_| rng.unit() - 0.5).sum();
            *v += noise * u * 3.0_f64.sqrt();
        }
    }
    Spectrum {
        data,
        rows,
        cols,
        f2,
        f1,
    }
}

/// xorshift64.
struct Rng(u64);

impl Rng {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }
}

/// Grid whose ppm axes equal the sample indices.
fn index_grid(rows: usize, cols: usize, data: Vec<f64>) -> Spectrum {
    let ramp = |n: usize| (0..n).map(|i| i as f64).collect();
    Spectrum {
        data,
        rows,
        cols,
        f2: ramp(cols),
        f1: ramp(rows),
    }
}

fn config(s: &Spectrum, base_level: f64, num_levels: usize) -> ContourConfig2D {
    ContourConfig2D {
        base_level,
        num_levels,
        max_segments: usize::MAX,
        ..ContourConfig2D::full_view(1.0, &s.f2, &s.f1)
    }
}

/// Two positive and one negative peak on descending axes, away from every tile corner.
fn three_peaks(rows: usize, cols: usize, noise: f64) -> Spectrum {
    let g = |f2, f1, height| Gauss {
        f2,
        f1,
        sigma_f2: 0.04,
        sigma_f1: 0.05,
        height,
    };
    synth(
        axis(rows, 10.0, 0.0),
        axis(cols, 10.0, 0.0),
        &[
            g(7.313, 2.127, 100.0),
            g(3.071, 8.219, 60.0),
            g(5.501, 5.013, -80.0),
        ],
        noise,
    )
}

// ---------------------------------------------------------------------------
// Contour helpers
// ---------------------------------------------------------------------------

fn vertices(segments: &[[f32; 4]]) -> impl Iterator<Item = (f64, f64)> + '_ {
    segments
        .iter()
        .flat_map(|s| [(s[0], s[1]), (s[2], s[3])])
        .map(|(x, y)| (f64::from(x), f64::from(y)))
}

/// Trace bit-exact shared endpoints into closed loops and return the area of each.
/// Panics unless every vertex joins exactly two segments.
fn closed_loop_areas(segments: &[[f32; 4]]) -> Vec<f64> {
    let key = |x: f32, y: f32| (x.to_bits(), y.to_bits());
    let mut at: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for (i, s) in segments.iter().enumerate() {
        at.entry(key(s[0], s[1])).or_default().push(i);
        at.entry(key(s[2], s[3])).or_default().push(i);
    }
    assert!(at.values().all(|v| v.len() == 2), "contour is not closed");
    let mut used = vec![false; segments.len()];
    let mut areas = Vec::new();
    for start in 0..segments.len() {
        if used[start] {
            continue;
        }
        let (x0, y0) = (f64::from(segments[start][0]), f64::from(segments[start][1]));
        let (mut i, mut from, mut doubled) =
            (start, key(segments[start][0], segments[start][1]), 0.0);
        while !used[i] {
            used[i] = true;
            let s = segments[i];
            let (a, b) = if key(s[0], s[1]) == from {
                ([s[0], s[1]], [s[2], s[3]])
            } else {
                ([s[2], s[3]], [s[0], s[1]])
            };
            doubled += (f64::from(a[0]) - x0) * (f64::from(b[1]) - y0)
                - (f64::from(b[0]) - x0) * (f64::from(a[1]) - y0);
            from = key(b[0], b[1]);
            let next = at[&from].iter().copied().find(|&j| !used[j]);
            i = next.unwrap_or(i);
        }
        areas.push((0.5 * doubled).abs());
    }
    areas
}

/// Order-independent form of a level's segments.
fn canonical(segments: &[[f32; 4]]) -> Vec<[u32; 4]> {
    let mut out: Vec<[u32; 4]> = segments
        .iter()
        .map(|s| {
            let (p, q) = (
                [s[0].to_bits(), s[1].to_bits()],
                [s[2].to_bits(), s[3].to_bits()],
            );
            let (p, q) = if p <= q { (p, q) } else { (q, p) };
            [p[0], p[1], q[0], q[1]]
        })
        .collect();
    out.sort_unstable();
    out
}

/// Reference marcher without tiles, mips, or a budget. It pairs crossed edges directly and
/// evaluates the bilinear saddle value itself instead of using a case table.
fn brute_force(s: &Spectrum, signed_level: f64) -> Vec<[f32; 4]> {
    let sign = signed_level.signum();
    let level = signed_level.abs();
    let mut out = Vec::new();
    for r in 0..s.rows - 1 {
        for c in 0..s.cols - 1 {
            let node = |dr: usize, dc: usize| {
                let v = sign * s.data[(r + dr) * s.cols + c + dc];
                (s.f2[c + dc], s.f1[r + dr], v)
            };
            let cross = |a: (f64, f64, f64), b: (f64, f64, f64)| {
                ((a.2 >= level) != (b.2 >= level)).then(|| {
                    let t = (a.2 - level) / ((a.2 - level) - (b.2 - level));
                    [
                        (a.0 + (b.0 - a.0) * t) as f32,
                        (a.1 + (b.1 - a.1) * t) as f32,
                    ]
                })
            };
            let (tl, tr, bl, br) = (node(0, 0), node(0, 1), node(1, 0), node(1, 1));
            let edges = [cross(tl, tr), cross(tr, br), cross(bl, br), cross(tl, bl)];
            let hit: Vec<[f32; 2]> = edges.iter().flatten().copied().collect();
            let pairs: &[(usize, usize)] = match hit.len() {
                0 => &[],
                2 => &[(0, 1)],
                4 => {
                    let saddle = (tl.2 * br.2 - tr.2 * bl.2) / (tl.2 + br.2 - tr.2 - bl.2);
                    // Cut off the corners on the opposite side of the level from the saddle.
                    if (tl.2 >= level) == (saddle >= level) {
                        &[(0, 1), (2, 3)]
                    } else {
                        &[(0, 3), (1, 2)]
                    }
                }
                n => panic!("{n} crossings"),
            };
            for &(i, j) in pairs {
                if hit[i] != hit[j] {
                    out.push([hit[i][0], hit[i][1], hit[j][0], hit[j][1]]);
                }
            }
        }
    }
    out
}

fn assert_matches_brute_force(s: &Spectrum, frame: &ContourFrame2D) {
    for level in &frame.levels {
        let expected = brute_force(s, level.level_value);
        assert_eq!(
            canonical(&level.segments),
            canonical(&expected),
            "level {}",
            level.level_value
        );
    }
}

// ---------------------------------------------------------------------------
// Tile pyramid
// ---------------------------------------------------------------------------

#[test]
fn pyramid_decimates_each_axis_only_as_far_as_a_full_view_needs() {
    let decimations = |rows: usize, cols: usize| {
        let p = TilePyramid2D::build(&vec![0.0; rows * cols], rows, cols).unwrap();
        (0..p.num_levels())
            .map(|l| p.decimation(l).unwrap())
            .collect::<Vec<_>>()
    };
    assert_eq!(decimations(2048, 4096), [(1, 1), (2, 2), (4, 4), (4, 8)]);
    assert_eq!(decimations(256, 2048), [(1, 1), (1, 2), (1, 4)]);
    assert_eq!(decimations(512, 512), [(1, 1)]);
}

#[test]
fn every_tile_range_is_the_exact_extremum_of_the_samples_it_covers() {
    // Sizes that leave partial blocks and partial tiles at every level.
    let s = synth(axis(1031, 0.0, 1.0), axis(1157, 0.0, 1.0), &[], 1.0);
    let p = TilePyramid2D::build(&s.data, s.rows, s.cols).unwrap();
    assert_eq!(p.num_levels(), 3);
    for level in 0..p.num_levels() {
        let (d1, d2) = p.decimation(level).unwrap();
        let (rows, cols) = (s.rows.div_ceil(d1), s.cols.div_ceil(d2));
        let tile_cols = (cols - 1).div_ceil(TILE_CELLS);
        let tiles = p.tiles(level).unwrap();
        assert_eq!(tiles.len(), (rows - 1).div_ceil(TILE_CELLS) * tile_cols);
        for (i, tile) in tiles.iter().enumerate() {
            let (tr, tc) = (i / tile_cols, i % tile_cols);
            // 65 x 65 nodes, each pooling d1 x d2 samples.
            let r_end = ((tr * TILE_CELLS + TILE_CELLS + 1) * d1).min(s.rows);
            let c_end = ((tc * TILE_CELLS + TILE_CELLS + 1) * d2).min(s.cols);
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for r in tr * TILE_CELLS * d1..r_end {
                for &v in &s.data[r * s.cols + tc * TILE_CELLS * d2..r * s.cols + c_end] {
                    lo = lo.min(v);
                    hi = hi.max(v);
                }
            }
            assert_eq!((tile.min, tile.max), (lo, hi), "level {level} tile {i}");
        }
    }
}

#[test]
fn background_tiles_are_skipped_without_changing_the_result() {
    let s = three_peaks(512, 512, 1.0);
    let cfg = config(&s, 5.0, 10);
    let (frame, stats) = s.contours(&cfg);
    assert_eq!((stats.mip_level, stats.tiles_in_view), (0, 64));

    let p = TilePyramid2D::build(&s.data, s.rows, s.cols).unwrap();
    let background = p
        .tiles(0)
        .unwrap()
        .iter()
        .filter(|t| t.is_background(5.0))
        .count();
    assert_eq!(stats.tiles_skipped, background);
    // Three compact peaks can touch at most four tiles each.
    assert!(
        background >= 64 - 12,
        "only {background} of 64 tiles skipped"
    );
    assert!(frame.total_segments() > 100);
    assert_matches_brute_force(&s, &frame);
}

#[test]
fn mip_selection_keeps_the_visible_grid_within_512_nodes() {
    let (rows, cols) = (2048, 4096);
    let s = Spectrum {
        data: vec![0.0; rows * cols],
        rows,
        cols,
        f2: axis(cols, 12.0, 0.0),
        f1: axis(rows, 160.0, 0.0),
    };
    let p = TilePyramid2D::build(&s.data, rows, cols).unwrap();
    let mut seen = Vec::new();
    for zoom in [1.0, 0.7, 0.5, 0.3, 0.25, 0.2, 0.1, 0.01] {
        let mut cfg = config(&s, 1.0, 4);
        (cfg.f2_min_ppm, cfg.f2_max_ppm) = (4.0, 4.0 + 12.0 * zoom);
        (cfg.f1_min_ppm, cfg.f1_max_ppm) = (0.0, 160.0 * zoom);
        if zoom == 1.0 {
            (cfg.f2_min_ppm, cfg.f2_max_ppm) = (0.0, 12.0);
        }
        let (_, stats) = p.extract_contours(&s.data, &s.f2, &s.f1, &cfg).unwrap();
        assert!(stats.visible_nodes_f1 <= MAX_VIEW_NODES, "{stats:?}");
        assert!(stats.visible_nodes_f2 <= MAX_VIEW_NODES, "{stats:?}");
        if zoom == 1.0 {
            assert_eq!((stats.visible_nodes_f1, stats.visible_nodes_f2), (512, 512));
        }
        assert_eq!(stats.tiles_skipped, stats.tiles_in_view);
        seen.push(stats.mip_level);
    }
    assert_eq!(seen.first(), Some(&3));
    assert_eq!(seen.last(), Some(&0));
    assert!(seen.windows(2).all(|w| w[0] >= w[1]), "{seen:?}");
}

#[test]
fn single_sample_peaks_survive_the_coarsest_level() {
    let (rows, cols) = (2048, 4096);
    let mut data = vec![0.0; rows * cols];
    // Different phases within the 4 x 8 pooling block, one next to a tile seam.
    let spikes = [(700, 1003, 50.0), (257, 513, 50.0), (1403, 3006, -50.0)];
    for (r, c, v) in spikes {
        data[r * cols + c] = v;
    }
    let s = index_grid(rows, cols, data);
    let (frame, stats) = s.contours(&config(&s, 5.0, 1));
    assert_eq!((stats.decimation_f1, stats.decimation_f2), (4, 8));
    assert_eq!(closed_loop_areas(&frame.levels[0].segments).len(), 2);
    assert_eq!(closed_loop_areas(&frame.levels[1].segments).len(), 1);
    for (r, c, v) in spikes {
        let level = &frame.levels[usize::from(v < 0.0)];
        let near = vertices(&level.segments)
            .filter(|(x, y)| (x - c as f64).abs() <= 12.0 && (y - r as f64).abs() <= 6.0)
            .count();
        assert_eq!(near, 8, "spike at row {r}, column {c}");
    }
}

// ---------------------------------------------------------------------------
// Contour geometry
// ---------------------------------------------------------------------------

#[test]
fn gaussian_contours_are_closed_ellipses_of_the_analytic_size() {
    // Peak centred on the corner shared by four tiles, with F2 descending and F1 ascending.
    let f2 = axis(256, 8.0, 5.45);
    let f1 = axis(200, 20.0, 39.9);
    let p = Gauss {
        f2: f2[64] + 0.003,
        f1: f1[64] + 0.021,
        sigma_f2: 0.12,
        sigma_f1: 0.8,
        height: 1000.0,
    };
    let s = synth(f1, f2, &[p], 0.0);
    let cfg = ContourConfig2D {
        level_factor: 1.4,
        ..config(&s, 50.0, 8)
    };
    let (frame, stats) = s.contours(&cfg);
    assert_eq!(stats.mip_level, 0);
    assert_eq!(frame.levels.len(), 16);
    for (k, level) in frame.levels[..8].iter().enumerate() {
        assert!(level.is_positive);
        let expected = 50.0 * 1.4_f64.powi(k as i32);
        assert!((level.level_value / expected - 1.0).abs() < 1e-6);
        // exp(-(u^2 + v^2) / 2) = level / height is a circle in units of sigma.
        let radius = (2.0 * (p.height / level.level_value).ln()).sqrt();
        for (x, y) in vertices(&level.segments) {
            let r = ((x - p.f2) / p.sigma_f2).hypot((y - p.f1) / p.sigma_f1);
            assert!(
                (r - radius).abs() < 0.004 * radius,
                "level {k}: {r} vs {radius}"
            );
        }
        let areas = closed_loop_areas(&level.segments);
        let ellipse = std::f64::consts::PI * radius * radius * p.sigma_f2 * p.sigma_f1;
        assert_eq!(areas.len(), 1, "level {k}");
        assert!(
            (areas[0] / ellipse - 1.0).abs() < 0.01,
            "level {k}: {} vs {ellipse}",
            areas[0]
        );
    }
    // No negative signal: the negative levels exist but are empty.
    assert!(
        frame.levels[8..]
            .iter()
            .all(|l| !l.is_positive && l.segments.is_empty())
    );
}

#[test]
fn linear_ramp_is_contoured_exactly() {
    let (rows, cols) = (90, 130);
    let plane = |x: f64, y: f64| 0.3 * x + 0.7 * y;
    let data = (0..rows * cols)
        .map(|i| plane((i % cols) as f64, (i / cols) as f64))
        .collect();
    let s = index_grid(rows, cols, data);
    let (frame, _) = s.contours(&config(&s, 11.0, 5));
    for level in frame.levels.iter().filter(|l| l.is_positive) {
        assert!(!level.segments.is_empty());
        for (x, y) in vertices(&level.segments) {
            assert!((plane(x, y) - level.level_value).abs() < 1e-4);
        }
    }
}

#[test]
fn saddles_follow_the_bilinear_surface() {
    // Corners in row-major order: [tl, tr, bl, br]. `cut` lists the corners each segment isolates.
    let cases = [
        // Saddle 5.0 is above the level: the high corners join.
        ([10.0, 0.0, 0.0, 10.0], [(1, 0), (0, 1)]),
        // Saddle 0.909 is below the level although the corner mean (2.5) is above it.
        ([10.0, -1.0, 0.0, 1.1], [(0, 0), (1, 1)]),
        // The same two surfaces mirrored left to right.
        ([0.0, 10.0, 10.0, 0.0], [(0, 0), (1, 1)]),
        ([-1.0, 10.0, 1.1, 0.0], [(1, 0), (0, 1)]),
    ];
    for (corners, cut) in cases {
        for sign in [1.0, -1.0] {
            let s = index_grid(2, 2, corners.iter().map(|v| sign * v).collect());
            let (frame, _) = s.contours(&config(&s, 1.0, 1));
            let level = &frame.levels[usize::from(sign < 0.0)];
            assert_eq!(level.segments.len(), 2, "{corners:?}");
            for (cx, cy) in cut {
                let isolates = |s: &[f32; 4]| {
                    // One endpoint on the corner's column edge, the other on its row edge.
                    let on = |x: f32, y: f32| (x == cx as f32, y == cy as f32);
                    let ends = [on(s[0], s[1]), on(s[2], s[3])];
                    ends.contains(&(true, false)) && ends.contains(&(false, true))
                };
                assert!(
                    level.segments.iter().any(isolates),
                    "{corners:?} corner {cx},{cy}"
                );
            }
        }
    }
}

#[test]
fn dense_noise_matches_the_brute_force_marcher() {
    // Contouring below the noise exercises every case, saddles included, in every tile.
    let s = synth(axis(150, 5.0, 1.0), axis(201, 1.0, 9.0), &[], 1.0);
    let cfg = ContourConfig2D {
        level_factor: 1.7,
        ..config(&s, 0.2, 5)
    };
    let (frame, stats) = s.contours(&cfg);
    assert_eq!(stats.tiles_skipped, 0);
    assert_eq!(frame.levels.len(), 10);
    assert_matches_brute_force(&s, &frame);
}

#[test]
fn negated_data_swaps_the_positive_and_negative_levels() {
    let s = three_peaks(700, 1100, 1.0);
    let cfg = config(&s, 4.0, 6);
    let (frame, stats) = s.contours(&cfg);
    assert_eq!(stats.mip_level, 2);
    let flipped = Spectrum {
        data: s.data.iter().map(|v| -v).collect(),
        f2: s.f2.clone(),
        f1: s.f1.clone(),
        ..s
    };
    let (mirror, _) = flipped.contours(&cfg);
    for k in 0..6 {
        assert!(!frame.levels[k].segments.is_empty());
        assert_eq!(frame.levels[k].segments, mirror.levels[k + 6].segments);
        assert_eq!(frame.levels[k + 6].segments, mirror.levels[k].segments);
        assert_eq!(
            frame.levels[k].level_value,
            -mirror.levels[k + 6].level_value
        );
    }

    let (positive_only, _) = flipped.contours(&ContourConfig2D {
        include_negative: false,
        ..cfg
    });
    assert_eq!(positive_only.levels, mirror.levels[..6]);
}

#[test]
fn viewport_clips_segments_and_leaves_interior_ones_untouched() {
    let s = three_peaks(400, 500, 0.5);
    let full = config(&s, 3.0, 6);
    let (whole, _) = s.contours(&full);
    // Cuts through the negative peak at (5.501, 5.013).
    let window = ContourConfig2D {
        f2_min_ppm: 5.512,
        f2_max_ppm: 7.9,
        f1_min_ppm: 1.5,
        f1_max_ppm: 5.02,
        ..full.clone()
    };
    let (zoomed, _) = s.contours(&window);
    let bounds = (zoomed.f2_min, zoomed.f2_max, zoomed.f1_min, zoomed.f1_max);
    assert_eq!(bounds, (5.512, 7.9, 1.5, 5.02));
    let inside = |x: f32, y: f32| x >= bounds.0 && x <= bounds.1 && y >= bounds.2 && y <= bounds.3;
    let length = |s: &[f32; 4]| f64::from(s[2] - s[0]).hypot(f64::from(s[3] - s[1]));
    // Share of a segment inside the window, by sampling along it.
    let share = |s: &[f32; 4]| {
        let at = |t: f32| inside(s[0] + t * (s[2] - s[0]), s[1] + t * (s[3] - s[1]));
        (0..1000).filter(|&i| at((i as f32 + 0.5) / 1000.0)).count() as f64 / 1000.0
    };
    let (mut expected_length, mut clipped_length) = (0.0, 0.0);
    let (mut kept, mut cut) = (0, 0);
    for (all, part) in whole.levels.iter().zip(&zoomed.levels) {
        assert!(
            part.segments
                .iter()
                .all(|s| inside(s[0], s[1]) && inside(s[2], s[3]))
        );
        clipped_length += part.segments.iter().map(length).sum::<f64>();
        let interior: Vec<_> = all
            .segments
            .iter()
            .copied()
            .filter(|s| inside(s[0], s[1]) && inside(s[2], s[3]))
            .collect();
        let part = canonical(&part.segments);
        for segment in canonical(&interior) {
            assert!(part.binary_search(&segment).is_ok());
        }
        expected_length += all
            .segments
            .iter()
            .map(|s| share(s) * length(s))
            .sum::<f64>();
        kept += interior.len();
        cut += part.len() - interior.len();
    }
    assert!(kept > 100 && cut > 0, "{kept} kept, {cut} cut");
    assert!((clipped_length / expected_length - 1.0).abs() < 1e-4);

    let swapped = ContourConfig2D {
        f2_min_ppm: window.f2_max_ppm,
        f2_max_ppm: window.f2_min_ppm,
        f1_min_ppm: window.f1_max_ppm,
        f1_max_ppm: window.f1_min_ppm,
        ..window
    };
    assert_eq!(s.contours(&swapped).0, zoomed);

    for (lo, hi) in [(-9.0, -8.0), (11.0, 12.0)] {
        let off = ContourConfig2D {
            f2_min_ppm: lo,
            f2_max_ppm: hi,
            ..full.clone()
        };
        let (frame, stats) = s.contours(&off);
        assert_eq!((frame.total_segments(), stats.tiles_in_view), (0, 0));
        assert_eq!(frame.levels.len(), 12);
    }
}

#[test]
fn one_shot_and_pyramid_paths_agree_at_every_level() {
    let s = three_peaks(1025, 4000, 1.0);
    let p = TilePyramid2D::build(&s.data, s.rows, s.cols).unwrap();
    let mut mips = Vec::new();
    for half_width in [5.0, 2.4, 1.2, 0.5] {
        let cfg = ContourConfig2D {
            f2_min_ppm: 5.0 - half_width,
            f2_max_ppm: 5.0 + half_width,
            f1_min_ppm: 5.0 - half_width,
            f1_max_ppm: 5.0 + half_width,
            ..config(&s, 4.0, 8)
        };
        let (frame, stats) = p.extract_contours(&s.data, &s.f2, &s.f1, &cfg).unwrap();
        assert_eq!(s.one_shot(&cfg).unwrap(), frame);
        assert!(frame.total_segments() > 0);
        mips.push(stats.mip_level);
    }
    assert_eq!(mips, [3, 2, 1, 0]);
}

#[test]
fn segment_budget_drops_the_lowest_levels_whole() {
    let s = three_peaks(300, 300, 1.0);
    let unlimited = config(&s, 1.0, 12);
    let (all, stats) = s.contours(&unlimited);
    assert_eq!((stats.levels_dropped, stats.truncated), (0, false));
    let per_index = |k: usize| all.levels[k].segments.len() + all.levels[k + 12].segments.len();
    let total: usize = (0..12).map(per_index).sum();

    for budget in [total, total - 1, total / 2, total / 10, 400] {
        // Reference: drop from the bottom until the rest fits.
        let mut floor = 0;
        while (floor..12).map(per_index).sum::<usize>() > budget {
            floor += 1;
        }
        let (frame, stats) = s.contours(&ContourConfig2D {
            max_segments: budget,
            ..unlimited.clone()
        });
        assert_eq!(
            (stats.levels_dropped, stats.truncated),
            (floor, false),
            "budget {budget}"
        );
        assert!(frame.total_segments() > 0);
        assert_eq!(frame.levels[..12 - floor], all.levels[floor..12]);
        assert_eq!(frame.levels[12 - floor..], all.levels[12 + floor..]);
    }

    // A single level that cannot fit is cut short rather than lost.
    let one = ContourConfig2D {
        num_levels: 1,
        max_segments: 100,
        ..unlimited.clone()
    };
    let (frame, stats) = s.contours(&one);
    assert_eq!((stats.levels_dropped, stats.truncated), (0, true));
    assert_eq!((frame.levels.len(), frame.total_segments()), (2, 100));

    let (frame, _) = s.contours(&ContourConfig2D {
        max_segments: 0,
        ..unlimited
    });
    assert_eq!(frame.total_segments(), 0);
}

#[test]
fn level_count_is_capped() {
    let s = three_peaks(100, 100, 0.0);
    let (frame, _) = s.contours(&config(&s, 1.0, 500));
    assert_eq!(frame.levels.len(), 2 * MAX_CONTOUR_LEVELS);
    assert!(decode_nmr2(&encode_nmr2(&frame).unwrap()).is_ok());
    assert!(s.contours(&config(&s, 1.0, 0)).0.levels.is_empty());
}

fn assert_rejects<T: std::fmt::Debug>(result: Result<T, NmrDspError>, expected: &str) {
    match result {
        Err(NmrDspError::InvalidParameter { param, .. }) => assert_eq!(param, expected),
        other => panic!("expected {expected} to be rejected, got {other:?}"),
    }
}

#[test]
fn malformed_input_is_rejected() {
    let s = three_peaks(40, 50, 0.0);
    let good = config(&s, 1.0, 4);
    assert!(s.one_shot(&good).is_ok());

    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e-60] {
        assert_rejects(
            s.one_shot(&ContourConfig2D {
                base_level: bad,
                ..good.clone()
            }),
            "base_level",
        );
    }
    for bad in [1.0, 0.5, f64::NAN, f64::INFINITY, 1.0 + 1e-12] {
        assert_rejects(
            s.one_shot(&ContourConfig2D {
                level_factor: bad,
                ..good.clone()
            }),
            "level_factor",
        );
    }
    assert_rejects(
        s.one_shot(&ContourConfig2D {
            f1_max_ppm: f64::NAN,
            ..good.clone()
        }),
        "f1_viewport",
    );

    let run = |data: &[f64], rows, cols, f2: &[f64], f1: &[f64]| {
        extract_contours_2d(data, rows, cols, f2, f1, &good)
    };
    assert!(matches!(
        run(&[], 0, 0, &[], &[]),
        Err(NmrDspError::EmptyInput { .. })
    ));
    assert_rejects(run(&s.data, 40, 49, &s.f2, &s.f1), "data");
    assert_rejects(run(&s.data, usize::MAX, 50, &s.f2, &s.f1), "data");
    assert_rejects(run(&s.data, 40, 50, &s.f2[1..], &s.f1), "f2_ppm_axis");
    let mut repeated = s.f1.clone();
    repeated[7] = repeated[6];
    assert_rejects(run(&s.data, 40, 50, &s.f2, &repeated), "f1_ppm_axis");
    for bad in [f64::NAN, f64::INFINITY] {
        let mut data = s.data.clone();
        data[123] = bad;
        assert_rejects(run(&data, 40, 50, &s.f2, &s.f1), "data");
        assert_rejects(TilePyramid2D::build(&data, 40, 50), "data");
    }

    // A single row or column has no cells to contour.
    let line = index_grid(1, 9, vec![5.0; 9]);
    assert_eq!(line.contours(&config(&line, 1.0, 2)).0.total_segments(), 0);
}

// ---------------------------------------------------------------------------
// NMR2 codec
// ---------------------------------------------------------------------------

fn wire_frame() -> ContourFrame2D {
    let s = three_peaks(256, 256, 0.0);
    let (frame, _) = s.contours(&config(&s, 20.0, 3));
    assert!(frame.levels.iter().all(|l| !l.segments.is_empty()));
    frame
}

#[test]
fn nmr2_layout_matches_the_documented_offsets() {
    let frame = ContourFrame2D {
        f2_min: 1.5,
        f2_max: 9.25,
        f1_min: -2.0,
        f1_max: 160.0,
        levels: vec![
            ContourLevelSegments {
                is_positive: true,
                level_value: 5.0,
                segments: vec![[1.0, 2.0, 3.0, 4.0], [5.0, 6.0, 7.0, 8.0]],
            },
            ContourLevelSegments {
                is_positive: false,
                level_value: -5.0,
                segments: vec![[9.0, 10.0, 11.0, 12.0]],
            },
        ],
    };
    let mut expected = b"NMR2\x01\x00\x01\x00".to_vec();
    for v in [1.5_f32, 9.25, -2.0, 160.0] {
        expected.extend(v.to_le_bytes());
    }
    expected.extend([2, 0, 0, 0, 3, 0, 0, 0]);
    expected.extend(5.0_f32.to_le_bytes());
    expected.extend([1, 0, 0, 0, 2, 0, 0, 0]);
    expected.extend((-5.0_f32).to_le_bytes());
    expected.extend([0xFF, 0, 0, 0, 1, 0, 0, 0]);
    for v in 1..=12_u8 {
        expected.extend(f32::from(v).to_le_bytes());
    }
    let bytes = encode_nmr2(&frame).unwrap();
    assert_eq!(bytes, expected);
    assert_eq!(
        bytes.len(),
        NMR2_HEADER_BYTES + 2 * NMR2_LEVEL_BYTES + 3 * NMR2_SEGMENT_BYTES
    );
    assert_eq!((NMR2_HEADER_BYTES + 2 * NMR2_LEVEL_BYTES) % 4, 0);
}

#[test]
fn nmr2_round_trip_is_bit_exact() {
    let s = three_peaks(1024, 1024, 1.0);
    for include_negative in [true, false] {
        let cfg = ContourConfig2D {
            include_negative,
            ..config(&s, 3.7, 9)
        };
        let (frame, _) = s.contours(&cfg);
        let bytes = encode_nmr2(&frame).unwrap();
        assert_eq!(bytes[6], u8::from(include_negative));
        let decoded = decode_nmr2(&bytes).unwrap();
        assert_eq!(decoded, frame);
        assert_eq!(encode_nmr2(&decoded).unwrap(), bytes);
    }
    let empty = ContourFrame2D {
        f2_min: 0.0,
        f2_max: 0.0,
        f1_min: 0.0,
        f1_max: 0.0,
        levels: vec![],
    };
    let bytes = encode_nmr2(&empty).unwrap();
    assert_eq!(bytes.len(), NMR2_HEADER_BYTES);
    assert_eq!(decode_nmr2(&bytes).unwrap(), empty);
}

#[test]
fn nmr2_decoder_rejects_corrupt_buffers() {
    let good = encode_nmr2(&wire_frame()).unwrap();
    let first_segment = NMR2_HEADER_BYTES + 6 * NMR2_LEVEL_BYTES;
    for len in 0..good.len() {
        assert_rejects(decode_nmr2(&good[..len]), "nmr2_length");
    }
    let mut trailing = good.clone();
    trailing.push(0);
    assert_rejects(decode_nmr2(&trailing), "nmr2_length");

    let nan = f32::NAN.to_le_bytes();
    let huge = u32::MAX.to_le_bytes();
    let patches: [(usize, &[u8], &str); 14] = [
        (0, b"1RMN", "nmr2_magic"),
        (4, &[2, 0], "nmr2_version"),
        (6, &[3, 0], "nmr2_flags"),
        (6, &[0, 0], "nmr2_flags"),
        (8, &nan, "nmr2_bounds"),
        (8, &100.0_f32.to_le_bytes(), "nmr2_bounds"),
        (24, &huge, "nmr2_level_count"),
        (24, &[49, 0, 0, 0], "nmr2_level_count"),
        (28, &huge, "nmr2_length"),
        (32, &nan, "nmr2_level"),
        (36, &[0], "nmr2_level"),
        (37, &[1], "nmr2_level"),
        (40, &huge, "nmr2_total_segments"),
        (first_segment, &nan, "nmr2_segment"),
    ];
    for (at, bytes, param) in patches {
        let mut bad = good.clone();
        bad[at..at + bytes.len()].copy_from_slice(bytes);
        assert_rejects(decode_nmr2(&bad), param);
    }

    // Any single corrupt byte must be rejected or decode to a frame that re-encodes to itself.
    for at in 0..first_segment + 64 {
        for bit in 0..8 {
            let mut bad = good.clone();
            bad[at] ^= 1 << bit;
            if let Ok(frame) = decode_nmr2(&bad) {
                assert_eq!(encode_nmr2(&frame).unwrap(), bad, "byte {at} bit {bit}");
            }
        }
    }
}

#[test]
fn nmr2_encoder_refuses_what_the_decoder_would_reject() {
    let good = wire_frame();
    let mut bad = good.clone();
    bad.levels[0].segments[0][2] = f32::NAN;
    assert_rejects(encode_nmr2(&bad), "nmr2_segment");
    let mut bad = good.clone();
    bad.levels[0].is_positive = false;
    assert_rejects(encode_nmr2(&bad), "nmr2_level");
    let mut bad = good.clone();
    bad.f1_max = f32::INFINITY;
    assert_rejects(encode_nmr2(&bad), "nmr2_bounds");
    let mut bad = good;
    bad.levels = vec![bad.levels[0].clone(); NMR2_MAX_LEVELS + 1];
    assert_rejects(encode_nmr2(&bad), "nmr2_level_count");
}

// ---------------------------------------------------------------------------
// Cross-peak picker
// ---------------------------------------------------------------------------

fn pick_config() -> CrossPeakConfig2D {
    CrossPeakConfig2D {
        noise_sigma: 0.1,
        min_snr: 10.0,
        include_negative: true,
        exclude_diagonal_ppm: None,
        max_peaks: 100,
    }
}

#[test]
fn cross_peaks_are_located_below_the_digital_resolution() {
    // 0.0098 x 0.0196 ppm per point; centres at assorted sub-sample phases.
    let g = |f2, f1, height| Gauss {
        f2,
        f1,
        sigma_f2: 0.025,
        sigma_f1: 0.05,
        height,
    };
    let truth = [
        g(7.3131, 2.1273, 100.0),
        g(5.5017, 5.0134, -80.0),
        g(3.0713, 8.2191, 60.0),
        g(1.2362, 1.9418, -40.0),
        g(8.8888, 6.6666, 20.0),
    ];
    for flip in [false, true] {
        let ends = if flip { (0.0, 10.0) } else { (10.0, 0.0) };
        let s = synth(
            axis(512, ends.0, ends.1),
            axis(1024, ends.0, ends.1),
            &truth,
            0.0,
        );
        let peaks = s.picks(&pick_config());
        assert_eq!(peaks.len(), truth.len());
        for (peak, t) in peaks.iter().zip(&truth) {
            assert!((peak.f2_ppm - t.f2).abs() < 0.0005, "{peak:?} vs {t:?}");
            assert!((peak.f1_ppm - t.f1).abs() < 0.0005, "{peak:?} vs {t:?}");
            assert!(
                (peak.intensity / t.height - 1.0).abs() < 0.01,
                "{peak:?} vs {t:?}"
            );
            assert!((peak.snr - peak.intensity.abs() / 0.1).abs() < 1e-9);
            let volume = 2.0 * std::f64::consts::PI * t.sigma_f2 * t.sigma_f1 * t.height;
            assert!(
                (peak.volume / volume - 1.0).abs() < 0.03,
                "{} vs {volume}",
                peak.volume
            );
            assert_eq!(
                peak.intensity,
                peak.intensity
                    .abs()
                    .copysign(s.data[peak.row_f1 * 1024 + peak.col_f2])
            );
        }
    }
}

#[test]
fn cross_peaks_stay_accurate_in_noise() {
    let s = three_peaks(512, 1024, 0.5);
    let cfg = CrossPeakConfig2D {
        noise_sigma: 0.5,
        min_snr: 8.0,
        ..pick_config()
    };
    let peaks = s.picks(&cfg);
    let truth = [
        (7.313, 2.127, 100.0),
        (5.501, 5.013, -80.0),
        (3.071, 8.219, 60.0),
    ];
    assert_eq!(peaks.len(), truth.len(), "{peaks:?}");
    for (peak, (f2, f1, height)) in peaks.iter().zip(truth) {
        assert!(
            (peak.intensity - height).abs() < 4.0 * cfg.noise_sigma,
            "{peak:?}"
        );
        assert!((peak.f2_ppm - f2).abs() < 0.005, "{peak:?}");
        assert!((peak.f1_ppm - f1).abs() < 0.005, "{peak:?}");
    }
}

#[test]
fn picker_filters_apply_before_the_peak_cap() {
    let g = |f2, f1, height| Gauss {
        f2,
        f1,
        sigma_f2: 0.05,
        sigma_f1: 0.05,
        height,
    };
    // Homonuclear layout: two strong diagonal peaks and a weaker symmetric cross-peak pair.
    let s = synth(
        axis(512, 10.0, 0.0),
        axis(512, 10.0, 0.0),
        &[
            g(7.0, 7.0, 900.0),
            g(3.0, 3.04, 800.0),
            g(7.0, 3.0, 50.0),
            g(3.0, 7.0, -40.0),
        ],
        0.0,
    );
    let heights = |cfg: &CrossPeakConfig2D| -> Vec<i32> {
        // Nearest true height; interpolation is within 1% of it.
        let nominal = |v: f64| {
            [900, 800, 50, -40]
                .into_iter()
                .find(|&h| (v / f64::from(h) - 1.0).abs() < 0.01)
        };
        s.picks(cfg)
            .iter()
            .map(|p| nominal(p.intensity).unwrap())
            .collect()
    };
    let all = pick_config();
    assert_eq!(heights(&all), [900, 800, 50, -40]);
    assert_eq!(
        heights(&CrossPeakConfig2D {
            max_peaks: 2,
            ..all.clone()
        }),
        [900, 800]
    );
    assert_eq!(
        heights(&CrossPeakConfig2D {
            max_peaks: 0,
            ..all.clone()
        }),
        [0; 0]
    );
    let off_diagonal = CrossPeakConfig2D {
        exclude_diagonal_ppm: Some(0.2),
        ..all.clone()
    };
    assert_eq!(heights(&off_diagonal), [50, -40]);
    assert_eq!(
        heights(&CrossPeakConfig2D {
            max_peaks: 1,
            ..off_diagonal
        }),
        [50]
    );
    // 0.04 ppm off the diagonal survives a narrower band.
    assert_eq!(
        heights(&CrossPeakConfig2D {
            exclude_diagonal_ppm: Some(0.02),
            ..all.clone()
        }),
        [800, 50, -40]
    );
    assert_eq!(
        heights(&CrossPeakConfig2D {
            include_negative: false,
            ..all.clone()
        }),
        [900, 800, 50]
    );
    assert_eq!(
        heights(&CrossPeakConfig2D {
            min_snr: 450.0,
            ..all.clone()
        }),
        [900, 800, 50]
    );

    let run = |cfg: CrossPeakConfig2D| pick_cross_peaks_2d(&s.data, 512, 512, &s.f2, &s.f1, &cfg);
    assert_rejects(
        run(CrossPeakConfig2D {
            noise_sigma: 0.0,
            ..all.clone()
        }),
        "noise_sigma",
    );
    assert_rejects(
        run(CrossPeakConfig2D {
            min_snr: f64::NAN,
            ..all.clone()
        }),
        "min_snr",
    );
    assert_rejects(
        run(CrossPeakConfig2D {
            exclude_diagonal_ppm: Some(-1.0),
            ..all
        }),
        "exclude_diagonal_ppm",
    );
}

#[test]
fn peak_midway_between_samples_is_picked_once() {
    let mut data = vec![0.0; 8 * 8];
    for (r, c) in [(3, 4), (3, 5), (4, 4), (4, 5)] {
        data[r * 8 + c] = 10.0;
    }
    let peaks = index_grid(8, 8, data).picks(&pick_config());
    assert_eq!(peaks.len(), 1);
    assert_eq!((peaks[0].f2_ppm, peaks[0].f1_ppm), (4.5, 3.5));
    // Neither a constant plane nor a matrix without interior samples has peaks.
    assert!(
        index_grid(8, 8, vec![10.0; 64])
            .picks(&pick_config())
            .is_empty()
    );
    assert!(
        index_grid(2, 8, vec![10.0; 16])
            .picks(&pick_config())
            .is_empty()
    );
}

// ---------------------------------------------------------------------------
// Latency
// ---------------------------------------------------------------------------

/// Fastest of several runs: other processes can only add time.
fn best_of<T>(runs: usize, mut f: impl FnMut() -> T) -> Duration {
    (0..runs)
        .map(|_| {
            let start = Instant::now();
            black_box(f());
            start.elapsed()
        })
        .min()
        .unwrap()
}

/// `count` peaks of either sign scattered over a 12 x 160 ppm spectrum with unit noise.
fn crowded(rows: usize, cols: usize, count: usize) -> Spectrum {
    let mut rng = Rng(42);
    let peaks: Vec<Gauss> = (0..count)
        .map(|i| Gauss {
            f2: 0.5 + 11.0 * rng.unit(),
            f1: 5.0 + 150.0 * rng.unit(),
            sigma_f2: 0.02,
            sigma_f1: 0.6,
            height: (20.0 + 480.0 * rng.unit()) * if i % 3 == 0 { -1.0 } else { 1.0 },
        })
        .collect();
    synth(axis(rows, 160.0, 0.0), axis(cols, 12.0, 0.0), &peaks, 1.0)
}

#[test]
fn contours_of_a_1024_x_512_matrix_take_under_15_ms() {
    let s = crowded(512, 1024, 60);
    let cfg = ContourConfig2D::full_view(1.0, &s.f2, &s.f1);
    let pyramid = TilePyramid2D::build(&s.data, s.rows, s.cols).unwrap();
    let (frame, stats) = pyramid
        .extract_contours(&s.data, &s.f2, &s.f1, &cfg)
        .unwrap();
    assert!(frame.total_segments() > 2_000);

    let build = best_of(15, || {
        TilePyramid2D::build(&s.data, s.rows, s.cols).unwrap()
    });
    let redraw = best_of(15, || {
        pyramid
            .extract_contours(&s.data, &s.f2, &s.f1, &cfg)
            .unwrap()
    });
    let one_shot = best_of(15, || s.one_shot(&cfg).unwrap());
    let encode = best_of(15, || encode_nmr2(&frame).unwrap());
    let picks = best_of(5, || {
        s.picks(&CrossPeakConfig2D {
            noise_sigma: 1.0,
            ..pick_config()
        })
    });
    println!(
        "1024 x 512, {} segments, {}/{} tiles skipped: build {build:?}, redraw {redraw:?}, \
         one-shot {one_shot:?}, encode {encode:?}, picks {picks:?}",
        frame.total_segments(),
        stats.tiles_skipped,
        stats.tiles_in_view,
    );
    assert!(redraw < Duration::from_millis(15), "redraw took {redraw:?}");
    // Unoptimized, the one-shot path also rebuilds a mip level per call and lands too close to the
    // limit to assert on slower machines.
    if !cfg!(debug_assertions) {
        assert!(
            one_shot < Duration::from_millis(15),
            "one-shot took {one_shot:?}"
        );
    }
}

#[test]
fn redraws_of_a_4096_x_2048_matrix_are_interactive() {
    let s = crowded(2048, 4096, 150);
    let pyramid = TilePyramid2D::build(&s.data, s.rows, s.cols).unwrap();
    let build = best_of(3, || TilePyramid2D::build(&s.data, s.rows, s.cols).unwrap());
    println!(
        "4096 x 2048: build {build:?}, pyramid {} bytes",
        pyramid.estimated_bytes()
    );
    let tallest = (0..s.data.len())
        .max_by(|&a, &b| s.data[a].total_cmp(&s.data[b]))
        .unwrap();
    let (f2, f1) = (s.f2[tallest % s.cols], s.f1[tallest / s.cols]);
    for zoom in [1.0, 0.5, 0.2, 0.05] {
        let mut cfg = ContourConfig2D::full_view(1.0, &s.f2, &s.f1);
        if zoom < 1.0 {
            (cfg.f2_min_ppm, cfg.f2_max_ppm) = (f2 - 6.0 * zoom, f2 + 6.0 * zoom);
            (cfg.f1_min_ppm, cfg.f1_max_ppm) = (f1 - 80.0 * zoom, f1 + 80.0 * zoom);
        }
        let draw = || {
            pyramid
                .extract_contours(&s.data, &s.f2, &s.f1, &cfg)
                .unwrap()
        };
        let (frame, stats) = draw();
        assert!(frame.total_segments() > 0);
        let redraw = best_of(25, draw);
        println!(
            "  zoom {zoom}: {redraw:?}, {} segments, {stats:?}",
            frame.total_segments()
        );
        // The 2 ms target is for optimized builds.
        let limit = Duration::from_millis(if cfg!(debug_assertions) { 60 } else { 2 });
        assert!(redraw < limit, "zoom {zoom} took {redraw:?}");
    }
}

#[test]
fn red05_extreme_finite_saddles_edge_crossings_and_picker_plateau_guards() {
    // RED-05 P2-4: Opposite-sign extreme corners (|a - b| > f64::MAX) and saddles (> 1.34e154)
    // must interpolate accurately and pick the true bilinear saddle topology.
    let s_edge = index_grid(2, 2, vec![1e308, -1e308, 1e308, -1e308]);
    let (frame_edge, _) = s_edge.contours(&config(&s_edge, 1.0, 1));
    let segs = &frame_edge.levels[0].segments;
    assert_eq!(segs.len(), 1);
    assert!(
        (segs[0][0] - 0.5).abs() < 1e-4 && (segs[0][2] - 0.5).abs() < 1e-4,
        "extreme edge crossing snapped to corner instead of 0.5: {:?}",
        segs[0]
    );

    // Saddle case 5: tl = 1e200, br = 1e200, tr = -1e190, bl = -1e190 -> tl*br > tr*bl -> join tl/br.
    let s_saddle = index_grid(2, 2, vec![1e200, -1e190, -1e190, 1e200]);
    let (frame_s5, _) = s_saddle.contours(&config(&s_saddle, 1.0, 1));
    assert_eq!(frame_s5.levels[0].segments.len(), 2);
    assert!(frame_s5.levels[0].segments.iter().flatten().all(|v| v.is_finite()));

    // Saddle case 10: tr = 1e190, bl = 1e190, tl = -1e200, br = -1e200 -> tr*bl < tl*br -> split tr/bl.
    let s_saddle10 = index_grid(2, 2, vec![-1e200, 1e190, 1e190, -1e200]);
    let (frame_s10, _) = s_saddle10.contours(&config(&s_saddle10, 1.0, 1));
    assert_eq!(frame_s10.levels[0].segments.len(), 2);
    assert!(frame_s10.levels[0].segments.iter().flatten().all(|v| v.is_finite()));

    // RED-05 P2-5: Extreme finite peak + subnormal noise_sigma produces all-finite JSON-safe peak.
    let mut huge_data = vec![0.0; 5 * 5];
    huge_data[2 * 5 + 2] = 1e308;
    let s_huge = index_grid(5, 5, huge_data);
    let huge_peaks = s_huge.picks(&CrossPeakConfig2D {
        noise_sigma: 1e-310,
        min_snr: 1.0,
        include_negative: false,
        exclude_diagonal_ppm: None,
        max_peaks: 10,
    });
    assert_eq!(huge_peaks.len(), 1);
    assert!(huge_peaks[0].intensity.is_finite());
    assert!(huge_peaks[0].snr.is_finite());
    assert!(huge_peaks[0].volume.is_finite());
    let json = serde_json::to_string(&huge_peaks).expect("serialize extreme CrossPeak2D");
    let roundtrip: Vec<CrossPeak2D> = serde_json::from_str(&json).expect("deserialize CrossPeak2D");
    assert_eq!(roundtrip.len(), 1);

    // RED-05 P2-6: Flat shoulder [0, 10, 10, 20, 0] must NOT emit a false peak at 10;
    // U-shaped plateau must emit ONCE; bottom/right border flat top must be rejected.
    let mut shoulder = vec![0.0; 5 * 7];
    shoulder[2 * 7 + 2] = 10.0;
    shoulder[2 * 7 + 3] = 10.0;
    shoulder[2 * 7 + 4] = 20.0;
    let sh_peaks = index_grid(5, 7, shoulder).picks(&pick_config());
    assert_eq!(sh_peaks.len(), 1, "flat shoulder emitted bogus peak: {sh_peaks:?}");
    assert_eq!((sh_peaks[0].row_f1, sh_peaks[0].col_f2), (2, 4));

    let mut u_plateau = vec![0.0; 7 * 7];
    for (r, c) in [(2, 2), (3, 2), (4, 2), (4, 3), (4, 4), (3, 4), (2, 4)] {
        u_plateau[r * 7 + c] = 15.0;
    }
    let u_peaks = index_grid(7, 7, u_plateau).picks(&pick_config());
    assert_eq!(u_peaks.len(), 1, "U-shaped plateau must emit once: {u_peaks:?}");
    assert_eq!((u_peaks[0].row_f1, u_peaks[0].col_f2), (2, 2));

    let mut border_plateau = vec![0.0; 5 * 5];
    border_plateau[3 * 5 + 3] = 15.0;
    border_plateau[3 * 5 + 4] = 15.0;
    let bp_peaks = index_grid(5, 5, border_plateau).picks(&pick_config());
    assert!(bp_peaks.is_empty(), "border-touching plateau must be rejected: {bp_peaks:?}");
}
