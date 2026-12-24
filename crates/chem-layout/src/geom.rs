//! Small `f64` 2D geometry kernel used by the layout compiler (display space, y-down, `pt`).

use serde::{Deserialize, Serialize};

/// 2D vector / point in `pt` (display space: x right, y down).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Vec2 {
    pub x: f64,
    pub y: f64,
}

impl Vec2 {
    #[must_use]
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    #[must_use]
    #[allow(clippy::should_implement_trait)]
    pub fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y)
    }

    #[must_use]
    #[allow(clippy::should_implement_trait)]
    pub fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y)
    }

    #[must_use]
    pub fn scale(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s)
    }

    #[must_use]
    pub fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y
    }

    #[must_use]
    pub fn cross(self, o: Self) -> f64 {
        self.x * o.y - self.y * o.x
    }

    #[must_use]
    pub fn length(self) -> f64 {
        self.x.hypot(self.y)
    }

    #[must_use]
    pub fn normalized(self) -> Self {
        let len = self.length();
        if len > 1e-12 {
            self.scale(1.0 / len)
        } else {
            Self::new(0.0, 0.0)
        }
    }

    /// Left-hand normal in a y-down display frame (points "up" for a rightward vector).
    #[must_use]
    pub fn left_normal(self) -> Self {
        Self::new(self.y, -self.x)
    }

    #[must_use]
    pub fn lerp(self, o: Self, t: f64) -> Self {
        Self::new(self.x + (o.x - self.x) * t, self.y + (o.y - self.y) * t)
    }
}

/// Axis-aligned rectangle in `pt` (`f32`, as stored in the display list / wire format).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct RectF {
    pub min_x: f32,
    pub min_y: f32,
    pub max_x: f32,
    pub max_y: f32,
}

impl RectF {
    pub const ZERO: Self = Self {
        min_x: 0.0,
        min_y: 0.0,
        max_x: 0.0,
        max_y: 0.0,
    };

    #[must_use]
    pub const fn new(min_x: f32, min_y: f32, max_x: f32, max_y: f32) -> Self {
        Self {
            min_x,
            min_y,
            max_x,
            max_y,
        }
    }

    #[must_use]
    pub fn width(&self) -> f32 {
        self.max_x - self.min_x
    }

    #[must_use]
    pub fn height(&self) -> f32 {
        self.max_y - self.min_y
    }

    #[must_use]
    pub fn to_rect(self) -> Rect {
        Rect::new(
            f64::from(self.min_x),
            f64::from(self.min_y),
            f64::from(self.max_x),
            f64::from(self.max_y),
        )
    }
}

/// Axis-aligned rectangle in `pt` (`f64`, used for computation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rect {
    pub min_x: f64,
    pub min_y: f64,
    pub max_x: f64,
    pub max_y: f64,
}

impl Rect {
    #[must_use]
    pub const fn new(min_x: f64, min_y: f64, max_x: f64, max_y: f64) -> Self {
        Self {
            min_x,
            min_y,
            max_x,
            max_y,
        }
    }

    /// An "empty" rectangle that is the identity for [`Rect::union`].
    #[must_use]
    pub const fn empty() -> Self {
        Self::new(f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY)
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        !(self.min_x <= self.max_x && self.min_y <= self.max_y)
    }

    #[must_use]
    pub fn from_point(p: Vec2) -> Self {
        Self::new(p.x, p.y, p.x, p.y)
    }

    #[must_use]
    pub fn union(self, o: Self) -> Self {
        Self::new(
            self.min_x.min(o.min_x),
            self.min_y.min(o.min_y),
            self.max_x.max(o.max_x),
            self.max_y.max(o.max_y),
        )
    }

    #[must_use]
    pub fn include(self, p: Vec2) -> Self {
        self.union(Self::from_point(p))
    }

    #[must_use]
    pub fn inflate(self, d: f64) -> Self {
        Self::new(self.min_x - d, self.min_y - d, self.max_x + d, self.max_y + d)
    }

    #[must_use]
    pub fn translate(self, d: Vec2) -> Self {
        Self::new(self.min_x + d.x, self.min_y + d.y, self.max_x + d.x, self.max_y + d.y)
    }

    #[must_use]
    pub fn center(&self) -> Vec2 {
        Vec2::new((self.min_x + self.max_x) * 0.5, (self.min_y + self.max_y) * 0.5)
    }

    #[must_use]
    pub fn contains(&self, p: Vec2) -> bool {
        p.x >= self.min_x && p.x <= self.max_x && p.y >= self.min_y && p.y <= self.max_y
    }

    #[must_use]
    pub fn intersects(&self, o: &Self) -> bool {
        self.min_x <= o.max_x && o.min_x <= self.max_x && self.min_y <= o.max_y && o.min_y <= self.max_y
    }

    #[must_use]
    #[allow(clippy::cast_possible_truncation)]
    pub fn to_f32(self) -> RectF {
        RectF::new(
            self.min_x as f32,
            self.min_y as f32,
            self.max_x as f32,
            self.max_y as f32,
        )
    }

    /// Parametric overlap `[t_enter, t_exit]` (within `[0, 1]`) of segment `a -> b` with this
    /// rectangle (slab method). `None` when the segment misses the rectangle.
    #[must_use]
    pub fn segment_overlap(&self, a: Vec2, b: Vec2) -> Option<(f64, f64)> {
        let d = b.sub(a);
        let mut t0 = 0.0_f64;
        let mut t1 = 1.0_f64;
        for (p, dp, lo, hi) in [
            (a.x, d.x, self.min_x, self.max_x),
            (a.y, d.y, self.min_y, self.max_y),
        ] {
            if dp.abs() < 1e-12 {
                if p < lo || p > hi {
                    return None;
                }
            } else {
                let mut ta = (lo - p) / dp;
                let mut tb = (hi - p) / dp;
                if ta > tb {
                    std::mem::swap(&mut ta, &mut tb);
                }
                t0 = t0.max(ta);
                t1 = t1.min(tb);
                if t0 > t1 {
                    return None;
                }
            }
        }
        Some((t0, t1))
    }
}

/// Shortest distance from point `p` to segment `a -> b`.
#[must_use]
pub fn point_segment_distance(p: Vec2, a: Vec2, b: Vec2) -> f64 {
    let ab = b.sub(a);
    let len2 = ab.dot(ab);
    if len2 < 1e-24 {
        return p.sub(a).length();
    }
    let t = (p.sub(a).dot(ab) / len2).clamp(0.0, 1.0);
    p.sub(a.add(ab.scale(t))).length()
}

/// Proper intersection parameters `(s, t)` of segments `p0 -> p1` and `q0 -> q1`.
#[must_use]
pub fn segment_intersection(p0: Vec2, p1: Vec2, q0: Vec2, q1: Vec2) -> Option<(f64, f64)> {
    let r = p1.sub(p0);
    let s = q1.sub(q0);
    let denom = r.cross(s);
    if denom.abs() < 1e-12 {
        return None;
    }
    let qp = q0.sub(p0);
    let t = qp.cross(s) / denom;
    let u = qp.cross(r) / denom;
    ((0.0..=1.0).contains(&t) && (0.0..=1.0).contains(&u)).then_some((t, u))
}

/// Whether segments `a0 -> a1` and `b0 -> b1` intersect (including touching).
#[must_use]
pub fn segments_intersect(a0: Vec2, a1: Vec2, b0: Vec2, b1: Vec2) -> bool {
    segment_intersection(a0, a1, b0, b1).is_some()
}

/// Shortest Euclidean distance between two line segments `a0 -> a1` and `b0 -> b1`
/// (`0.0` when they intersect or touch).
#[must_use]
pub fn segment_segment_distance(a0: Vec2, a1: Vec2, b0: Vec2, b1: Vec2) -> f64 {
    if segments_intersect(a0, a1, b0, b1) {
        return 0.0;
    }
    point_segment_distance(a0, b0, b1)
        .min(point_segment_distance(a1, b0, b1))
        .min(point_segment_distance(b0, a0, a1))
        .min(point_segment_distance(b1, a0, a1))
}

/// Shortest Euclidean distance between segment `a -> b` and a closed polygon (`0.0` if
/// either endpoint lies inside the polygon or the segment intersects any edge).
#[must_use]
pub fn segment_distance_to_polygon(a: Vec2, b: Vec2, points: &[Vec2]) -> f64 {
    if points.is_empty() {
        return f64::INFINITY;
    }
    if point_in_polygon(a, points) || point_in_polygon(b, points) {
        return 0.0;
    }
    let n = points.len();
    let mut best = f64::INFINITY;
    for i in 0..n {
        let d = segment_segment_distance(a, b, points[i], points[(i + 1) % n]);
        if d == 0.0 {
            return 0.0;
        }
        best = best.min(d);
    }
    best
}

/// Shortest Euclidean distance between two axis-aligned rectangles (`0.0` when touching or overlapping).
#[must_use]
pub fn rect_distance(a: &Rect, b: &Rect) -> f64 {
    let dx = (a.min_x - b.max_x).max(b.min_x - a.max_x).max(0.0);
    let dy = (a.min_y - b.max_y).max(b.min_y - a.max_y).max(0.0);
    dx.hypot(dy)
}

/// Shortest distance between a segment and an axis-aligned rectangle (`0` when they touch).
#[must_use]
pub fn segment_rect_distance(a: Vec2, b: Vec2, r: &Rect) -> f64 {
    if r.segment_overlap(a, b).is_some() {
        return 0.0;
    }
    let corners = [
        Vec2::new(r.min_x, r.min_y),
        Vec2::new(r.max_x, r.min_y),
        Vec2::new(r.max_x, r.max_y),
        Vec2::new(r.min_x, r.max_y),
    ];
    let mut best = f64::INFINITY;
    for i in 0..4 {
        let c0 = corners[i];
        let c1 = corners[(i + 1) % 4];
        best = best
            .min(point_segment_distance(a, c0, c1))
            .min(point_segment_distance(b, c0, c1))
            .min(point_segment_distance(c0, a, b));
    }
    best
}

/// Whether a closed convex-or-concave polygon (as an edge loop) overlaps a rectangle.
#[must_use]
pub fn polygon_intersects_rect(points: &[Vec2], r: &Rect) -> bool {
    if points.is_empty() {
        return false;
    }
    if points.iter().any(|p| r.contains(*p)) {
        return true;
    }
    let n = points.len();
    for i in 0..n {
        if r.segment_overlap(points[i], points[(i + 1) % n]).is_some() {
            return true;
        }
    }
    // Rectangle fully inside the polygon: test the rectangle center (even-odd rule).
    point_in_polygon(r.center(), points)
}

/// Even-odd point-in-polygon test.
#[must_use]
pub fn point_in_polygon(p: Vec2, points: &[Vec2]) -> bool {
    let mut inside = false;
    let n = points.len();
    let mut j = n.wrapping_sub(1);
    for i in 0..n {
        let (pi, pj) = (points[i], points[j]);
        if ((pi.y > p.y) != (pj.y > p.y))
            && (p.x < (pj.x - pi.x) * (p.y - pi.y) / (pj.y - pi.y) + pi.x)
        {
            inside = !inside;
        }
        j = i;
    }
    inside
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slab_overlap_and_distance() {
        let r = Rect::new(0.0, 0.0, 2.0, 2.0);
        let (t0, t1) = r
            .segment_overlap(Vec2::new(-1.0, 1.0), Vec2::new(3.0, 1.0))
            .unwrap();
        assert!((t0 - 0.25).abs() < 1e-12 && (t1 - 0.75).abs() < 1e-12);
        assert!(r.segment_overlap(Vec2::new(-1.0, 3.0), Vec2::new(3.0, 3.0)).is_none());
        let d = segment_rect_distance(Vec2::new(-1.0, 3.0), Vec2::new(3.0, 3.0), &r);
        assert!((d - 1.0).abs() < 1e-12);
    }

    #[test]
    fn polygon_rect_overlap() {
        let tri = [Vec2::new(0.0, 0.0), Vec2::new(10.0, 0.0), Vec2::new(0.0, 10.0)];
        assert!(polygon_intersects_rect(&tri, &Rect::new(1.0, 1.0, 2.0, 2.0)));
        assert!(!polygon_intersects_rect(&tri, &Rect::new(8.0, 8.0, 9.0, 9.0)));
    }

    #[test]
    fn rect_distance_cases() {
        let a = Rect::new(0.0, 0.0, 4.0, 4.0);
        assert_eq!(rect_distance(&a, &Rect::new(2.0, 2.0, 6.0, 6.0)), 0.0);
        assert_eq!(rect_distance(&a, &Rect::new(4.0, 0.0, 8.0, 4.0)), 0.0);
        assert!((rect_distance(&a, &Rect::new(5.5, 1.0, 9.0, 3.0)) - 1.5).abs() < 1e-12);
        assert!((rect_distance(&a, &Rect::new(7.0, 8.0, 10.0, 10.0)) - 5.0).abs() < 1e-12);
    }

    #[test]
    fn segment_segment_and_polygon_distances() {
        assert_eq!(
            segment_segment_distance(
                Vec2::new(0.0, 0.0),
                Vec2::new(10.0, 10.0),
                Vec2::new(0.0, 10.0),
                Vec2::new(10.0, 0.0),
            ),
            0.0
        );
        assert!(
            (segment_segment_distance(
                Vec2::new(0.0, 0.0),
                Vec2::new(10.0, 0.0),
                Vec2::new(0.0, 3.0),
                Vec2::new(10.0, 3.0),
            ) - 3.0)
                .abs()
                < 1e-12
        );
        let sq = [
            Vec2::new(0.0, 0.0),
            Vec2::new(4.0, 0.0),
            Vec2::new(4.0, 4.0),
            Vec2::new(0.0, 4.0),
        ];
        assert_eq!(
            segment_distance_to_polygon(Vec2::new(-2.0, 2.0), Vec2::new(6.0, 2.0), &sq),
            0.0
        );
        assert_eq!(
            segment_distance_to_polygon(Vec2::new(1.0, 1.0), Vec2::new(2.0, 2.0), &sq),
            0.0
        );
        assert!(
            (segment_distance_to_polygon(Vec2::new(6.0, 0.0), Vec2::new(6.0, 4.0), &sq) - 2.0)
                .abs()
                < 1e-12
        );
    }
}
