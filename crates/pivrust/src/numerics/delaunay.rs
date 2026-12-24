//! 2-D Delaunay triangulation, piecewise-linear interpolation on it and nearest-neighbour search: the pieces of
//! `scipy.spatial.Delaunay`, `scipy.interpolate.LinearNDInterpolator` and `NearestNDInterpolator` (a k-d tree) that the
//! shear-integration field analysis uses.
//!
//! The triangulation comes from the `delaunator` crate (sweep hull with exact orientation tests; its in-circle test is
//! the plain determinant). For points in general position the Delaunay triangulation is unique, so it is the set of
//! triangles Qhull returns; where four points are (nearly) co-circular both are valid and may differ. The order of
//! triangles and of the vertices inside one triangle is not Qhull's.

use delaunator::{triangulate, Point};

/// SciPy's `eps` for the point-in-simplex test of `LinearNDInterpolator` (`100 * DBL_EPSILON`).
const SIMPLEX_EPS: f64 = 100.0 * f64::EPSILON;

/// No triangle: a query outside the triangulation, or the far side of a boundary edge.
pub const OUTSIDE: usize = usize::MAX;

pub struct Delaunay {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Vertex indices of every triangle.
    pub triangles: Vec<[usize; 3]>,
    /// `neighbors[t][k]` is the triangle across the side from vertex `k` to vertex `k + 1` of triangle `t`.
    pub neighbors: Vec<[usize; 3]>,
    /// Per triangle: the inverse of `[p0 - p2, p1 - p2]` (row-major 2 x 2) and `p2`; `None` for a degenerate triangle.
    transforms: Vec<Option<[f64; 6]>>,
}

impl Delaunay {
    /// The triangulation of the points; an error for fewer than three points or when they are collinear (Qhull raises
    /// `QhullError` there).
    pub fn new(x: &[f64], y: &[f64]) -> Result<Self, String> {
        let n = x.len();
        if n < 3 || y.len() != n {
            return Err("Delaunay needs at least three points".into());
        }
        if x.iter().chain(y).any(|v| !v.is_finite()) {
            return Err("Delaunay needs finite coordinates".into());
        }
        if is_flat(x, y) {
            return Err("the points are collinear to rounding".into());
        }
        let points: Vec<Point> = x.iter().zip(y).map(|(&a, &b)| Point { x: a, y: b }).collect();
        let tri = triangulate(&points);
        if tri.is_empty() {
            return Err("the points are collinear or too close together to triangulate".into());
        }
        let (triangles, neighbors) = without_boundary_slivers(x, y, &tri.triangles, &tri.halfedges);
        if triangles.is_empty() {
            return Err("the points are collinear to rounding".into());
        }
        let transforms = triangles.iter().map(|t| transform(x, y, t)).collect();
        Ok(Self { x: x.to_vec(), y: y.to_vec(), triangles, neighbors, transforms })
    }

    /// For every query point, the lowest-numbered triangle containing it (with SciPy's tolerance), or [`OUTSIDE`].
    ///
    /// The points are sorted into rows of equal `y` and every triangle visits only the part of each row that it crosses,
    /// so the cost follows the area the triangles cover and not their bounding boxes: streamline points give long thin
    /// triangles, whose boxes are almost entirely empty. A pixel grid is the intended set of queries.
    pub fn locate(&self, px: &[f64], py: &[f64]) -> Vec<usize> {
        let mut found = vec![OUTSIDE; px.len()];
        let mut order: Vec<usize> =
            (0..px.len().min(py.len())).filter(|&i| px[i].is_finite() && py[i].is_finite()).collect();
        order.sort_unstable_by(|&a, &b| py[a].total_cmp(&py[b]).then_with(|| px[a].total_cmp(&px[b])));
        let sorted: Vec<f64> = order.iter().map(|&i| px[i]).collect();
        // (y, first entry of the row, one past its last)
        let mut rows: Vec<(f64, usize, usize)> = Vec::new();
        for (k, &i) in order.iter().enumerate() {
            match rows.last_mut() {
                Some(row) if row.0.to_bits() == py[i].to_bits() => row.2 = k + 1,
                _ => rows.push((py[i], k, k + 1)),
            }
        }
        // slack around a triangle, far wider than the tolerance of the test below
        let span = |v: &[f64]| {
            v.iter().fold(f64::NEG_INFINITY, |a, &b| a.max(b)) - v.iter().fold(f64::INFINITY, |a, &b| a.min(b))
        };
        let pad = 1e-9 * span(&self.x).max(span(&self.y));

        for (t, corners) in self.triangles.iter().enumerate() {
            let Some(m) = self.transforms[t] else { continue };
            let p = corners.map(|v| (self.x[v], self.y[v]));
            let (low, high) = (p[0].1.min(p[1].1).min(p[2].1), p[0].1.max(p[1].1).max(p[2].1));
            let first = rows.partition_point(|row| row.0 < low - pad);
            for &(y, start, end) in rows[first..].iter().take_while(|row| row.0 <= high + pad) {
                let (left, right) = x_extent(&p, y - pad, y + pad);
                let from = start + sorted[start..end].partition_point(|&x| x < left - pad);
                for k in from..end {
                    if sorted[k] > right + pad {
                        break;
                    }
                    let i = order[k];
                    if found[i] == OUTSIDE
                        && barycentric(&m, px[i], py[i])
                            .iter()
                            .all(|&c| (-SIMPLEX_EPS..=1.0 + SIMPLEX_EPS).contains(&c))
                    {
                        found[i] = t;
                    }
                }
            }
        }
        found
    }

    /// `LinearNDInterpolator(tri, values, fill_value=nan)` at a point that [`Delaunay::locate`] put in triangle `t`.
    pub fn value(&self, values: &[f64], t: usize, px: f64, py: f64) -> f64 {
        let Some(Some(m)) = self.transforms.get(t) else { return f64::NAN };
        let c = barycentric(m, px, py);
        let mut r = 0.0;
        for j in 0..3 {
            r += c[j] * values[self.triangles[t][j]];
        }
        r
    }
}

/// Barycentric coordinates of `(px, py)` in the triangle with transform `m` (SciPy's `_barycentric_coordinates`).
fn barycentric(m: &[f64; 6], px: f64, py: f64) -> [f64; 3] {
    let (dx, dy) = (px - m[4], py - m[5]);
    let c0 = m[0] * dx + m[1] * dy;
    let c1 = m[2] * dx + m[3] * dy;
    [c0, c1, 1.0 - c0 - c1]
}

/// The smallest and largest `x` of the part of a triangle with `y` in `[low, high]`.
fn x_extent(p: &[(f64, f64); 3], low: f64, high: f64) -> (f64, f64) {
    let (mut left, mut right) = (f64::INFINITY, f64::NEG_INFINITY);
    for k in 0..3 {
        let ((x0, y0), (x1, y1)) = (p[k], p[(k + 1) % 3]);
        let (mut from, mut to) = (0.0, 1.0);
        if y1 == y0 {
            if y0 < low || y0 > high {
                continue;
            }
        } else {
            let (a, b) = ((low - y0) / (y1 - y0), (high - y0) / (y1 - y0));
            from = a.min(b).max(0.0);
            to = a.max(b).min(1.0);
            if from > to {
                continue;
            }
        }
        for s in [from, to] {
            let x = x0 + s * (x1 - x0);
            left = left.min(x);
            right = right.max(x);
        }
    }
    (left, right)
}

/// Whether every point is within `1e-10 * max|coordinate|` of one line: Qhull then reports a flat input (an error) or
/// keeps few of the points, so such a set is refused and left to SciPy.
fn is_flat(x: &[f64], y: &[f64]) -> bool {
    let farthest = |from: usize| -> usize {
        (0..x.len())
            .max_by(|&a, &b| (x[a] - x[from]).hypot(y[a] - y[from]).total_cmp(&(x[b] - x[from]).hypot(y[b] - y[from])))
            .unwrap_or(from)
    };
    let p = farthest(0);
    let q = farthest(p);
    let (ex, ey) = (x[q] - x[p], y[q] - y[p]);
    let length = ex.hypot(ey);
    let max_abs = x.iter().chain(y).fold(0.0f64, |a, v| a.max(v.abs()));
    (0..x.len()).all(|i| (ex * (y[i] - y[p]) - ey * (x[i] - x[p])).abs() <= 1e-10 * max_abs * length)
}

/// Qhull's roundoff for a point on the convex hull, in units of `EPSILON * max|coordinate|` (measured with
/// `scipy.spatial.Delaunay`: a point up to about 32 units inside a hull edge is a hull vertex, from about 45 it is not).
const HULL_ROUNDOFF: f64 = 32.0;

/// The triangles without the slivers Qhull does not have on the hull. `delaunator` decides orientation exactly, so a point
/// that rounding puts a few ulp inside a straight hull edge (streamlines that all start in one image column) gets a
/// sliver triangle under that edge; Qhull merges it, and the point is a hull vertex. Such triangles are removed from the
/// hull inwards, which makes their third vertex a boundary vertex.
fn without_boundary_slivers(
    x: &[f64],
    y: &[f64],
    triangles: &[usize],
    halfedges: &[usize],
) -> (Vec<[usize; 3]>, Vec<[usize; 3]>) {
    let count = triangles.len() / 3;
    let max_abs = x.iter().chain(y).fold(0.0f64, |a, v| a.max(v.abs()));
    let tolerance = HULL_ROUNDOFF * f64::EPSILON * max_abs;
    let mut alive = vec![true; count];
    let mut on_hull = vec![false; x.len()];
    let mut stack = Vec::new();
    for (e, &opposite) in halfedges.iter().enumerate() {
        if opposite == delaunator::EMPTY {
            on_hull[triangles[e]] = true;
            on_hull[triangles[3 * (e / 3) + (e + 1) % 3]] = true;
            stack.push(e / 3);
        }
    }
    while let Some(t) = stack.pop() {
        if !alive[t] {
            continue;
        }
        for k in 0..3 {
            let opposite = halfedges[3 * t + k];
            if opposite != delaunator::EMPTY && alive[opposite / 3] {
                continue; // not a boundary side
            }
            let (u, v, w) = (triangles[3 * t + k], triangles[3 * t + (k + 1) % 3], triangles[3 * t + (k + 2) % 3]);
            if on_hull[w] {
                continue;
            }
            let (ex, ey) = (x[v] - x[u], y[v] - y[u]);
            let (wx, wy) = (x[w] - x[u], y[w] - y[u]);
            let length2 = ex * ex + ey * ey;
            let along = wx * ex + wy * ey;
            if along < 0.0 || along > length2 || (ex * wy - ey * wx).abs() > tolerance * length2.sqrt() {
                continue;
            }
            alive[t] = false;
            on_hull[w] = true;
            for side in [(k + 1) % 3, (k + 2) % 3] {
                let next = halfedges[3 * t + side];
                if next != delaunator::EMPTY {
                    stack.push(next / 3);
                }
            }
            break;
        }
    }
    let mut renumbered = vec![OUTSIDE; count];
    for (new, old) in (0..count).filter(|&t| alive[t]).enumerate() {
        renumbered[old] = new;
    }
    let kept = (0..count).filter(|&t| alive[t]);
    let corners = kept.clone().map(|t| [triangles[3 * t], triangles[3 * t + 1], triangles[3 * t + 2]]).collect();
    let across = |e: usize| if halfedges[e] == delaunator::EMPTY { OUTSIDE } else { renumbered[halfedges[e] / 3] };
    (corners, kept.map(|t| [across(3 * t), across(3 * t + 1), across(3 * t + 2)]).collect())
}

/// The inverse of `T = [p0 - p2, p1 - p2]` (columns), by an LU solve with partial pivoting, and `p2`: SciPy's barycentric
/// transform, whose coordinates belong to the first two vertices and the third is `1 - c0 - c1`.
fn transform(x: &[f64], y: &[f64], t: &[usize; 3]) -> Option<[f64; 6]> {
    let (x0, y0) = (x[t[2]], y[t[2]]);
    // T = [[a, b], [c, d]] with columns p0 - p2 and p1 - p2
    let (a, c) = (x[t[0]] - x0, y[t[0]] - y0);
    let (b, d) = (x[t[1]] - x0, y[t[1]] - y0);
    // LU with partial pivoting on the columns of T, solving T * inv = I
    let (mut lu00, mut lu01, mut lu10, mut lu11) = (a, b, c, d);
    let swap = lu10.abs() > lu00.abs();
    if swap {
        std::mem::swap(&mut lu00, &mut lu10);
        std::mem::swap(&mut lu01, &mut lu11);
    }
    if lu00 == 0.0 {
        return None;
    }
    let l = lu10 / lu00;
    let u11 = lu11 - l * lu01;
    if u11 == 0.0 || !u11.is_finite() {
        return None;
    }
    // solve for each column e_k of the identity (row-permuted when swapped)
    let mut inv = [0.0f64; 4];
    for k in 0..2 {
        let (mut b0, mut b1) = if k == 0 { (1.0, 0.0) } else { (0.0, 1.0) };
        if swap {
            std::mem::swap(&mut b0, &mut b1);
        }
        let y1 = b1 - l * b0;
        let x1 = y1 / u11;
        let x0v = (b0 - lu01 * x1) / lu00;
        inv[k] = x0v; // row 0, column k
        inv[2 + k] = x1; // row 1, column k
    }
    // SciPy marks a simplex degenerate when the reciprocal condition number (1-norm) is below 1000 eps
    let norm_t = (a.abs() + c.abs()).max(b.abs() + d.abs());
    let norm_inv = (inv[0].abs() + inv[2].abs()).max(inv[1].abs() + inv[3].abs());
    if !(1.0 / (norm_t * norm_inv) >= 1000.0 * f64::EPSILON) {
        return None;
    }
    Some([inv[0], inv[1], inv[2], inv[3], x0, y0])
}

/// A static 2-d tree for nearest-neighbour queries (`scipy.spatial.cKDTree.query(k=1)`, Euclidean distance). On an exact
/// tie the point found first wins; cKDTree's choice among tied points is its own.
pub struct KdTree {
    x: Vec<f64>,
    y: Vec<f64>,
    /// Point indices arranged as an implicit balanced tree: the median of `order[lo..hi]` is its node.
    order: Vec<usize>,
}

impl KdTree {
    pub fn new(x: &[f64], y: &[f64]) -> Self {
        let mut order: Vec<usize> = (0..x.len()).collect();
        let mut tree = Self { x: x.to_vec(), y: y.to_vec(), order: Vec::new() };
        tree.build(&mut order, 0, 0, x.len());
        tree.order = order;
        tree
    }

    fn build(&self, order: &mut [usize], depth: usize, lo: usize, hi: usize) {
        if hi - lo <= 1 {
            return;
        }
        let mid = (lo + hi) / 2;
        let coord = if depth.is_multiple_of(2) { &self.x } else { &self.y };
        order[lo..hi].select_nth_unstable_by(mid - lo, |&a, &b| {
            coord[a].partial_cmp(&coord[b]).unwrap_or(std::cmp::Ordering::Equal)
        });
        self.build(order, depth + 1, lo, mid);
        self.build(order, depth + 1, mid + 1, hi);
    }

    /// Index of the point nearest to `(px, py)`.
    pub fn nearest(&self, px: f64, py: f64) -> usize {
        let mut best = (f64::INFINITY, usize::MAX);
        self.search(0, 0, self.order.len(), px, py, &mut best);
        best.1
    }

    fn search(&self, depth: usize, lo: usize, hi: usize, px: f64, py: f64, best: &mut (f64, usize)) {
        if hi <= lo {
            return;
        }
        let mid = (lo + hi) / 2;
        let i = self.order[mid];
        let (dx, dy) = (self.x[i] - px, self.y[i] - py);
        let d2 = dx * dx + dy * dy;
        if d2 < best.0 || (d2 == best.0 && i < best.1) {
            *best = (d2, i);
        }
        let diff = if depth.is_multiple_of(2) { px - self.x[i] } else { py - self.y[i] };
        let (near, far) = if diff < 0.0 { ((lo, mid), (mid + 1, hi)) } else { ((mid + 1, hi), (lo, mid)) };
        self.search(depth + 1, near.0, near.1, px, py, best);
        if diff * diff <= best.0 {
            self.search(depth + 1, far.0, far.1, px, py, best);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn square_with_a_centre_point_interpolates_a_plane_exactly() {
        let x = [0.0, 1.0, 1.0, 0.0, 0.5];
        let y = [0.0, 0.0, 1.0, 1.0, 0.5];
        let tri = Delaunay::new(&x, &y).unwrap();
        assert_eq!(tri.triangles.len(), 4);
        let values: Vec<f64> = x.iter().zip(&y).map(|(a, b)| 2.0 * a - 3.0 * b + 1.0).collect();
        let px = [0.2, 0.9, 0.5, 0.0, 1.0, 1.1, -0.1, f64::NAN];
        let py = [0.1, 0.8, 0.5, 0.0, 0.3, 0.5, 0.5, 0.5];
        let found = tri.locate(&px, &py);
        for k in 0..5 {
            let v = tri.value(&values, found[k], px[k], py[k]);
            assert!((v - (2.0 * px[k] - 3.0 * py[k] + 1.0)).abs() < 1e-12, "{} {} {v}", px[k], py[k]);
        }
        assert!(found[5..].iter().all(|&t| t == OUTSIDE));
        // every side is shared by two triangles that name each other, or is on the boundary
        for (t, across) in tri.neighbors.iter().enumerate() {
            assert_eq!(across.iter().filter(|&&n| n == OUTSIDE).count(), 1);
            assert!(across.iter().all(|&n| n == OUTSIDE || tri.neighbors[n].contains(&t)));
        }
    }

    #[test]
    fn collinear_points_are_rejected() {
        assert!(Delaunay::new(&[0.0, 1.0, 2.0], &[0.0, 1.0, 2.0]).is_err());
    }

    #[test]
    fn a_point_a_few_ulp_inside_a_hull_edge_is_a_hull_vertex() {
        let x = [1.1, 1.1f64.next_up().next_up(), 1.1, 5.0];
        let y = [0.0, 1.0, 2.0, 1.0];
        let tri = Delaunay::new(&x, &y).unwrap();
        assert_eq!(tri.triangles.len(), 2); // delaunator's sliver under the left edge is gone
        assert!(tri.triangles.iter().all(|t| t.contains(&1)));
    }

    #[test]
    fn nearest_neighbour_matches_brute_force() {
        let mut state = 12345u64;
        let mut rnd = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let x: Vec<f64> = (0..500).map(|_| rnd()).collect();
        let y: Vec<f64> = (0..500).map(|_| rnd()).collect();
        let tree = KdTree::new(&x, &y);
        for _ in 0..200 {
            let (px, py) = (rnd() * 1.4 - 0.2, rnd() * 1.4 - 0.2);
            let mut best = (f64::INFINITY, 0);
            for i in 0..500 {
                let d = (x[i] - px).powi(2) + (y[i] - py).powi(2);
                if d < best.0 {
                    best = (d, i);
                }
            }
            assert_eq!(tree.nearest(px, py), best.1);
        }
    }

    #[test]
    fn random_points_triangulation_covers_the_hull() {
        let mut state = 99u64;
        let mut rnd = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let x: Vec<f64> = (0..300).map(|_| rnd()).collect();
        let y: Vec<f64> = (0..300).map(|_| rnd()).collect();
        let tri = Delaunay::new(&x, &y).unwrap();
        let values: Vec<f64> = x.iter().zip(&y).map(|(a, b)| 5.0 * a + 7.0 * b).collect();
        // a grid with its rows shuffled, and loose points: `locate` agrees with trying every triangle in turn
        let mut px: Vec<f64> = (0..41 * 41).map(|i| ((i * 977) % (41 * 41) % 41) as f64 / 40.0).collect();
        let mut py: Vec<f64> = (0..41 * 41).map(|i| ((i * 977) % (41 * 41) / 41) as f64 / 40.0).collect();
        px.extend((0..300).map(|_| rnd()));
        py.extend((0..300).map(|_| rnd()));
        px.extend(&x);
        py.extend(&y);
        let found = tri.locate(&px, &py);
        let mut inside = 0;
        for k in 0..px.len() {
            let first = (0..tri.triangles.len()).find(|&t| {
                tri.transforms[t].is_some_and(|m| {
                    barycentric(&m, px[k], py[k]).iter().all(|&c| (-SIMPLEX_EPS..=1.0 + SIMPLEX_EPS).contains(&c))
                })
            });
            assert_eq!(found[k], first.unwrap_or(OUTSIDE), "{} {}", px[k], py[k]);
            if found[k] != OUTSIDE {
                inside += 1;
                assert!((tri.value(&values, found[k], px[k], py[k]) - (5.0 * px[k] + 7.0 * py[k])).abs() < 1e-10);
            }
        }
        assert!(inside > 1500);
    }
}
