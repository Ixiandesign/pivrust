//! Image filters with the conventions of `scipy.ndimage` (row-major `rows x cols` arrays, `mode="reflect"` edges).

/// `scipy.ndimage` "reflect" (half-sample symmetric: `d c b a | a b c d | d c b a`) index of position `i` on an axis of
/// length `n`. Also NumPy's `np.pad(..., mode="symmetric")`.
#[inline]
pub fn reflect_index(i: isize, n: usize) -> usize {
    let n = n as isize;
    let period = 2 * n;
    let m = i.rem_euclid(period);
    (if m >= n { period - 1 - m } else { m }) as usize
}

/// `scipy.ndimage.median_filter(data, size=(size_rows, size_cols), mode="reflect")`: the element of rank `count // 2`
/// of the window (the middle one for odd sizes), the window starting `size // 2` before the pixel.
pub fn median_filter_reflect(data: &[f64], rows: usize, cols: usize, size_rows: usize, size_cols: usize) -> Vec<f64> {
    assert_eq!(data.len(), rows * cols);
    assert!(size_rows >= 1 && size_cols >= 1);
    let count = size_rows * size_cols;
    let rank = count / 2;
    let (before_r, before_c) = ((size_rows / 2) as isize, (size_cols / 2) as isize);
    let row_index: Vec<Vec<usize>> = (0..rows)
        .map(|i| (0..size_rows).map(|a| reflect_index(i as isize - before_r + a as isize, rows)).collect())
        .collect();
    let col_index: Vec<Vec<usize>> = (0..cols)
        .map(|j| (0..size_cols).map(|b| reflect_index(j as isize - before_c + b as isize, cols)).collect())
        .collect();
    let mut out = vec![0.0; rows * cols];
    let mut window = vec![0.0; count];
    for i in 0..rows {
        for j in 0..cols {
            let mut k = 0;
            for &r in &row_index[i] {
                for &c in &col_index[j] {
                    window[k] = data[r * cols + c];
                    k += 1;
                }
            }
            let (_, middle, _) = window.select_nth_unstable_by(rank, |a, b| a.total_cmp(b));
            out[i * cols + j] = *middle;
        }
    }
    out
}

/// `scipy.ndimage.binary_dilation(mask)` with the default structure (the four edge neighbours) and zero beyond the edges.
pub fn binary_dilation_cross(mask: &[bool], rows: usize, cols: usize) -> Vec<bool> {
    assert_eq!(mask.len(), rows * cols);
    let mut out = mask.to_vec();
    for i in 0..rows {
        for j in 0..cols {
            if mask[i * cols + j] {
                if i > 0 {
                    out[(i - 1) * cols + j] = true;
                }
                if i + 1 < rows {
                    out[(i + 1) * cols + j] = true;
                }
                if j > 0 {
                    out[i * cols + j - 1] = true;
                }
                if j + 1 < cols {
                    out[i * cols + j + 1] = true;
                }
            }
        }
    }
    out
}

/// Position `i` held at the nearest end of an axis of length `n` (`np.pad(mode="edge")`, `ndimage` mode "nearest").
#[inline]
pub fn clamp_index(i: isize, n: usize) -> usize {
    i.clamp(0, n as isize - 1) as usize
}

/// The `(row, column)` offsets of the true elements of a structuring element from its centre, which SciPy puts at
/// `size // 2` on each axis (origin 0).
fn structure_offsets(structure: &[bool], srows: usize, scols: usize) -> Vec<(isize, isize)> {
    assert_eq!(structure.len(), srows * scols);
    let (cr, cc) = ((srows / 2) as isize, (scols / 2) as isize);
    let mut offsets = Vec::new();
    for sr in 0..srows {
        for sc in 0..scols {
            if structure[sr * scols + sc] {
                offsets.push((sr as isize - cr, sc as isize - cc));
            }
        }
    }
    offsets
}

/// `scipy.ndimage.binary_erosion(mask, structure, border_value=border_value)` (one iteration, origin 0): a pixel stays
/// true when every pixel under a true element of `structure` is true, pixels beyond the edges counting as
/// `border_value`. (An empty structure leaves every pixel true; SciPy's behaviour there was not checked.)
pub fn binary_erosion(
    mask: &[bool],
    rows: usize,
    cols: usize,
    structure: &[bool],
    srows: usize,
    scols: usize,
    border_value: bool,
) -> Vec<bool> {
    assert_eq!(mask.len(), rows * cols);
    let offsets = structure_offsets(structure, srows, scols);
    let at = |r: isize, c: isize| -> bool {
        if r < 0 || c < 0 || r >= rows as isize || c >= cols as isize {
            border_value
        } else {
            mask[r as usize * cols + c as usize]
        }
    };
    let mut out = vec![false; rows * cols];
    for r in 0..rows as isize {
        for c in 0..cols as isize {
            out[r as usize * cols + c as usize] = offsets.iter().all(|&(dr, dc)| at(r + dr, c + dc));
        }
    }
    out
}

/// `scipy.ndimage.binary_dilation(mask, structure, border_value=border_value)` (one iteration, origin 0): a pixel is
/// true when some true element of `structure`, at offset `(dr, dc)` from its centre, has a true pixel at `p - (dr, dc)`
/// (the Minkowski sum: the mask is copied to every offset of the structure), pixels beyond the edges counting as
/// `border_value`.
pub fn binary_dilation(
    mask: &[bool],
    rows: usize,
    cols: usize,
    structure: &[bool],
    srows: usize,
    scols: usize,
    border_value: bool,
) -> Vec<bool> {
    assert_eq!(mask.len(), rows * cols);
    let offsets = structure_offsets(structure, srows, scols);
    let at = |r: isize, c: isize| -> bool {
        if r < 0 || c < 0 || r >= rows as isize || c >= cols as isize {
            border_value
        } else {
            mask[r as usize * cols + c as usize]
        }
    };
    let mut out = vec![false; rows * cols];
    for r in 0..rows as isize {
        for c in 0..cols as isize {
            out[r as usize * cols + c as usize] = offsets.iter().any(|&(dr, dc)| at(r - dr, c - dc));
        }
    }
    out
}

/// The disk `dr * dr + dc * dc <= radius * radius` as a `(2 radius + 1)` square structuring element.
pub fn disk_structure(radius: usize) -> Vec<bool> {
    let r = radius as isize;
    let mut out = Vec::with_capacity((2 * radius + 1) * (2 * radius + 1));
    for dr in -r..=r {
        for dc in -r..=r {
            out.push(dr * dr + dc * dc <= r * r);
        }
    }
    out
}

/// Erosion by the disk of `radius` of a mask that is held at its edge value beyond the image, so that the image's border
/// is not an edge of the mask: `binary_erosion(np.pad(mask, radius, mode="edge"), disk(radius))[radius:-radius,
/// radius:-radius]` (`masks.pull_in`), exactly. Done as one horizontal erosion per distinct half-width of the disk's
/// rows and a vertical AND, which costs about `distinct widths + 2 radius + 1` passes instead of the disk's area.
pub fn erode_disk_edge(mask: &[bool], rows: usize, cols: usize, radius: usize) -> Vec<bool> {
    assert_eq!(mask.len(), rows * cols);
    if radius == 0 || rows == 0 || cols == 0 {
        return mask.to_vec();
    }
    let r = radius as isize;
    // half-width of the disk in the row `dy` away from the centre: the largest w with w * w + dy * dy <= radius * radius
    let half_width = |dy: isize| -> usize {
        let rest = r * r - dy * dy;
        let mut w = 0isize;
        while (w + 1) * (w + 1) <= rest {
            w += 1;
        }
        w as usize
    };
    let widths: Vec<usize> = (-r..=r).map(half_width).collect();
    let mut distinct: Vec<usize> = widths.clone();
    distinct.sort_unstable();
    distinct.dedup();
    // run[w][i * cols + j]: no false pixel in columns j - w ..= j + w of row i (clamped to the row)
    let mut zeros = vec![0u32; cols + 1];
    let mut run: Vec<Vec<bool>> = distinct.iter().map(|_| vec![false; rows * cols]).collect();
    for i in 0..rows {
        for j in 0..cols {
            zeros[j + 1] = zeros[j] + u32::from(!mask[i * cols + j]);
        }
        for (k, &w) in distinct.iter().enumerate() {
            for j in 0..cols {
                let (lo, hi) = (j.saturating_sub(w), (j + w).min(cols - 1));
                run[k][i * cols + j] = zeros[hi + 1] == zeros[lo];
            }
        }
    }
    let which: Vec<usize> = widths.iter().map(|w| distinct.binary_search(w).expect("width in list")).collect();
    let mut out = vec![true; rows * cols];
    for i in 0..rows as isize {
        let row = &mut out[i as usize * cols..(i as usize + 1) * cols];
        for (index, dy) in (-r..=r).enumerate() {
            let source = clamp_index(i + dy, rows);
            let h = &run[which[index]][source * cols..(source + 1) * cols];
            for (o, &s) in row.iter_mut().zip(h) {
                *o &= s;
            }
        }
    }
    out
}

/// A float type `uniform_filter` can run on: it computes in `f64` and stores in the input's type, as SciPy does.
pub trait Sample: Copy {
    fn to_f64(self) -> f64;
    fn from_f64(value: f64) -> Self;
}

impl Sample for f32 {
    #[inline]
    fn to_f64(self) -> f64 {
        self as f64
    }
    #[inline]
    fn from_f64(value: f64) -> Self {
        value as f32
    }
}

impl Sample for f64 {
    #[inline]
    fn to_f64(self) -> f64 {
        self
    }
    #[inline]
    fn from_f64(value: f64) -> Self {
        value
    }
}

/// `scipy.ndimage.uniform_filter1d(data, size, axis, mode="reflect")` along one axis of a `rows x cols` array: a running
/// sum in `f64` (add the entering value, subtract the leaving one, divide for each output), the result stored in the
/// input's type. The window starts `size // 2` before the pixel.
fn uniform_pass<T: Sample>(src: &[T], rows: usize, cols: usize, size: usize, axis: usize) -> Vec<T> {
    let (lines, length) = if axis == 0 { (cols, rows) } else { (rows, cols) };
    let (stride_line, stride_pos) = if axis == 0 { (1, cols) } else { (cols, 1) };
    let before = size / 2;
    let after = size - before - 1;
    let mut dst = vec![src[0]; src.len()];
    let mut extended = vec![0.0f64; length + before + after];
    let divisor = size as f64;
    for line in 0..lines {
        for (k, slot) in extended.iter_mut().enumerate() {
            let position = reflect_index(k as isize - before as isize, length);
            *slot = src[line * stride_line + position * stride_pos].to_f64();
        }
        // extended[k + before] is the value at position k
        let mut sum = 0.0;
        for k in 0..size {
            sum += extended[k];
        }
        dst[line * stride_line] = T::from_f64(sum / divisor);
        for position in 1..length {
            // the value entering at `position + after` and the one leaving at `position - before - 1`
            sum += extended[position + after + before] - extended[position - 1];
            dst[line * stride_line + position * stride_pos] = T::from_f64(sum / divisor);
        }
    }
    dst
}

/// `scipy.ndimage.uniform_filter(data, size=(size_rows, size_cols), mode="reflect")`: the pass along rows (axis 0) and
/// then the pass along columns, each stored in the input's type (so an `f32` image is rounded to `f32` between the two).
/// An axis of size 1 is skipped.
pub fn uniform_filter_reflect<T: Sample>(
    data: &[T],
    rows: usize,
    cols: usize,
    size_rows: usize,
    size_cols: usize,
) -> Vec<T> {
    assert_eq!(data.len(), rows * cols);
    assert!(size_rows >= 1 && size_cols >= 1);
    if data.is_empty() {
        return Vec::new();
    }
    let mut current: Vec<T> = data.to_vec();
    if size_rows > 1 {
        current = uniform_pass(&current, rows, cols, size_rows, 0);
    }
    if size_cols > 1 {
        current = uniform_pass(&current, rows, cols, size_cols, 1);
    }
    current
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reflect_indices() {
        let got: Vec<usize> = (-5..9).map(|i| reflect_index(i, 4)).collect();
        // ... c d | a b c d | d c b a | a ...: -5 -> d, -1 -> a, 4 -> d, 7 -> a, 8 -> a
        assert_eq!(got, [3, 3, 2, 1, 0, 0, 1, 2, 3, 3, 2, 1, 0, 0]);
    }

    #[test]
    fn median_3x3_with_reflected_edges() {
        // 3 x 3 image, centre pixel an outlier.
        let data = [1.0, 2.0, 3.0, 4.0, 100.0, 6.0, 7.0, 8.0, 9.0];
        let out = median_filter_reflect(&data, 3, 3, 3, 3);
        assert_eq!(out[4], 6.0); // sorted window 1 2 3 4 6 7 8 9 100 -> 6
                                 // corner (0, 0): window rows {0, 0, 1}, columns {0, 0, 1}: 1 1 2 1 1 2 4 4 100 -> sorted 1 1 1 1 2 2 4 4 100 -> 2
        assert_eq!(out[0], 2.0);
    }

    #[test]
    fn dilation_does_not_wrap() {
        let mut m = vec![false; 9];
        m[0] = true;
        let d = binary_dilation_cross(&m, 3, 3);
        assert_eq!(d, [true, true, false, true, false, false, false, false, false]);
    }

    /// A deterministic pseudo-random mask (a linear congruential generator; no dependency).
    fn pseudo_mask(rows: usize, cols: usize, seed: u64, density: u64) -> Vec<bool> {
        let mut state = seed;
        (0..rows * cols)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (state >> 33) % 100 < density
            })
            .collect()
    }

    #[test]
    fn erosion_and_dilation_by_a_cross() {
        let cross = [false, true, false, true, true, true, false, true, false];
        let mut m = vec![true; 25];
        m[12] = false; // centre of a 5 x 5 image
        let eroded = binary_erosion(&m, 5, 5, &cross, 3, 3, false);
        // the border is false (border_value 0), and the four neighbours of the hole lose their cross
        assert!(!eroded[0] && !eroded[4] && !eroded[20] && !eroded[24] && !eroded[2]);
        assert!(eroded[6] && eroded[8] && eroded[16] && eroded[18]);
        assert!(!eroded[7] && !eroded[11] && !eroded[13] && !eroded[17] && !eroded[12]);
        // with border_value 1 the image's edge is not an edge of the mask
        let kept = binary_erosion(&m, 5, 5, &cross, 3, 3, true);
        assert!(kept[0] && kept[2] && kept[24] && !kept[7]);
        let mut single = vec![false; 25];
        single[12] = true;
        let grown = binary_dilation(&single, 5, 5, &cross, 3, 3, false);
        let expected: Vec<bool> = (0..25).map(|k| [7, 11, 12, 13, 17].contains(&k)).collect();
        assert_eq!(grown, expected);
        // dilation by a one-sided structure copies the pixel towards that side (the Minkowski sum)
        let right = [false, false, false, false, true, true, false, false, false]; // centre and the pixel to its right
        let moved = binary_dilation(&single, 5, 5, &right, 3, 3, false);
        assert!(moved[12] && moved[13] && !moved[11]);
    }

    #[test]
    fn the_fast_disk_erosion_is_the_edge_padded_erosion() {
        for &(rows, cols, radius, density, seed) in &[
            (23usize, 31usize, 5usize, 93u64, 1u64),
            (9, 7, 5, 97, 2),
            (40, 12, 3, 80, 3),
            (6, 6, 1, 70, 4),
            (17, 19, 8, 99, 5),
        ] {
            let mask = pseudo_mask(rows, cols, seed, density);
            let fast = erode_disk_edge(&mask, rows, cols, radius);
            // reference: pad by the edge value, erode with a zero border, crop
            let (pr, pc) = (rows + 2 * radius, cols + 2 * radius);
            let mut padded = vec![false; pr * pc];
            for i in 0..pr {
                for j in 0..pc {
                    let (si, sj) = (
                        clamp_index(i as isize - radius as isize, rows),
                        clamp_index(j as isize - radius as isize, cols),
                    );
                    padded[i * pc + j] = mask[si * cols + sj];
                }
            }
            let disk = disk_structure(radius);
            let side = 2 * radius + 1;
            let eroded = binary_erosion(&padded, pr, pc, &disk, side, side, false);
            let mut expected = Vec::with_capacity(rows * cols);
            for i in 0..rows {
                for j in 0..cols {
                    expected.push(eroded[(i + radius) * pc + j + radius]);
                }
            }
            assert_eq!(fast, expected, "{rows}x{cols} radius {radius}");
        }
    }

    #[test]
    fn uniform_filter_is_a_running_mean_with_reflected_edges() {
        // 1 x 6 row, size 3: the window is [j - 1, j + 1], the edges reflected (a | a b ..., .. f | f)
        let data = [1.0f64, 2.0, 4.0, 8.0, 16.0, 32.0];
        let out = uniform_filter_reflect(&data, 1, 6, 1, 3);
        let expected = [
            (1.0 + 1.0 + 2.0) / 3.0,
            (1.0 + 2.0 + 4.0) / 3.0,
            (2.0 + 4.0 + 8.0) / 3.0,
            (4.0 + 8.0 + 16.0) / 3.0,
            (8.0 + 16.0 + 32.0) / 3.0,
            (16.0 + 32.0 + 32.0) / 3.0,
        ];
        for (a, b) in out.iter().zip(expected) {
            assert!((a - b).abs() < 1e-14, "{a} {b}");
        }
        // a constant image stays constant in f32, whatever the size
        let flat = vec![7.0f32; 12 * 9];
        assert!(uniform_filter_reflect(&flat, 12, 9, 5, 5).iter().all(|&v| (v - 7.0).abs() < 1e-5));
    }
}
