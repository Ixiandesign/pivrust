//! `scipy.ndimage.label`: connected components of a boolean image, numbered 1, 2, ... in the raster order of each
//! component's first pixel (row-major).

/// Label the true pixels of a `rows x cols` row-major mask. `eight` joins diagonal neighbours (SciPy's
/// `structure=np.ones((3, 3))`); otherwise only the four edge neighbours join (its default cross). Returns the labels
/// (0 for background) and the number of components.
pub fn label(mask: &[bool], rows: usize, cols: usize, eight: bool) -> (Vec<u32>, u32) {
    debug_assert_eq!(mask.len(), rows * cols);
    let mut labels = vec![0u32; rows * cols];
    let mut count = 0u32;
    let mut stack: Vec<usize> = Vec::new();
    for start in 0..rows * cols {
        if !mask[start] || labels[start] != 0 {
            continue;
        }
        count += 1;
        labels[start] = count;
        stack.push(start);
        while let Some(p) = stack.pop() {
            let (r, c) = ((p / cols) as isize, (p % cols) as isize);
            for dr in -1isize..=1 {
                for dc in -1isize..=1 {
                    if (dr == 0 && dc == 0) || (!eight && dr != 0 && dc != 0) {
                        continue;
                    }
                    let (nr, nc) = (r + dr, c + dc);
                    if nr < 0 || nc < 0 || nr >= rows as isize || nc >= cols as isize {
                        continue;
                    }
                    let q = nr as usize * cols + nc as usize;
                    if mask[q] && labels[q] == 0 {
                        labels[q] = count;
                        stack.push(q);
                    }
                }
            }
        }
    }
    (labels, count)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_components_in_raster_order_and_respects_connectivity() {
        // 1 0 1
        // 0 1 0
        // 0 0 1
        let mask = [true, false, true, false, true, false, false, false, true];
        let (four, n4) = label(&mask, 3, 3, false);
        assert_eq!(n4, 4);
        assert_eq!(four, vec![1, 0, 2, 0, 3, 0, 0, 0, 4]);
        let (eight, n8) = label(&mask, 3, 3, true);
        assert_eq!(n8, 1);
        assert!(eight.iter().all(|&l| l <= 1));
    }
}
