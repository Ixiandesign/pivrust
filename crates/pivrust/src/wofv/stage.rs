//! The PIV stage of a cut: `analyze_pair`, `reject_diverged` and the parallel loop over the pairs
//! .

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

use rayon::prelude::*;

use crate::wofv::image::{adjust, clahe, stretch_limits, Evaluator};
use crate::wofv::solver::run_main;

pub const PYRAMID_LEVELS: usize = 3;
pub const REJECT_FACTOR: f32 = 2.0;
pub const REJECT_SPECK: usize = 200;
pub const SMALLEST_PATCH: usize = 64;
pub const LARGEST_PATCH: usize = 256;
pub const FIRST_PAIR_UPPER_LIMIT: f64 = 0.995;

/// The settings of one pair: smoothness `eta` (`10 ** (0.1 * slider - 5)`, computed by the caller), the patch size
/// PIVlab suggested, whether velocity is carried under the mask (`fill`), and the spline evaluator.
#[derive(Clone, Copy, Debug)]
pub struct PairSettings {
    pub eta: f64,
    pub patch_px: usize,
    pub fill: bool,
    pub mode: Evaluator,
}

/// `patch`, halved until PIVlab can place it on a pair with this mask over the region; 0 when all is masked.
/// `hidden` is `rows x cols` row-major.
pub fn fitting_patch(hidden: &[bool], rows: usize, cols: usize, patch: usize) -> usize {
    let visible_rows: Vec<usize> =
        (0..rows).filter(|&i| !hidden[i * cols..(i + 1) * cols].iter().all(|&h| h)).collect();
    if visible_rows.is_empty() {
        return 0;
    }
    let visible_columns: Vec<usize> = (0..cols).filter(|&j| !(0..rows).all(|i| hidden[i * cols + j])).collect();
    let mut patch = patch.min(LARGEST_PATCH).min(1usize << rows.min(cols).ilog2());
    let row_span = visible_rows.last().unwrap() - visible_rows[0] + 1;
    let column_span = visible_columns.last().unwrap() - visible_columns[0] + 1;
    while row_span >= patch && patch > column_span {
        patch /= 2;
    }
    patch
}

/// `float(f"{x:g}")`: six significant digits, as PIVlab's edit box keeps them.
fn six_digits(x: f64) -> f64 {
    format!("{x:.5e}").parse().unwrap_or(x)
}

/// wOFV velocity of one frame pair in px per frame as float32 (`u` right, `v` down) over the analysed region
/// (`rows - 1` by `cols - 1`), NaN outside the material of either frame. The
/// contrast stretch limits (`limits_from`: the second image of the previous pair, or none for the first pair).
#[allow(clippy::too_many_arguments)]
pub fn analyze_pair(
    first: &[u8],
    second: &[u8],
    material_first: &[bool],
    material_second: &[bool],
    rows: usize,
    cols: usize,
    limits_from: Option<&[u8]>,
    settings: &PairSettings,
) -> Result<(Vec<f32>, Vec<f32>), String> {
    let (width, height) = (cols - 1, rows - 1);
    if width.min(height) < SMALLEST_PATCH {
        return Err(format!("The frame {cols}x{rows} is smaller than PIV needs ({} px each way).", SMALLEST_PATCH + 1));
    }
    let hidden: Vec<bool> = (0..rows * cols).map(|k| !(material_first[k] && material_second[k])).collect();
    let mut blank = Vec::with_capacity(height * width);
    for i in 0..height {
        blank.extend_from_slice(&hidden[i * cols..i * cols + width]);
    }
    let patch = fitting_patch(&blank, height, width, settings.patch_px);
    if patch < SMALLEST_PATCH {
        return Ok((vec![f32::NAN; height * width], vec![f32::NAN; height * width]));
    }
    let limits_of =
        |image: &[u8], upper: f64| stretch_limits(image.iter().map(|&p| p as u32), image.len(), 256, 0.01, upper);
    let (low_a, high_a) = match limits_from {
        None => {
            let l = limits_of(first, FIRST_PAIR_UPPER_LIMIT);
            (six_digits(l[0]), six_digits(l[1]))
        }
        Some(previous) => {
            let l = limits_of(previous, 0.99);
            (l[0], l[1])
        }
    };
    let l = limits_of(second, 0.99);
    let (low_b, high_b) = (l[0], l[1]);
    let stretched = |image: &[u8], low: f64, high: f64| -> Vec<u8> {
        image.iter().map(|&p| adjust(p as u32, 255, low, high) as u8).collect()
    };
    let equalized_first = clahe(&stretched(first, low_a, high_a), rows, cols, 64, 0.01);
    let equalized_second = clahe(&stretched(second, low_b, high_b), rows, cols, 64, 0.01);
    let as_double = |image: &[u8]| -> Vec<f64> { image.iter().map(|&p| p as f64 / 255.0).collect() };
    let ones = vec![1.0; height * width];
    let out = run_main(
        &as_double(&equalized_first),
        &as_double(&equalized_second),
        &hidden,
        rows,
        cols,
        (1, 1, width, height),
        settings.eta,
        &ones,
        width,
        None,
        PYRAMID_LEVELS,
        patch,
        settings.fill,
        settings.mode,
    )?;
    let mut u: Vec<f32> = out.u.iter().map(|&v| v as f32).collect();
    let mut v: Vec<f32> = out.v.iter().map(|&x| x as f32).collect();
    for (k, &b) in blank.iter().enumerate() {
        if b {
            u[k] = f32::NAN;
            v[k] = f32::NAN;
        }
    }
    Ok((u, v))
}

/// The frames and masks of a cut, `count x rows x cols` row-major.
pub struct PairInputs<'a> {
    pub frames: &'a [u8],
    pub materials: &'a [bool],
    pub rows: usize,
    pub cols: usize,
}

/// Run `analyze_pair` over the pairs (frame `i` with frame `i + 1`, for each `i` in `pairs`) on `workers` threads,
/// writing `u` and `v` (`pairs.len() x (rows - 1) x (cols - 1)`). The contrast limits of a pair come from the second
/// image of the pair before it in `pairs`. `done` counts finished pairs; setting `cancel` stops the run early.
pub fn run_pairs(
    inputs: &PairInputs,
    pairs: &[usize],
    settings: &PairSettings,
    workers: usize,
    u: &mut [f32],
    v: &mut [f32],
    done: &AtomicUsize,
    cancel: &AtomicBool,
) -> Result<(), String> {
    let plane = (inputs.rows - 1) * (inputs.cols - 1);
    if u.len() != pairs.len() * plane || v.len() != u.len() {
        return Err("the output arrays do not match the number of pairs".into());
    }
    let frame = inputs.rows * inputs.cols;
    let count = inputs.frames.len() / frame;
    if let Some(&bad) = pairs.iter().find(|&&p| p + 1 >= count) {
        return Err(format!("pair {bad} needs frame {} but there are only {count}", bad + 1));
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(workers.max(1))
        .stack_size(16 << 20)
        .build()
        .map_err(|e| e.to_string())?;
    pool.install(|| {
        u.par_chunks_mut(plane.max(1)).zip(v.par_chunks_mut(plane.max(1))).enumerate().try_for_each(
            |(k, (out_u, out_v))| -> Result<(), String> {
                if cancel.load(Ordering::Relaxed) {
                    return Err("cancelled".into());
                }
                let i = pairs[k];
                let image = |index: usize| &inputs.frames[index * frame..(index + 1) * frame];
                let mask = |index: usize| &inputs.materials[index * frame..(index + 1) * frame];
                let previous = if k == 0 { None } else { Some(image(pairs[k - 1] + 1)) };
                let (pu, pv) = analyze_pair(
                    image(i),
                    image(i + 1),
                    mask(i),
                    mask(i + 1),
                    inputs.rows,
                    inputs.cols,
                    previous,
                    settings,
                )
                .map_err(|e| format!("pair {i}: {e}"))?;
                out_u.copy_from_slice(&pu);
                out_v.copy_from_slice(&pv);
                done.fetch_add(1, Ordering::Relaxed);
                Ok(())
            },
        )
    })
}

/// Vectors that cannot be flow: wOFV's optimiser now and then runs away, and one
/// patch of one pair comes out at many times the speed of everything else. `u` and `v` are `pairs x plane` in px per
/// frame, NaN where there is no vector. Returns the vectors to blank, the speed limit and the positions of the pairs
/// rejected entirely. The limit is twice the usual fastest speed: the median over the pairs of each pair's 99th
/// percentile. A pair with more than a speck above it is rejected entirely.
pub fn reject_diverged(u: &[f32], v: &[f32], pairs: usize, plane: usize) -> (Vec<bool>, f32, Vec<usize>) {
    let speed = |a: f32, b: f32| -> f32 { (a as f64).hypot(b as f64) as f32 };
    let mut fastest: Vec<f32> = Vec::new();
    for k in 0..pairs {
        let mut speeds: Vec<f32> =
            (0..plane).map(|p| speed(u[k * plane + p], v[k * plane + p])).filter(|s| !s.is_nan()).collect();
        if !speeds.is_empty() {
            let position = (0.99 * speeds.len() as f64).ceil() as usize - 1;
            let (_, value, _) = speeds.select_nth_unstable_by(position, |a, b| a.total_cmp(b));
            fastest.push(*value);
        }
    }
    let limit = if fastest.is_empty() {
        f32::NAN
    } else {
        fastest.sort_by(|a, b| a.total_cmp(b));
        let mid = fastest.len() / 2;
        let median = if fastest.len() % 2 == 1 { fastest[mid] } else { (fastest[mid - 1] + fastest[mid]) / 2.0 };
        REJECT_FACTOR * median
    };
    let mut reject = vec![false; pairs * plane];
    let mut whole = Vec::new();
    for k in 0..pairs {
        let mut count = 0usize;
        for p in 0..plane {
            let stray = speed(u[k * plane + p], v[k * plane + p]) > limit;
            reject[k * plane + p] = stray;
            count += stray as usize;
        }
        if count > REJECT_SPECK {
            reject[k * plane..(k + 1) * plane].iter_mut().for_each(|r| *r = true);
            whole.push(k);
        }
    }
    (reject, limit, whole)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fitting_patch_halves_until_the_columns_allow_it() {
        // 128 x 128 region, only a 40 column wide strip visible but all rows: the patch halves to 32
        let (rows, cols) = (128usize, 128usize);
        let mut hidden = vec![true; rows * cols];
        for i in 0..rows {
            for j in 10..50 {
                hidden[i * cols + j] = false;
            }
        }
        assert_eq!(fitting_patch(&hidden, rows, cols, 128), 32);
        assert_eq!(fitting_patch(&vec![true; rows * cols], rows, cols, 128), 0);
        assert_eq!(fitting_patch(&vec![false; rows * cols], rows, cols, 512), 128);
    }

    #[test]
    fn six_digits_rounds_like_percent_g() {
        assert_eq!(six_digits(2.0 / 255.0), 0.00784314);
        assert_eq!(six_digits(1.0), 1.0);
        assert_eq!(six_digits(0.0), 0.0);
    }

    #[test]
    fn rejection_rule_blanks_a_runaway_patch_and_a_runaway_pair() {
        let (pairs, plane) = (5usize, 1000usize);
        let mut u = vec![1.0f32; pairs * plane];
        let v = vec![0.0f32; pairs * plane];
        // pair 1: ten fast pixels (a speck, blanked individually); pair 3: 300 fast pixels (the whole pair)
        for p in 0..10 {
            u[plane + p] = 50.0;
        }
        for p in 0..300 {
            u[3 * plane + p] = 50.0;
        }
        let (reject, limit, whole) = reject_diverged(&u, &v, pairs, plane);
        assert_eq!(limit, 2.0);
        assert_eq!(whole, vec![3]);
        assert_eq!(reject[plane..2 * plane].iter().filter(|&&r| r).count(), 10);
        assert!(reject[3 * plane..4 * plane].iter().all(|&r| r));
        assert!(!reject[0..plane].iter().any(|&r| r));
    }
}
