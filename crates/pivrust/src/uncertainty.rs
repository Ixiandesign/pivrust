//! Uncertainty of a displacement from the statistics of its own correlation (Wieneke 2015).
//!
//! When two windows match, the correlation falls off equally on both sides of its peak. Every pixel contributes a small
//! difference between the two sides; the scatter of these contributions says how far the peak may have moved by chance.

/// Furthest pixels whose contributions are still related. They are, over about a particle image diameter.
const REACH: usize = 4;

/// Sums over the windows of one or more image pairs.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Statistics {
    /// Correlation at the peak.
    centre: f64,
    /// Mean of the correlation one pixel to either side, along x and y.
    beside: [f64; 2],
    /// Variance of the difference between the two sides, along x and y.
    variance: [f64; 2],
}

impl Statistics {
    /// Add a pair of matching windows, `width` px wide. `weight` holds the window weights, if any.
    pub(crate) fn add(&mut self, a: &[f32], b: &[f32], width: usize, weight: Option<&[f32]>, bench: &mut Vec<f32>) {
        let mean = |w: &[f32]| (w.iter().map(|v| f64::from(*v)).sum::<f64>() / w.len() as f64) as f32;
        let (ma, mb) = (mean(a), mean(b));
        let weigh = |k: usize, l: usize| weight.map_or(1.0, |w| w[k] * w[l]);
        self.centre += (0..a.len()).map(|k| f64::from((a[k] - ma) * (b[k] - mb) * weigh(k, k))).sum::<f64>();
        let height = a.len() / width;
        for (axis, next) in [1, width].into_iter().enumerate() {
            // difference of the two sides, pixel by pixel; the last line has no neighbour and stays zero
            bench.clear();
            bench.resize(a.len(), 0.0);
            let mut sides = 0.0f64;
            for row in 0..height - axis {
                for column in 0..width - (1 - axis) {
                    let k = row * width + column;
                    let (forth, back) = ((a[k] - ma) * (b[k + next] - mb), (a[k + next] - ma) * (b[k] - mb));
                    bench[k] = (forth - back) * weigh(k, k + next);
                    sides += f64::from((forth + back) * weigh(k, k + next));
                }
            }
            self.beside[axis] += sides / 2.0;
            let middle = mean(bench);
            bench.iter_mut().for_each(|v| *v -= middle);
            self.variance[axis] += related(bench, width);
        }
    }

    /// Standard uncertainty along x and y in px; `NaN` where the correlation does not allow an estimate.
    pub(crate) fn uncertainty(&self) -> (f32, f32) {
        let along = |axis: usize| {
            let half = self.variance[axis].max(0.0).sqrt() / 2.0;
            let (high, low) = ((self.beside[axis] + half).ln(), (self.beside[axis] - half).ln());
            // the logarithms of the three points give the width of the peak, and with it the shift
            let value = (high - low) / (4.0 * self.centre.ln() - 2.0 * (high + low));
            if value.is_finite() && value > 0.0 {
                value as f32
            } else {
                f32::NAN
            }
        };
        (along(0), along(1))
    }
}

/// Variance of the sum of all values, given that values near each other are related: the sum of their products over all
/// distances up to `REACH`, stopping along each direction where the relation has died out.
fn related(values: &[f32], width: usize) -> f64 {
    let height = values.len() / width;
    let product = |dx: isize, dy: usize| -> f64 {
        let (from, to) = (dx.min(0).unsigned_abs(), width - dx.max(0) as usize);
        (0..height - dy)
            .map(|row| {
                let here = &values[row * width + from..row * width + to];
                let there = &values[(row + dy) * width + (from as isize + dx) as usize..][..to - from];
                f64::from(here.iter().zip(there).map(|(p, q)| p * q).sum::<f32>())
            })
            .sum()
    };
    let own = product(0, 0);
    let mut sum = own;
    let reach = REACH as isize;
    // every other distance occurs twice, as itself and as its opposite
    for dy in 0..=REACH {
        for dx in if dy == 0 { 1..=reach } else { -reach..=reach } {
            let value = product(dx, dy);
            if value.abs() > 0.05 * own {
                sum += 2.0 * value;
            }
        }
    }
    // where hardly anything differs the sum can come out near or below zero by chance
    sum.max(0.1 * own)
}
