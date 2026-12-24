//! How results are judged. Only measured vectors count: those that were rejected, filled in or masked are reported as a
//! share and never enter an error.

use pivrust::validate::Checks;
use pivrust::{Image, VectorField};
use rayon::prelude::*;
use std::f64::consts::PI;

/// Where the particle that a vector describes was, relative to the vector's position.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Belongs {
    /// Midway between its two positions, as with windows deformed symmetrically (Wereley and Meinhart 2001).
    Midway,
    /// At its first position, as when only the second image is deformed. The same motion seen from midway is found half a
    /// displacement further on.
    First,
}

impl Belongs {
    /// The point midway between the two positions of the particle that vector `k` describes.
    pub fn midway(self, field: &VectorField, k: usize) -> (f64, f64) {
        let (x, y) = (field.x[k % field.columns()], field.y[k / field.columns()]);
        match self {
            Belongs::Midway => (x, y),
            Belongs::First => (x + field.u[k] / 2.0, y + field.v[k] / 2.0),
        }
    }
}

/// Differences from a displacement that is known everywhere.
#[derive(Clone, Copy, Debug)]
pub struct Errors {
    /// Vectors compared.
    pub points: usize,
    /// Share of the vectors, where the truth is known, that are off by less than 1 px.
    pub right: f64,
    pub bias_u: f64,
    /// Standard deviation about the bias, per component.
    pub scatter: f64,
    /// Root mean square per component; bias and scatter together.
    pub rms: f64,
}

/// Compare a field with the true displacement, where it is known.
pub fn errors(field: &VectorField, belongs: Belongs, truth: impl Fn(f64, f64) -> Option<(f64, f64)>) -> Errors {
    let mut known = 0;
    let mut wrong = Vec::new();
    for k in 0..field.len() {
        // a vector without a value stays where it is
        let measured = field.status[k].is_measured();
        let (x, y) = if measured { belongs } else { Belongs::Midway }.midway(field, k);
        let Some((u, v)) = truth(x, y) else { continue };
        known += 1;
        if measured {
            wrong.push((field.u[k] - u, field.v[k] - v));
        }
    }
    let n = wrong.len() as f64;
    let (bias_u, bias_v) = (wrong.iter().map(|e| e.0).sum::<f64>() / n, wrong.iter().map(|e| e.1).sum::<f64>() / n);
    let square = wrong.iter().map(|e| e.0 * e.0 + e.1 * e.1).sum::<f64>() / (2.0 * n);
    Errors {
        points: wrong.len(),
        right: wrong.iter().filter(|e| e.0.hypot(e.1) < 1.0).count() as f64 / f64::from(known),
        bias_u,
        scatter: (square - (bias_u * bias_u + bias_v * bias_v) / 2.0).max(0.0).sqrt(),
        rms: square.sqrt(),
    }
}

/// How a check judges vectors whose true displacement is known. A vector is right if it is off by less than 1 px.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Verdicts {
    pub right: usize,
    pub right_rejected: usize,
    pub wrong: usize,
    pub wrong_kept: usize,
}

impl Verdicts {
    /// Add the vectors of a field that no check has seen yet.
    pub fn add(&mut self, field: &VectorField, checks: &Checks, truth: impl Fn(f64, f64) -> Option<(f64, f64)>) {
        let rejected = checks.flag(field);
        for k in 0..field.len() {
            let Some((u, v)) = truth(field.x[k % field.columns()], field.y[k / field.columns()]) else { continue };
            if !field.status[k].is_measured() {
                continue;
            }
            if (field.u[k] - u).hypot(field.v[k] - v) < 1.0 {
                self.right += 1;
                self.right_rejected += usize::from(rejected[k].is_some());
            } else {
                self.wrong += 1;
                self.wrong_kept += usize::from(rejected[k].is_none());
            }
        }
    }

    /// Share of the right vectors that are rejected.
    pub fn false_alarms(&self) -> f64 {
        self.right_rejected as f64 / self.right as f64
    }

    /// Share of wrong vectors among those that are kept.
    pub fn wrong_after(&self) -> f64 {
        self.wrong_kept as f64 / (self.wrong_kept + self.right - self.right_rejected) as f64
    }
}

/// Comparison with a solid-body rotation of known speed and unknown centre.
#[derive(Clone, Copy, Debug)]
pub struct Rotation {
    pub centre: (f64, f64),
    pub rms: f64,
    /// Root mean square over the rows of the mean deviation of `u` in a row: `u` is the same along a row, so this is
    /// what does not average out.
    pub bias: f64,
    /// Standard deviation of `u` about the mean deviation of its row.
    pub scatter: f64,
    /// Root mean square of the uncertainty that pivrust claims for `u`; NaN if there is none.
    pub claimed: f64,
}

/// Compare a field with a rotation by `angle` rad per pair, in either direction, about the centre that fits best, using
/// the vectors whose coordinates both lie in `area`.
pub fn rotation(field: &VectorField, belongs: Belongs, angle: f64, area: (f64, f64)) -> Rotation {
    let columns = field.columns();
    let place = |k: usize| belongs.midway(field, k);
    let within = |c: f64| c >= area.0 && c <= area.1;
    let inside: Vec<usize> =
        (0..field.len()).filter(|&k| within(field.x[k % columns]) && within(field.y[k / columns])).collect();
    let used: Vec<usize> = inside.iter().copied().filter(|&k| field.status[k].is_measured()).collect();
    let n = used.len() as f64;
    let fit = |w: f64| {
        let x0 = used.iter().map(|&k| place(k).0 - field.v[k] / w).sum::<f64>() / n;
        let y0 = used.iter().map(|&k| place(k).1 + field.u[k] / w).sum::<f64>() / n;
        let square = used
            .iter()
            .map(|&k| {
                let (x, y) = place(k);
                (field.u[k] + w * (y - y0)).powi(2) + (field.v[k] - w * (x - x0)).powi(2)
            })
            .sum::<f64>()
            / (2.0 * n);
        (square.sqrt(), w, (x0, y0))
    };
    let (rms, w, centre) = [fit(angle), fit(-angle)].into_iter().min_by(|a, b| a.0.total_cmp(&b.0)).expect("two fits");
    let mut rows = vec![Vec::new(); field.rows()];
    for &k in &used {
        rows[k / columns].push(field.u[k] + w * (place(k).1 - centre.1));
    }
    rows.retain(|r| !r.is_empty());
    let means: Vec<f64> = rows.iter().map(|r| r.iter().sum::<f64>() / r.len() as f64).collect();
    let about: f64 = rows.iter().zip(&means).flat_map(|(r, m)| r.iter().map(move |e| (e - m).powi(2))).sum();
    let claimed =
        used.iter().filter_map(|&k| field.uncertainty_u.get(k)).map(|s| f64::from(*s).powi(2)).collect::<Vec<f64>>();
    Rotation {
        centre,
        rms,
        bias: (means.iter().map(|m| m * m).sum::<f64>() / means.len() as f64).sqrt(),
        scatter: (about / n).sqrt(),
        claimed: (claimed.iter().sum::<f64>() / claimed.len() as f64).sqrt(),
    }
}

/// Half a period of a sine wave of `v` along `x`: `amplitude * sin(pi (x - start) / half)`.
#[derive(Clone, Copy, Debug)]
pub struct Wave {
    pub start: f64,
    /// Half the wavelength in px.
    pub half: f64,
    pub amplitude: f64,
}

impl Wave {
    pub fn at(&self, x: f64) -> f64 {
        self.amplitude * (PI * (x - self.start) / self.half).sin()
    }

    fn holds(&self, x: f64) -> bool {
        x > self.start && x < self.start + self.half
    }
}

/// How much of a wave an analysis sees.
#[derive(Clone, Copy, Debug)]
pub struct Response {
    /// Integral of the measured wave over that of the true one.
    pub ratio: f64,
    /// Standard deviation of `v` along `y`, along which it does not change.
    pub scatter: f64,
}

/// The response to half a period of a wave, from the vectors with `y` in `rows`; none if there are no vectors.
pub fn response(field: &VectorField, wave: &Wave, rows: (f64, f64)) -> Option<Response> {
    let columns = field.columns();
    let (mut seen, mut true_, mut square, mut n) = (0.0, 0.0, 0.0, 0.0);
    for c in (0..columns).filter(|&c| wave.holds(field.x[c])) {
        let values: Vec<f64> = (0..field.rows())
            .filter(|&r| field.y[r] >= rows.0 && field.y[r] <= rows.1)
            .map(|r| r * columns + c)
            .filter(|&k| field.status[k].is_measured())
            .map(|k| field.v[k])
            .collect();
        if values.is_empty() {
            continue;
        }
        // every column counts alike, however many vectors it lost
        let mean = values.iter().sum::<f64>() / values.len() as f64;
        seen += mean;
        true_ += wave.at(field.x[c]);
        square += values.iter().map(|v| (v - mean).powi(2)).sum::<f64>();
        n += values.len() as f64;
    }
    (n > 0.0).then(|| Response { ratio: seen / true_, scatter: (square / n).sqrt() })
}

/// The amplitude of a wave whose place and length are known, read from the images without interrogation windows: the one
/// at which the whole half period of the first image, displaced by the wave, matches the second best.
///
/// The displacement is the same all along a column, so each column is shifted exactly, in Fourier space.
pub fn fit_amplitude(first: &Image, second: &Image, wave: &Wave, rows: (usize, usize)) -> f64 {
    let n = rows.1 - rows.0;
    let columns: Vec<usize> = (0..first.width()).filter(|&x| wave.holds(x as f64)).collect();
    // cross-spectrum of each column
    let spectra: Vec<Vec<(f64, f64)>> = columns
        .par_iter()
        .map(|&x| {
            let line = |image: &Image| -> Vec<f64> {
                let values: Vec<f64> = (rows.0..rows.1).map(|y| f64::from(image.get(x, y))).collect();
                let mean = values.iter().sum::<f64>() / n as f64;
                values.iter().map(|v| v - mean).collect()
            };
            let (a, b) = (line(first), line(second));
            let transform = |values: &[f64], k: usize| {
                values.iter().enumerate().fold((0.0, 0.0), |(re, im), (y, v)| {
                    let (sin, cos) = (2.0 * PI * ((k * y) % n) as f64 / n as f64).sin_cos();
                    (re + v * cos, im - v * sin)
                })
            };
            (0..n / 2)
                .map(|k| {
                    let ((ar, ai), (br, bi)) = (transform(&a, k), transform(&b, k));
                    (ar * br + ai * bi, ar * bi - ai * br)
                })
                .collect()
        })
        .collect();
    let unit = Wave { amplitude: wave.amplitude.signum(), ..*wave };
    let match_at = |amplitude: f64| -> f64 {
        spectra
            .iter()
            .zip(&columns)
            .map(|(spectrum, &x)| {
                let shift = 2.0 * PI * amplitude * unit.at(x as f64) / n as f64;
                spectrum
                    .iter()
                    .enumerate()
                    .map(|(k, (re, im))| {
                        let (sin, cos) = (shift * k as f64).sin_cos();
                        re * cos - im * sin
                    })
                    .sum::<f64>()
            })
            .sum()
    };
    // from coarse to fine, then a parabola through the best three
    let step = 0.01;
    let tried: Vec<f64> = (0..=500).into_par_iter().map(|k| match_at(step * f64::from(k))).collect();
    let best = (1..500).max_by(|&i, &j| tried[i].total_cmp(&tried[j])).expect("candidates");
    let (below, here, above) = (tried[best - 1], tried[best], tried[best + 1]);
    step * (best as f64 + 0.5 * (below - above) / (below - 2.0 * here + above))
}

/// Where a rising curve first reaches `level`, between its points. None if it starts above or never gets there.
pub fn crossing(points: &[(f64, f64)], level: f64) -> Option<f64> {
    points.windows(2).find(|p| p[0].1 < level && p[1].1 >= level && p[0].1 < p[1].1).and_then(|p| {
        let all_before_are_below = points[0].1 < level;
        all_before_are_below.then(|| p[0].0 + (p[1].0 - p[0].0) * (level - p[0].1) / (p[1].1 - p[0].1))
    })
}

/// Whether claimed uncertainties are true. Collects the errors of both components of any number of fields.
#[derive(Clone, Copy, Debug, Default)]
pub struct Coverage {
    one: f64,
    two: f64,
    claimed: f64,
    actual: f64,
    n: f64,
}

impl Coverage {
    /// Add the measured vectors at which the true displacement is known.
    pub fn add(&mut self, field: &VectorField, truth: impl Fn(f64, f64) -> Option<(f64, f64)>) {
        for k in (0..field.len()).filter(|&k| field.status[k].is_measured()) {
            let (x, y) = Belongs::Midway.midway(field, k);
            let Some((u, v)) = truth(x, y) else { continue };
            for (error, s) in [(field.u[k] - u, field.uncertainty_u[k]), (field.v[k] - v, field.uncertainty_v[k])] {
                let s = f64::from(s);
                if !s.is_nan() {
                    self.one += f64::from(u8::from(error.abs() <= s));
                    self.two += f64::from(u8::from(error.abs() <= 2.0 * s));
                    self.claimed += s * s;
                    self.actual += error * error;
                    self.n += 1.0;
                }
            }
        }
    }

    /// Share of the errors no larger than the claimed standard uncertainty; 68 % if errors are Gaussian.
    pub fn within_one(&self) -> f64 {
        self.one / self.n
    }

    /// Share no larger than twice as much; 95 %.
    pub fn within_two(&self) -> f64 {
        self.two / self.n
    }

    /// Root mean square of the claimed uncertainties in px.
    pub fn claimed(&self) -> f64 {
        (self.claimed / self.n).sqrt()
    }

    /// Root mean square of the errors in px.
    pub fn actual(&self) -> f64 {
        (self.actual / self.n).sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use pivrust::synthetic::{flow, Scene};
    use pivrust::{Status, VectorField};

    fn axis(n: usize, step: f64) -> Vec<f64> {
        (0..n).map(|k| 16.0 + step * k as f64).collect()
    }

    #[test]
    fn verdicts_count_right_and_wrong_vectors_on_both_sides_of_the_check() {
        let axis: Vec<f64> = (0..4).map(f64::from).collect();
        let mut field = VectorField::from_fn(axis.clone(), axis, |_, _| (0.0, 0.0));
        // wrong and above the limit, wrong but below it, right but above it, not measured, truth unknown
        (field.u[1], field.u[2], field.u[3]) = (5.0, 1.5, 0.9);
        field.correlation.iter_mut().for_each(|c| *c = 1.0);
        (field.correlation[1], field.correlation[3]) = (0.1, 0.1);
        field.status[4] = pivrust::Status::Masked;
        let checks = Checks { min_correlation: Some(0.5), ..Checks::none() };
        let mut found = Verdicts::default();
        found.add(&field, &checks, |x, y| (y < 3.0 || x > 0.0).then_some((0.0, 0.0)));
        assert_eq!(found, Verdicts { right: 12, right_rejected: 1, wrong: 2, wrong_kept: 1 });
        assert_eq!((found.false_alarms(), found.wrong_after()), (1.0 / 12.0, 1.0 / 12.0));
    }

    #[test]
    fn errors_separate_bias_from_scatter_and_leave_out_rejected_vectors() {
        let mut sign = 1.0;
        let mut field = VectorField::from_fn(axis(20, 8.0), axis(20, 8.0), |x, y| {
            sign = -sign;
            (0.01 * x + 0.1 + 0.05 * sign, 0.02 * y)
        });
        field.status[7] = Status::Rejected;
        field.u[7] = 99.0;
        let e = errors(&field, Belongs::Midway, |x, y| Some((0.01 * x, 0.02 * y)));
        assert_eq!(e.points, 399);
        assert!((e.right - 399.0 / 400.0).abs() < 1e-12);
        assert!((e.bias_u - 0.1).abs() < 1e-3);
        assert!((e.scatter - 0.05 / 2f64.sqrt()).abs() < 1e-4, "{}", e.scatter);
        assert!((e.rms - ((0.1f64.powi(2) + 0.05f64.powi(2)) / 2.0).sqrt()).abs() < 1e-3);
    }

    #[test]
    fn a_rotation_finds_its_own_centre() {
        let angle = 0.014;
        let turn = flow::rotation(130.3, 98.7, angle);
        let mut row = 0.0;
        let field = VectorField::from_fn(axis(24, 8.0), axis(24, 8.0), |x, y| {
            // a bias that depends on the row only
            row = 0.02 * (y * 1.7).sin();
            let (u, v) = turn(x, y);
            (u + row, v)
        });
        let r = rotation(&field, Belongs::Midway, angle, (0.0, 300.0));
        assert!((r.centre.0 - 130.3).abs() < 1e-6 && (r.centre.1 - 98.7).abs() < 0.5, "{:?}", r.centre);
        assert!(r.scatter < 1e-9 && (r.bias - 0.0141).abs() < 0.002, "{} {}", r.scatter, r.bias);
        let back = rotation(&field, Belongs::Midway, -angle, (0.0, 300.0));
        assert!((back.rms - r.rms).abs() < 1e-12, "the direction of rotation does not matter");
    }

    #[test]
    fn vectors_can_belong_to_the_first_positions() {
        // particles on circles: the vector from each first position to the second
        let angle = 0.1f64;
        let field = VectorField::from_fn(axis(20, 8.0), axis(20, 8.0), |x, y| {
            let (dx, dy) = (x - 80.0, y - 90.0);
            (dx * angle.cos() - dy * angle.sin() - dx, dx * angle.sin() + dy * angle.cos() - dy)
        });
        // seen from midway, the same motion is a pure rotation again
        let seen = 2.0 * (angle / 2.0).tan();
        let r = rotation(&field, Belongs::First, seen, (0.0, 300.0));
        assert!(r.rms < 1e-9 && (r.centre.0 - 80.0).abs() < 1e-6, "{r:?}");
        assert!(rotation(&field, Belongs::Midway, seen, (0.0, 300.0)).rms > 0.1);
        let turn = |x: f64, y: f64| Some((-seen * (y - 90.0), seen * (x - 80.0)));
        assert!(errors(&field, Belongs::First, turn).rms < 1e-9);
        assert!(errors(&field, Belongs::Midway, turn).rms > 0.1);
        let half = errors(&field, Belongs::Midway, |x, y| turn(x, y).filter(|_| x < 90.0));
        assert_eq!((half.points, half.right), (200, 1.0));
        assert!(errors(&field, Belongs::Midway, |x, _| Some((x, 0.0))).right < 0.2);
    }

    #[test]
    fn the_response_to_a_wave_is_the_ratio_of_the_integrals() {
        let wave = Wave { start: 40.0, half: 60.0, amplitude: -2.0 };
        let damped = |x: f64| if (40.0..100.0).contains(&x) { 0.8 * wave.at(x) } else { 5.0 };
        let mut sign = 1.0;
        let field = VectorField::from_fn(axis(59, 2.0), axis(20, 8.0), |x, _| {
            sign = -sign;
            (0.0, damped(x) + 0.1 * sign)
        });
        let r = response(&field, &wave, (0.0, 1000.0)).unwrap();
        assert!((r.ratio - 0.8).abs() < 0.01, "{}", r.ratio);
        assert!((r.scatter - 0.1).abs() < 0.01, "{}", r.scatter);
        assert!(response(&field, &Wave { start: 500.0, ..wave }, (0.0, 1000.0)).is_none());
    }

    #[test]
    fn the_amplitude_of_a_wave_is_read_from_the_images() {
        for wavelength in [40.0, 100.0] {
            let scene = Scene { width: 400, height: 400, density: 0.1, diameter: 2.0, noise: 0.01, ..Scene::default() };
            let (a, b) = scene.render(flow::sinusoid(1.7, wavelength));
            // sin(2 pi x / wavelength) starts to rise at whole wavelengths
            let wave = Wave { start: 200.0, half: wavelength / 2.0, amplitude: 1.0 };
            let found = fit_amplitude(&a, &b, &wave, (5, 395));
            assert!((found - 1.7).abs() < 0.03, "{wavelength}: {found}");
        }
    }

    #[test]
    fn a_threshold_is_found_between_the_points() {
        let points = [(20.0, 0.3), (30.0, 0.7), (40.0, 0.95), (60.0, 0.99)];
        assert!((crossing(&points, 0.9).unwrap() - 38.0).abs() < 1e-9);
        assert_eq!(crossing(&points, 0.2), None, "already above it at the first point");
        assert_eq!(crossing(&points, 1.1), None);
    }

    #[test]
    fn coverage_counts_errors_within_their_uncertainty() {
        let mut field =
            VectorField::from_fn(axis(10, 8.0), axis(1, 8.0), |x, _| (if x < 60.0 { 0.05 } else { 0.2 }, 0.0));
        field.uncertainty_u = vec![0.1; 10];
        field.uncertainty_v = vec![0.1; 10];
        let mut c = Coverage::default();
        c.add(&field, |x, _| (x < 200.0).then_some((0.0, 0.0)));
        c.add(&field, |_, _| None);
        // x = 16, 24 .. 88: six of ten are small in u, all of them in v
        assert!((c.within_one() - 0.8).abs() < 1e-12, "{}", c.within_one());
        assert!((c.within_two() - 1.0).abs() < 1e-12);
        assert!((c.claimed() - 0.1).abs() < 1e-7);
        assert!((c.actual() - ((6.0 * 0.0025 + 4.0 * 0.04) / 20.0f64).sqrt()).abs() < 1e-9);
    }
}
