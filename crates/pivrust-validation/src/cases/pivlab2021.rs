//! The tests that PIVlab was published with (Thielicke and Sonntag 2021), on images made from the parameters in the scripts
//! that belong to the paper (doi:10.6084/m9.figshare.13668593).

#[path = "../../../pivrust/src/numerics/random.rs"]
mod random;

use super::synthetic::axis;
use super::{mean, presets};
use crate::chart::{Chart, Line};
use crate::data::Store;
use crate::measure::Belongs;
use crate::others;
use crate::report::{number, Block, Check, Limit, Section};
use crate::row;
use pivrust::piv::{analyze, analyze_ensemble, Pass, Settings};
use pivrust::preprocess::{apply, Step};
use pivrust::statistics::Statistics;
use pivrust::synthetic::flow;
use pivrust::validate::Checks;
use pivrust::{Image, VectorField};
use random::Random;
use rayon::prelude::*;
use std::error::Error;

/// Particle images as the scripts make them.
struct Recipe {
    /// Rows and columns of the images.
    size: usize,
    particles: usize,
    /// Mean and standard deviation of the particle image diameter in px.
    diameter: (f64, f64),
    /// Change of brightness between the images, as the paper counts it: 0.25 is its "25 % particle loss".
    loss: f64,
    /// Variance of the camera noise; full scale is 1.
    variance: f64,
    /// Each pixel of the second image is read up to this far left or right of its place.
    jitter: f64,
}

impl Recipe {
    /// Two images with 256 grey levels of particles that move by `flow` px, which belongs midway.
    fn render(&self, seed: u64, flow: impl Fn(f64, f64) -> (f64, f64)) -> (Image, Image) {
        let mut random = Random::new(seed);
        let mut images = [vec![0.0f64; self.size * self.size], vec![0.0f64; self.size * self.size]];
        let jitter: Vec<f64> = images[1].iter().map(|_| self.jitter * (2.0 * random.uniform() - 1.0)).collect();
        for _ in 0..self.particles {
            let (p, q) = (random.normal(), random.normal());
            let share = 0.5 + self.loss / 2.0;
            let depth = [share * p + (1.0 - share) * q, share * q + (1.0 - share) * p];
            let d = (self.diameter.0 + self.diameter.1 * random.normal()).max(0.0);
            let (x, y) = (random.uniform() * self.size as f64, random.uniform() * self.size as f64);
            let (u, v) = flow(x, y);
            for (k, image) in images.iter_mut().enumerate() {
                let side = k as f64 - 0.5;
                let (x, y) = (x + side * u, y + side * v);
                let light = (-0.333f64.powi(2) / (0.125 * depth[k] * depth[k])).exp();
                let reach = |c: f64| {
                    let end = ((c + d / 2.0).ceil() + 1.0).clamp(0.0, self.size as f64) as usize;
                    ((c - d / 2.0).floor().max(0.0) as usize).min(end)..end
                };
                for row in reach(y) {
                    for column in reach(x) {
                        let at = row * self.size + column;
                        let dx = column as f64 - x + if k == 1 { jitter[at] } else { 0.0 };
                        let dy = row as f64 - y;
                        image[at] += light * (-8.0 * (dx * dx + dy * dy) / (d * d)).exp();
                    }
                }
            }
        }
        let [a, b] = images.map(|image| {
            let grey = |v: f64| (v.clamp(0.0, 1.0) * 255.0).round() / 255.0;
            let mut noisy = image.into_iter().map(|v| grey(grey(v) + self.variance.sqrt() * random.normal()) as f32);
            Image::from_fn(self.size, self.size, |_, _| noisy.next().unwrap_or(0.0))
        });
        (a, b)
    }
}

/// How many qualities of images there are.
const QUALITIES: usize = 6;
/// Displacements in px along `y`: 25 values from 0 to 3.79, of which the paper has 500.
const SHIFTS: usize = 25;

/// Mean absolute bias, mean scatter and share of wrong vectors for one set of images.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Score {
    bias: f64,
    scatter: f64,
    wrong: f64,
}

/// The displacement along `y` against `shift`, without the outermost vectors, like in the paper. A vector is wrong if it is
/// off by more than 1 px.
fn score(field: &VectorField, shift: f64) -> Score {
    let (rows, columns) = (field.rows(), field.columns());
    let off: Vec<f64> = (0..field.len())
        .filter(|&k| (1..rows - 1).contains(&(k / columns)) && (1..columns - 1).contains(&(k % columns)))
        .map(|k| field.v[k] - shift)
        .collect();
    // an empty vector is a wrong one
    let wrong = mean(off.iter().map(|e| if e.abs() <= 1.0 { 0.0 } else { 1.0 }));
    let off: Vec<f64> = off.into_iter().filter(|e| !e.is_nan()).collect();
    let bias = mean(off.iter().copied());
    Score { bias: bias.abs(), scatter: mean(off.iter().map(|e| (e - bias).powi(2))).sqrt(), wrong }
}

fn average(scores: &[Score]) -> Score {
    Score {
        bias: mean(scores.iter().map(|s| s.bias)),
        scatter: mean(scores.iter().map(|s| s.scatter)),
        wrong: mean(scores.iter().map(|s| s.wrong)),
    }
}

fn shift(k: usize) -> f64 {
    3.7924 * k as f64 / (SHIFTS - 1) as f64
}

/// Images with more and more noise and changes of brightness.
pub fn robustness(store: &Store) -> Result<Section, Box<dyn Error>> {
    let clear = |image: &Image| apply(image, &[Step::Clahe { tile: 20, clip: 0.01 }]);
    let ways: Vec<(String, Settings)> = presets()
        .into_iter()
        .map(|(name, settings)| {
            let passes = vec![Pass::new(64, 32), Pass::new(32, 16), Pass::new(24, 12)];
            (format!("pivrust, {name}"), Settings { passes, checks: Checks::none(), uncertainty: false, ..settings })
        })
        .collect();
    let mut table: Vec<(String, Vec<Score>)> = ways.iter().map(|w| (w.0.clone(), Vec::new())).collect();
    for quality in 0..QUALITIES {
        let worse = quality as f64;
        let recipe = Recipe {
            size: 600,
            particles: 30_000,
            diameter: (3.0, 0.5),
            loss: 0.05 * worse,
            variance: 0.005 * worse,
            jitter: 0.5,
        };
        let scores: Vec<Vec<Score>> = (0..SHIFTS)
            .into_par_iter()
            .map(|k| -> Result<Vec<Score>, pivrust::Error> {
                let seed = (100 * quality + k) as u64;
                // the sideways motion is another one in every pair
                let across = 2.0 * Random::new(1000 + seed).uniform() - 1.0;
                let pair = recipe.render(seed, flow::uniform(across, shift(k)));
                store.save(&format!("made/robustness/{quality}_{k:02}"), &pair)?;
                let (a, b) = (clear(&pair.0)?, clear(&pair.1)?);
                ways.iter().map(|(_, settings)| Ok(score(&analyze(&a, &b, None, settings)?, shift(k)))).collect()
            })
            .collect::<Result<_, _>>()?;
        for (way, (_, found)) in table.iter_mut().enumerate() {
            found.push(average(&scores.iter().map(|s| s[way]).collect::<Vec<_>>()));
        }
    }
    for level in ["standard", "high", "extreme"] {
        let of_quality = |quality| -> Result<Vec<Score>, Box<dyn Error>> {
            let all = others::numbers("PIVlab", &format!("robustness_{level}"))?;
            let these = all.iter().filter(|n| n[0] == quality as f64);
            Ok(these.map(|n| Score { bias: n[2], scatter: n[3], wrong: n[4] }).collect())
        };
        let found = (0..QUALITIES).map(of_quality).collect::<Result<Vec<_>, _>>()?;
        if found.iter().all(|s| s.len() == SHIFTS) {
            table.push((format!("PIVlab, {level}"), found.iter().map(|s| average(s)).collect()));
        }
    }
    let of = |name: &str| table.iter().find(|t| t.0 == name).map(|t| &t.1);
    let worst = |name: &str| of(name).map_or(f64::NAN, |v| v[QUALITIES - 1].wrong);
    let lines = ["pivrust, default", "pivrust, accurate", "PIVlab, extreme"]
        .into_iter()
        .filter_map(|name| {
            let points = of(name)?.iter().enumerate().map(|(k, s)| (5.0 * k as f64, 100.0 * s.wrong)).collect();
            Some(Line { name: name.into(), points })
        })
        .collect();
    let cells = |name: &str, bias: [f64; 2], scatter: [f64; 2], wrong: f64| {
        row![name, number(bias[0]), number(bias[1]), number(scatter[0]), number(scatter[1]), format!("{wrong:.2} %")]
    };
    let mut rows: Vec<Vec<String>> = table
        .iter()
        .map(|(name, s)| {
            let (first, last) = (s[0], s[QUALITIES - 1]);
            cells(name, [first.bias, last.bias], [first.scatter, last.scatter], 100.0 * last.wrong)
        })
        .collect();
    // from the file with the results that belongs to the paper
    rows.push(cells("published: PIVlab, standard", [0.0154, 0.0311], [0.0201, 1.3303], 4.6214));
    rows.push(cells("published: PIVlab, extreme", [0.0028, 0.0121], [0.0176, 0.4153], 1.1652));
    rows.push(cells("published: a commercial program", [0.0238, 0.0483], [0.0213, 0.8396], 2.1314));
    Ok(Section {
        title: "Noise and lost particles",
        blocks: vec![
            Block::Text(format!(
                "This is the test that the authors of PIVlab use for its correlation settings (Thielicke and Sonntag \
                 2021, section 2.2). The images are created again from the parameters in the scripts of the paper. \
                 They have 600 × 600 px and 30000 particles of 3 ± 0.5 px, most of them faint, which move by 0 to 3.8 \
                 px along `y`. There are six levels of image quality. From the first to the last, the noise grows to a \
                 variance of 0.025 (16 % of full scale), and the brightness of the particles changes more and more \
                 between the images, which the paper calls 25 % loss.\n\nThe windows are 64, 32 and 24 px, after \
                 contrast equalisation with tiles of 20 px. No vectors are rejected, and those off by more than 1 px \
                 count as wrong. There are {SHIFTS} pairs per quality, compared with 500 in the paper. The faint glow \
                 behind the particles in the paper is left out."
            )),
            Block::Chart(
                "robustness",
                "Share of wrong vectors against image quality".into(),
                Chart {
                    x: axis("loss [%], with noise of variance 0 to 0.025", &[0.0, 5.0, 10.0, 15.0, 20.0, 25.0]),
                    y: axis("wrong vectors [%]", &[0.0, 1.0, 2.0, 3.0, 4.0, 5.0]),
                    lines,
                    levels: vec![],
                },
            ),
            Block::Table {
                head: row![
                    "Analysis",
                    "Bias, first quality [px]",
                    "Bias, last",
                    "Scatter, first [px]",
                    "Scatter, last",
                    "Wrong, last"
                ],
                rows,
            },
        ],
        checks: vec![
            Check::new(
                "wrong vectors in the poorest images, default",
                worst("pivrust, default"),
                Limit::AtMost(0.0462),
            ),
            Check::new(
                "wrong vectors in the poorest images, accurate",
                worst("pivrust, accurate"),
                Limit::AtMost(0.0213),
            ),
        ],
    })
}

/// The flow of the ensemble test: two vortices that turn against each other.
fn vortices(x: f64, y: f64) -> (f64, f64) {
    let (a, b) = (flow::rankine(100.0, 100.0, 5.0, 65.0)(x, y), flow::rankine(300.0, 300.0, 5.0, 65.0)(x, y));
    (a.0 - b.0, a.1 - b.1)
}

/// Mean and standard deviation of the error of the speed, as the paper gives them.
fn speed_error(field: &VectorField, belongs: Belongs) -> (f64, f64) {
    let off: Vec<f64> = (0..field.len())
        .filter(|&k| !field.u[k].is_nan())
        .map(|k| {
            let (x, y) = belongs.midway(field, k);
            let (u, v) = vortices(x, y);
            field.u[k].hypot(field.v[k]) - u.hypot(v)
        })
        .collect();
    let bias = mean(off.iter().copied());
    (bias, mean(off.iter().map(|e| (e - bias).powi(2))).sqrt())
}

/// A steady flow with hardly any particles.
pub fn ensemble(store: &Store) -> Result<Section, Box<dyn Error>> {
    let recipe = Recipe { size: 400, particles: 39, diameter: (5.0, 1.5), loss: 0.0, variance: 0.001, jitter: 0.0 };
    let pairs: Vec<(Image, Image)> = (0..75).into_par_iter().map(|seed| recipe.render(seed, vortices)).collect();
    for (k, pair) in pairs.iter().enumerate() {
        store.save(&format!("made/ensemble/{k:02}"), pair)?;
    }
    let settings = Settings {
        passes: vec![Pass::new(64, 32); 2],
        checks: Checks::none(),
        uncertainty: false,
        ..Settings::default()
    };
    let mut statistics = Statistics::default();
    for (a, b) in &pairs {
        statistics.add(&analyze(a, b, None, &settings)?)?;
    }
    let single = speed_error(&statistics.finish(1)?.mean, Belongs::Midway);
    let field = analyze_ensemble(pairs.len(), |k| Ok(pairs[k].clone()), None, &settings)?;
    let together = speed_error(&field, Belongs::Midway);
    let cell = |(bias, scatter): (f64, f64)| format!("{bias:.2} ± {scatter:.2} px").replace('-', "−");
    let other = |case: &str| -> Result<String, Box<dyn Error>> {
        Ok(others::raw_field("PIVlab", case)?.map_or("–".into(), |f| cell(speed_error(&f, Belongs::First))))
    };
    Ok(Section {
        title: "Very few particles: ensemble correlation",
        blocks: vec![
            Block::Text(
                "This is the test that the authors of PIVlab use for ensemble correlation (Thielicke and Sonntag 2021, \
                 section 2.1). The images are again created from the script of the paper: 75 pairs of 400 × 400 px \
                 with only 39 particles each, which is less than one per window of 64 px. They show a steady flow of \
                 two vortices of 5 px that turn in opposite directions. No single pair can be analysed. Adding up the \
                 correlations of all pairs before looking for the peak (Meinhart et al. 2000) recovers the flow. The \
                 windows are 64 px in two passes, without any checks."
                    .into(),
            ),
            Block::Table {
                head: row!["Error of the speed, mean ± standard deviation", "pivrust", "PIVlab, same images", "PIVlab, published"],
                rows: vec![
                    row!["mean of the 75 fields", cell(single), other("ensemble_single")?, "−1.58 ± 1.42 px"],
                    row!["ensemble correlation", cell(together), other("ensemble_together")?, "−0.33 ± 0.57 px"],
                ],
            },
        ],
        checks: vec![
            Check::new("bias of the ensemble [px]", together.0.abs(), Limit::AtMost(0.33)),
            Check::new("scatter of the ensemble [px]", together.1, Limit::AtMost(0.57)),
        ],
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const CLEAN: Recipe =
        Recipe { size: 128, particles: 1500, diameter: (3.0, 0.5), loss: 0.0, variance: 0.0, jitter: 0.0 };

    fn difference(a: &Image, b: &Image) -> f64 {
        mean(a.data().iter().zip(b.data()).map(|(a, b)| f64::from((a - b).abs())))
    }

    #[test]
    fn without_motion_and_loss_both_images_are_the_same() {
        let still = flow::uniform(0.0, 0.0);
        let (a, b) = CLEAN.render(1, still);
        assert_eq!(a.data(), b.data());
        // particles per px, times the area of a spot, times the mean light exp(-sqrt(2 c / variance)) of a normal depth
        let light = (-(2.0f64 * 0.333 * 0.333 / 0.125 / 0.5).sqrt()).exp();
        let expected = 1500.0 / 128.0 / 128.0 * std::f64::consts::PI * 9.25 / 8.0 * light;
        let brightness = mean(a.data().iter().map(|&v| f64::from(v)));
        assert!((brightness / expected - 1.0).abs() < 0.1, "{brightness} {expected}");
        let (c, d) = Recipe { loss: 0.25, ..CLEAN }.render(1, still);
        let (e, f) = Recipe { variance: 0.01, ..CLEAN }.render(1, still);
        assert!(difference(&c, &d) > 0.005 && difference(&e, &f) > 0.02);
    }

    #[test]
    fn whole_pixels_move_the_image() {
        let (a, b) = CLEAN.render(2, flow::uniform(2.0, 4.0));
        // away from the edges
        for (x, y) in [(40, 40), (64, 50), (90, 80), (77, 33)] {
            assert_eq!(a.get(x, y), b.get(x + 2, y + 4), "at {x}, {y}");
        }
    }

    #[test]
    fn scores_ignore_the_outermost_vectors() {
        let axis: Vec<f64> = (0..4).map(f64::from).collect();
        let mut field = VectorField::from_fn(axis.clone(), axis, |_, _| (9.0, 2.5));
        field.v[0] = 50.0;
        assert_eq!(score(&field, 2.0), Score { bias: 0.5, scatter: 0.0, wrong: 0.0 });
        field.v[5] = 6.5;
        let s = score(&field, 2.0);
        assert_eq!((s.bias, s.wrong), (1.5, 0.25));
        field.v[5] = f64::NAN;
        assert_eq!(score(&field, 2.0), Score { bias: 0.5, scatter: 0.0, wrong: 0.25 });
    }
}
