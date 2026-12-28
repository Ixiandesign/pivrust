//! Images with particles at known places: the usual Monte Carlo tests.

use super::mean;
use crate::chart::{Axis, Chart, Line};
use crate::measure::{self, Belongs, Coverage, Errors};
use crate::report::{number, percent, Block, Check, Limit, Section};
use crate::row;
use pivrust::piv::{analyze, Pass, Settings};
use pivrust::synthetic::{flow, Scene};
use pivrust::validate::Checks;
use pivrust::{wofv, VectorField};
use rayon::prelude::*;
use std::error::Error;

type Outcome = Result<Section, Box<dyn Error>>;

pub fn axis(label: &'static str, ticks: &[f64]) -> Axis {
    Axis { label, ticks: ticks.to_vec(), ratio: false }
}

fn errors(field: &VectorField, truth: impl Fn(f64, f64) -> (f64, f64)) -> Errors {
    measure::errors(field, Belongs::Midway, |x, y| Some(truth(x, y)))
}

/// Bias and scatter for displacements between whole pixels.
pub fn subpixel() -> Outcome {
    let scene = Scene { noise: 0.01, ..Scene::default() };
    let shifts: Vec<f64> = (0..=20).map(|k| 0.1 * f64::from(k)).collect();
    let run = |diameter: f64| -> Result<Vec<Errors>, pivrust::Error> {
        shifts
            .par_iter()
            .map(|&shift| {
                let truth = flow::uniform(shift, 0.0);
                let (a, b) = Scene { diameter, seed: (shift * 10.0).round() as u64, ..scene }.render(truth);
                Ok(errors(&analyze(&a, &b, None, &Settings::default())?, truth))
            })
            .collect()
    };
    let (small, usual) = (run(1.0)?, run(2.5)?);
    let line = |name: &str, values: &[Errors], pick: fn(&Errors) -> f64| Line {
        name: name.into(),
        points: shifts.iter().copied().zip(values.iter().map(pick)).collect(),
    };
    let largest = |values: &[Errors]| values.iter().map(|e| e.bias_u.abs()).fold(0.0, f64::max);
    let scatter = |values: &[Errors]| mean(values.iter().map(|e| e.scatter));
    Ok(Section {
        title: "Displacements between whole pixels",
        blocks: vec![
            Block::Text(
                "Every PIV method has to measure displacements between whole pixels. The usual problem is **peak \
                 locking**: if the particle images are too small, the results drift towards whole numbers (Westerweel \
                 1997). For this test, images of 512 × 512 px with 0.04 particles per px and 1 % camera noise are \
                 displaced by 0 to 2 px. They are analysed with the default settings (windows of 64 and 32 px, two \
                 repetitions)."
                    .into(),
            ),
            Block::Chart(
                "subpixel_bias",
                "Bias against displacement for particle images of 1.0 and 2.5 px".into(),
                Chart {
                    x: axis("true displacement [px]", &[0.0, 0.5, 1.0, 1.5, 2.0]),
                    y: axis("bias [px]", &[-0.1, -0.05, 0.0, 0.05, 0.1]),
                    lines: vec![
                        line("particle images of 2.5 px", &usual, |e| e.bias_u),
                        line("of 1.0 px", &small, |e| e.bias_u),
                    ],
                    levels: vec![],
                },
            ),
            Block::Table {
                head: row!["Particle images", "Largest bias [px]", "Mean scatter [px]"],
                rows: vec![
                    row!["2.5 px", number(largest(&usual)), number(scatter(&usual))],
                    row!["1.0 px", number(largest(&small)), number(scatter(&small))],
                ],
            },
        ],
        checks: vec![
            Check::new("largest bias, particle images of 2.5 px [px]", largest(&usual), Limit::AtMost(0.005)),
            Check::new("mean scatter, particle images of 2.5 px [px]", scatter(&usual), Limit::AtMost(0.01)),
        ],
    })
}

/// Scatter for particle images of different size.
pub fn diameter() -> Outcome {
    let diameters = [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0];
    let single = Settings { passes: vec![Pass::new(32, 16)], refinements: 0, ..Settings::default() };
    let ways = [
        ("one correlation", single, 0.0),
        ("default settings", Settings::default(), 0.0),
        ("default, 10 % lost particles", Settings::default(), 0.1),
    ];
    let run = |settings: &Settings, lost: f64, diameter: f64| -> Result<f64, pivrust::Error> {
        let settings = Settings { checks: Checks::none(), uncertainty: false, ..settings.clone() };
        let mut off = Vec::new();
        for seed in 0..12u32 {
            let shift = 0.13 + 0.31 * f64::from(seed);
            let scene = Scene { diameter, lost, noise: 0.01, density: 0.03, seed: seed.into(), ..Scene::default() };
            let (a, b) = scene.render(flow::uniform(shift, -0.5 * shift));
            off.extend(analyze(&a, &b, None, &settings)?.u.iter().map(|u| u - shift));
        }
        // wrong peaks are another matter
        Ok(mean(off.into_iter().filter(|e| e.abs() < 1.0).map(|e| e * e)).sqrt())
    };
    let mut found = Vec::new();
    for (_, settings, lost) in &ways {
        found.push(diameters.par_iter().map(|&d| run(settings, *lost, d)).collect::<Result<Vec<f64>, _>>()?);
    }
    let best =
        |values: &[f64]| diameters[(0..values.len()).min_by(|&i, &j| values[i].total_cmp(&values[j])).unwrap_or(0)];
    let at = |values: &[f64], diameter: f64| values[diameters.iter().position(|&d| d == diameter).unwrap_or(0)];
    Ok(Section {
        title: "Size of the particle images",
        blocks: vec![
            Block::Text(
                "Textbooks recommend particle images of about 2 px, because smaller ones lock to whole pixels and \
                 larger ones have blunt correlation peaks (Willert and Gharib 1991; Raffel et al. 2018). This is true \
                 for a single correlation of undeformed windows, and the test confirms it. Repeated deformation \
                 removes most of the error that grows with the diameter. Particle images of up to 6 px then do no \
                 harm, unless particles are lost between the images. The test uses windows of 32 px, displacements of \
                 0.1 to 3.5 px, 0.03 particles per px and 1 % camera noise."
                    .into(),
            ),
            Block::Chart(
                "diameter",
                "Error against particle image diameter for three analyses".into(),
                Chart {
                    x: axis("particle image diameter [px]", &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]),
                    y: Axis {
                        label: "rms error [px]",
                        ticks: vec![0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5],
                        ratio: true,
                    },
                    lines: ways
                        .iter()
                        .zip(&found)
                        .map(|(way, values)| Line {
                            name: way.0.into(),
                            points: diameters.iter().copied().zip(values.iter().copied()).collect(),
                        })
                        .collect(),
                    levels: vec![],
                },
            ),
            Block::Table {
                head: row!["Analysis", "Best diameter [px]", "Error there [px]", "Error at 1 px", "Error at 6 px"],
                rows: ways
                    .iter()
                    .zip(&found)
                    .map(|(way, v)| {
                        row![way.0, best(v), number(at(v, best(v))), number(at(v, 1.0)), number(at(v, 6.0))]
                    })
                    .collect(),
            },
        ],
        checks: vec![
            Check::new("best diameter, one correlation [px]", best(&found[0]), Limit::AtLeast(1.5)),
            Check::new("best diameter, one correlation [px]", best(&found[0]), Limit::AtMost(2.5)),
            Check::new("error at 2.5 px, default settings [px]", at(&found[1], 2.5), Limit::AtMost(0.015)),
        ],
    })
}

/// Share of right correlation peaks against the number of particle pairs in a window.
pub fn particles() -> Outcome {
    let shift = 8.0;
    let settings = Settings {
        passes: vec![Pass::new(32, 32)],
        refinements: 0,
        max_displacement: Some(16),
        checks: Checks::none(),
        uncertainty: false,
        ..Settings::default()
    };
    let truth = flow::uniform(shift, 0.0);
    // particles that stay in the window, and particles that stay in the light sheet
    let stays = 1.0 - shift / 32.0;
    let run = |lost: f64| -> Result<Vec<(f64, f64)>, pivrust::Error> {
        [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0]
            .par_iter()
            .map(|&pairs| {
                let in_window = pairs / (stays * (1.0 - lost));
                let scene = Scene {
                    width: 1024,
                    height: 1024,
                    density: in_window / 1024.0,
                    lost,
                    light_sheet: false,
                    noise: 0.01,
                    seed: pairs as u64,
                    ..Scene::default()
                };
                let (a, b) = scene.render(truth);
                let field = analyze(&a, &b, None, &settings)?;
                let right = (0..field.len()).filter(|&k| (field.u[k] - shift).hypot(field.v[k]) < 1.0).count();
                Ok((pairs, right as f64 / field.len() as f64))
            })
            .collect()
    };
    let lines = [(0.0, "no particles lost"), (0.25, "25 % lost"), (0.5, "50 % lost")]
        .into_iter()
        .map(|(lost, name)| Ok(Line { name: name.into(), points: run(lost)? }))
        .collect::<Result<Vec<Line>, pivrust::Error>>()?;
    let at = |line: usize, pairs: f64| lines[line].points.iter().find(|p| p.0 == pairs).map_or(f64::NAN, |p| p.1);
    let rows = lines[0]
        .points
        .iter()
        .enumerate()
        .map(|(k, p)| {
            let mut row = row![p.0];
            row.extend(lines.iter().map(|l| percent(l.points[k].1)));
            row
        })
        .collect();
    Ok(Section {
        title: "Particles per window",
        blocks: vec![
            Block::Text(format!(
                "Keane and Adrian (1992) showed that the share of right vectors depends on a single number: the \
                 particle **pairs** in a window. This is the number of particles in the window, times the share that \
                 does not leave the window, times the share that does not leave the light sheet. More than seven pairs \
                 give over 95 % right vectors. In this test, a single correlation of 32 px windows, without any \
                 checks, has to find a displacement of 8 px, so {} of the particles stay in the window. Three \
                 different shares of the particles are lost. A vector is right if it is off by less than 1 px.",
                percent(stays)
            )),
            Block::Chart(
                "particles",
                "Share of right vectors against particle pairs per window".into(),
                Chart {
                    x: axis("particle pairs per window", &[0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0]),
                    y: axis("share of right vectors", &[0.0, 0.2, 0.4, 0.6, 0.8, 1.0]),
                    lines: lines.clone(),
                    levels: vec![(0.95, "95 %".into())],
                },
            ),
            Block::Table { head: row!["Pairs", "No particles lost", "25 % lost", "50 % lost"], rows },
            Block::Text(format!(
                "The rule holds with up to 25 % lost particles. If half of them are lost, seven pairs give only {}, \
                 because every lost particle also adds noise to the correlation. In that case, ten pairs are needed. \
                 An analysis with several passes needs fewer pairs, because the later passes follow the particles and \
                 the median test repairs single wrong vectors.",
                percent(at(2, 7.0))
            )),
        ],
        checks: vec![
            Check::new("right vectors with 7 pairs, no particles lost", at(0, 7.0), Limit::AtLeast(0.95)),
            Check::new("right vectors with 7 pairs, 25 % lost", at(1, 7.0), Limit::AtLeast(0.95)),
            Check::new("right vectors with 10 pairs, 50 % lost", at(2, 10.0), Limit::AtLeast(0.95)),
        ],
    })
}

/// Whether the claimed uncertainties are right on synthetic images.
pub fn uncertainty() -> Outcome {
    let usual = Scene { noise: 0.02, ..Scene::default() };
    let still = |_: f64, _: f64| (2.3, -1.6);
    let shear = |_: f64, y: f64| (0.03 * (y - 255.5), 0.0);
    let vortex = flow::lamb_oseen(255.5, 255.5, 2500.0, 80.0);
    type Flow<'a> = &'a (dyn Fn(f64, f64) -> (f64, f64) + Sync);
    let cases: [(&str, Scene, Flow); 8] = [
        ("usual images", usual, &still),
        ("no noise", Scene { noise: 0.0, ..usual }, &still),
        ("noise of 10 %", Scene { noise: 0.1, ..usual }, &still),
        ("20 % lost particles", Scene { lost: 0.2, ..usual }, &still),
        ("few particles, 0.015 per px", Scene { density: 0.015, ..usual }, &still),
        ("particle images of 5 px", Scene { diameter: 5.0, ..usual }, &still),
        ("shear of 0.03 px/px", usual, &shear),
        ("vortex", usual, &vortex),
    ];
    let mut rows = Vec::new();
    let mut shares = Vec::new();
    for (name, scene, truth) in cases {
        let fields: Vec<VectorField> = (0..4u64)
            .into_par_iter()
            .map(|seed| {
                let (a, b) = Scene { seed, ..scene }.render(truth);
                analyze(&a, &b, None, &Settings::default())
            })
            .collect::<Result<_, _>>()?;
        let mut c = Coverage::default();
        for field in &fields {
            c.add(field, |x, y| Some(truth(x, y)));
        }
        shares.push(c.within_one());
        rows.push(row![
            name,
            number(c.actual()),
            number(c.claimed()),
            percent(c.within_one()),
            percent(c.within_two())
        ]);
    }
    Ok(Section {
        title: "Uncertainty on synthetic images",
        blocks: vec![
            Block::Text(
                "Each vector has a standard uncertainty that is estimated from its correlation (Wieneke 2015). If this \
                 estimate is right, 68 % of the errors are no larger than the uncertainty, and 95 % are no larger than \
                 twice the uncertainty. The test uses the default settings and four image pairs per row. The usual \
                 images have 0.04 particles per px, particle images of 2.5 px and 2 % noise."
                    .into(),
            ),
            Block::Table {
                head: row!["Images", "Actual rms error [px]", "Reported [px]", "Within 1 σ (68 %)", "Within 2 σ (95 %)"],
                rows,
            },
            Block::Text(
                "The reported uncertainty follows the actual error over a range of more than a factor of ten, and it is 5 to 20 % too small."
                    .into(),
            ),
        ],
        checks: vec![
            Check::new("lowest share within 1 σ", shares.iter().copied().fold(1.0, f64::min), Limit::AtLeast(0.55)),
            Check::new("highest share within 1 σ", shares.iter().copied().fold(0.0, f64::max), Limit::AtMost(0.8)),
        ],
    })
}

/// Correlation against optical flow.
pub fn optical_flow() -> Outcome {
    let truth = flow::lamb_oseen(255.5, 255.5, 1500.0, 45.0);
    let inner = |field: VectorField| {
        // the same area for both: away from the edges of the images
        let columns = field.columns();
        let mut field = field;
        for k in 0..field.len() {
            let (x, y) = (field.x[k % columns], field.y[k / columns]);
            if !(32.0..480.0).contains(&x) || !(32.0..480.0).contains(&y) {
                field.status[k] = pivrust::Status::Masked;
            }
        }
        field
    };
    let mut rows = Vec::new();
    let mut correlation_is_better = true;
    let mut worst = 0.0f64;
    for noise in [0.0, 0.02, 0.05] {
        let (a, b) = Scene { noise, ..Scene::default() }.render(truth);
        let by_correlation = errors(&inner(analyze(&a, &b, None, &Settings::default())?), truth).rms;
        let by_flow = errors(&inner(wofv::analyze(&a, &b, None, &wofv::Settings::default())?), truth).rms;
        correlation_is_better &= by_correlation < by_flow;
        worst = worst.max(by_flow);
        rows.push(row![percent(noise), number(by_correlation), number(by_flow)]);
    }
    let verdict = if correlation_is_better {
        "In this smooth flow, correlation is more accurate at every noise level. Optical flow is meant for images with \
         structures that are too small for windows, and it gives a vector at every pixel."
    } else {
        "Which of the two is more accurate depends on the noise."
    };
    Ok(Section {
        title: "Correlation and optical flow",
        blocks: vec![
            Block::Text(format!(
                "Wavelet-based optical flow (Schmidt and Sutton 2019, 2020) is the second method in pivrust. It is a \
                 port of the solver in PIVlab, and the tests of the library compare the results of both. Here, \
                 correlation and optical flow analyse the same vortex (peak 3.4 px, core radius 45 px) with their \
                 default settings. {verdict}"
            )),
            Block::Table {
                head: row!["Camera noise", "Correlation, rms error [px]", "Optical flow, rms error [px]"],
                rows,
            },
        ],
        checks: vec![Check::new("optical flow, largest rms error [px]", worst, Limit::AtMost(0.1))],
    })
}
