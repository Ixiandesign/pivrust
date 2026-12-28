//! Images of the International PIV Challenge.

use super::{mean, presets};
use crate::chart::{Axis, Chart, Line};
use crate::data::{Store, CASE_A4, CASE_F};
use crate::measure::{crossing, fit_amplitude, response, rotation, Belongs, Rotation, Wave};
use crate::others;
use crate::report::{number, percent, Block, Check, Limit, Section};
use crate::row;
use pivrust::io::read_image;
use pivrust::piv::{analyze, Interpolation, Pass, Settings, Weighting};
use pivrust::{Image, VectorField};
use std::error::Error;
use std::time::Instant;

type Outcome = Result<Section, Box<dyn Error>>;

/// 10 pi / 9 rad/s during 4 ms.
const ANGLE: f64 = 10.0 * std::f64::consts::PI / 9.0 * 0.004;

/// The two photographs of the rotating disc.
pub fn disc(store: &Store) -> Result<[Image; 2], Box<dyn Error>> {
    let archive = store.get(&CASE_F)?;
    let load = |name: &str| -> Result<Image, Box<dyn Error>> {
        let entry = format!("images/TIFF/{name}");
        Ok(read_image(&store.unpack(&archive, &[&entry])?)?)
    };
    Ok([load("F_00001.tif")?, load("F_00002.tif")?])
}

/// Case F of 2014: photographs, not drawings.
pub fn case_f(store: &Store) -> Outcome {
    let [a, b] = disc(store)?;
    let judge = |field: &VectorField, belongs: Belongs| rotation(field, belongs, ANGLE, (32.0, 992.0));
    let cells = |name: String, r: &Rotation, time: String| {
        row![
            name,
            number(r.rms),
            number(r.bias),
            number(r.scatter),
            if r.claimed.is_nan() { "–".into() } else { number(r.claimed) },
            format!("{:.2}, {:.2}", r.centre.0, r.centre.1),
            time
        ]
    };
    let mut rows = Vec::new();
    let mut found = Vec::new();
    for (name, settings) in presets() {
        let start = Instant::now();
        let field = analyze(&a, &b, None, &settings)?;
        let time = start.elapsed().as_secs_f64();
        let r = judge(&field, Belongs::Midway);
        rows.push(cells(format!("pivrust, {name}"), &r, format!("{:.2} s", time)));
        found.push(r);
    }
    for (name, belongs) in others::PROGRAMS {
        if let Some(field) = others::field(name, "case_f")? {
            rows.push(cells(name.into(), &judge(&field, belongs), "–".into()));
        }
    }
    let mut kernels = Vec::new();
    for (name, interpolation, published) in [
        ("linear", Interpolation::Linear, "0.053"),
        ("cubic B-spline", Interpolation::Cubic, "0.012"),
        ("sinc, 8 × 8 px", Interpolation::Sinc, "0.0025"),
    ] {
        let field = analyze(&a, &b, None, &Settings { interpolation, ..Settings::default() })?;
        let r = judge(&field, Belongs::Midway);
        kernels.push(row![name, number(r.bias), number(r.scatter), published]);
    }
    Ok(Section {
        title: "Photographs of a rotating disc",
        blocks: vec![
            Block::Text(
                "Case F of the 4th International PIV Challenge (Kähler et al. 2016) consists of two photographs of a \
                 disc covered with particles. The disc turns by 10π/9 rad/s, and the photographs were taken 4 ms \
                 apart. The camera, its noise and its pixels are real, and the displacement of up to 7 px is known \
                 everywhere. As in the paper, the centre is fitted, and only vectors within 32 to 992 px count. The \
                 true `u` is constant along a row. The mean deviation in a row is therefore the **bias**, and the \
                 standard deviation there is the **scatter**. The participants in the paper reached a scatter of 0.05 \
                 to 0.1 px with their own settings, several of them with windows of similar size. All programs in the \
                 table found a vector at every point."
                    .into(),
            ),
            Block::Table {
                head: row!["Analysis", "Rms error [px]", "Bias of u [px]", "Scatter of u [px]", "Reported uncertainty [px]", "Centre x, y [px]", "Time"],
                rows,
            },
            Block::Text(
                "All rows end with windows of 32 px, placed every 16 px. Most of the bias comes from the interpolation \
                 of the images when the windows are deformed. Astarita and Cardone (2005) give the largest bias of \
                 several interpolation methods on synthetic images. The order is the same here:"
                    .into(),
            ),
            Block::Table {
                head: row!["Interpolation", "Bias here [px]", "Scatter here [px]", "Bias in the paper [px]"],
                rows: kernels,
            },
        ],
        checks: vec![
            Check::new("rms error, default [px]", found[1].rms, Limit::AtMost(0.045)),
            Check::new("bias, default [px]", found[1].bias, Limit::AtMost(0.008)),
            Check::new("rms error, accurate [px]", found[2].rms, Limit::AtMost(0.04)),
            Check::new("reported uncertainty over scatter, default", found[1].claimed / found[1].scatter, Limit::AtLeast(0.75)),
        ],
    })
}

/// The right half of case A4: waves of `v` along `x`. Half periods from left to right, their number and amplitude.
const HALVES: [(f64, usize, f64); 9] = [
    (200.0, 1, 2.7),
    (100.0, 1, 1.8),
    (55.0, 3, 1.6),
    (40.0, 3, 2.1),
    (30.0, 3, 1.9),
    (20.0, 5, 1.7),
    (14.0, 5, 1.8),
    (12.0, 7, 1.6),
    (10.0, 7, 1.5),
];

/// All half periods in image coordinates.
fn waves() -> Vec<Wave> {
    let mut start = 999.0;
    let mut sign = -1.0;
    let mut all = Vec::new();
    for (half, count, amplitude) in HALVES {
        for _ in 0..count {
            all.push(Wave { start, half, amplitude: sign * amplitude });
            start += half;
            sign = -sign;
        }
    }
    all
}

/// Response against wavelength, from short to long, and the scatter averaged over all wavelengths.
fn curve(field: &VectorField, block: usize) -> (Vec<(f64, f64)>, f64) {
    let rows = (400.0 * block as f64 + 32.0, 400.0 * block as f64 + 367.0);
    let mut points = Vec::new();
    let mut scatter = Vec::new();
    for (half, ..) in HALVES.iter().rev() {
        // large windows do not reach the last waves at the edge of the image
        let each: Vec<_> =
            waves().iter().filter(|w| w.half == *half).filter_map(|w| response(field, w, rows)).collect();
        points.push((2.0 * half, mean(each.iter().map(|r| r.ratio))));
        scatter.push(mean(each.iter().map(|r| r.scatter)));
    }
    (points, mean(scatter))
}

/// Case A4 of 2005: how small a structure can be.
pub fn case_a4(store: &Store) -> Outcome {
    let archive = store.get(&CASE_A4)?;
    let load = |name: &str| -> Result<Image, Box<dyn Error>> { Ok(read_image(&store.unpack(&archive, &[name])?)?) };
    let (a, b) = (load("A4001_a.tif")?, load("A4001_b.tif")?);

    // the paper gives the wavelengths; the amplitudes come from the images of the block without noise
    let mut largest = 0.0f64;
    for wave in waves() {
        let found = fit_amplitude(&a, &b, &wave, (5, 395));
        largest = largest.max((found / wave.amplitude.abs() - 1.0).abs());
    }

    let settings = |last: Pass, weighting: Weighting| {
        let mut passes = vec![Pass::new(64, 32), Pass::new(32, 16)];
        passes.push(last);
        Settings { passes, weighting, uncertainty: false, ..Settings::default() }
    };
    let runs = [
        ("32 px windows", settings(Pass::new(32, 4), Weighting::Uniform)),
        ("32 px, Gaussian weights", settings(Pass::new(32, 4), Weighting::Gaussian)),
        ("16 px windows", settings(Pass::new(16, 4), Weighting::Uniform)),
        ("16 px, Gaussian weights", settings(Pass::new(16, 4), Weighting::Gaussian)),
        ("16 px windows, every 8 px", settings(Pass::new(16, 8), Weighting::Uniform)),
    ];
    let mut lines = Vec::new();
    let mut table = Vec::new();
    let mut cut_off = Vec::new();
    let mut locked = f64::NAN;
    let cells = |name: String, field: &VectorField| {
        let mut cells = row![name];
        for block in 0..3 {
            let (points, scatter) = curve(field, block);
            let reached = crossing(&points, 0.9).map_or("–".into(), |w| format!("{w:.0}"));
            cells.push(format!("{reached} ({scatter:.2})"));
        }
        cells
    };
    for (k, (name, settings)) in runs.into_iter().enumerate() {
        let field = analyze(&a, &b, None, &settings)?;
        let (points, _) = curve(&field, 0);
        cut_off.push(crossing(&points, 0.9).unwrap_or(f64::NAN));
        if k < 3 {
            lines.push(Line { name: name.into(), points });
        }
        if k == 0 {
            // waves of 110 px, far longer than the window
            locked = curve(&field, 3).0[6].1;
        }
        table.push(cells(format!("pivrust, {name}"), &field));
    }
    for (name, _) in others::PROGRAMS {
        if let Some(field) = others::field(name, "a4")? {
            table.push(cells(format!("{name}, 16 px windows, every 8 px"), &field));
        }
    }
    Ok(Section {
        title: "The smallest structures",
        blocks: vec![
            Block::Text(format!(
                "Case A4 of the 3rd International PIV Challenge (Stanislas et al. 2008) contains waves of 20 to 400 px \
                 in one image. A window averages over the waves inside it, so an analysis shows only part of the \
                 amplitude of short waves. The paper defines the **cut-off** as the wavelength at which 90 % of the \
                 amplitude remains. The best five participants, who used iterative window deformation as pivrust does, \
                 reached 22, 27, 28, 29 and 32 px. Most others reached 33 to 56 px, and the last two over 100 \
                 px.\n\nThe true field was not published as numbers. The wavelengths are given in the paper. The \
                 amplitudes were read from the images by matching each half period as a whole, without windows. They \
                 are multiples of 0.1 px to within {}.",
                percent(largest)
            )),
            Block::Chart(
                "resolution",
                "Share of the amplitude that is seen against wavelength".into(),
                Chart {
                    x: Axis {
                        label: "wavelength [px]",
                        ticks: vec![20.0, 30.0, 40.0, 60.0, 100.0, 200.0, 400.0],
                        ratio: true,
                    },
                    y: Axis {
                        label: "share of the amplitude seen",
                        ticks: vec![-0.8, -0.4, 0.0, 0.4, 0.8, 1.2],
                        ratio: false,
                    },
                    lines,
                    levels: vec![(0.9, "cut-off, 90 %".into())],
                },
            ),
            Block::Text(
                "The table gives the cut-off in px and, in brackets, the scatter in px averaged over all wavelengths. \
                 The columns are three blocks of the image. Vectors are 4 px apart unless stated otherwise:"
                    .into(),
            ),
            Block::Table {
                head: row!["Analysis", "Clean", "3 % noise, 20 % lost", "3 % noise, 60 % lost"],
                rows: table,
            },
            Block::Text(format!(
                "Smaller windows and Gaussian weights resolve smaller structures, but they scatter more when many \
                 particles are lost. With uniform windows, waves a little shorter than the window appear **upside \
                 down** (below 0 in the chart). This happens whenever an average covers one to two waves. It does not \
                 happen with Gaussian weights. If you expect structures smaller than the window, use Gaussian weights \
                 or smaller windows.\n\nIn a fourth block, the particle images are only 0.6 px wide, and displacements \
                 lock to whole pixels. Waves of 110 px with an amplitude of 1.6 px come out {locked:.2} times as high \
                 as they are. Blurring the images only softens this effect, so it is better to record larger particle \
                 images."
            )),
        ],
        checks: vec![
            Check::new("amplitudes read from the images, largest deviation", largest, Limit::AtMost(0.02)),
            Check::new("cut-off, 32 px windows [px]", cut_off[0], Limit::AtMost(65.0)),
            Check::new("cut-off, 32 px windows with Gaussian weights [px]", cut_off[1], Limit::AtMost(45.0)),
            Check::new("cut-off, 16 px windows [px]", cut_off[2], Limit::AtMost(40.0)),
            Check::new("cut-off, 16 px windows with Gaussian weights [px]", cut_off[3], Limit::AtMost(27.0)),
        ],
    })
}
