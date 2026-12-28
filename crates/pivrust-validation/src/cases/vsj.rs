//! The standard images of the Visualization Society of Japan.

use crate::data::{Store, VSJ_IMAGES, VSJ_TRUTH};
use crate::measure::{errors, Belongs, Errors, Verdicts};
use crate::others;
use crate::report::{number, percent, Block, Check, Limit, Section};
use crate::row;
use pivrust::io::read_image;
use pivrust::piv::{analyze, Pass, Settings};
use pivrust::sample::value_at;
use pivrust::synthetic::{flow, Scene};
use pivrust::validate::Checks;
use pivrust::VectorField;
use std::error::Error;

/// What differs between the cases, and the images per second.
const CASES: [(&str, f64); 8] = [
    ("01 reference", 30.0),
    ("02 large displacement, up to 46 px", 10.0),
    ("03 small displacement", 90.0),
    ("04 many particles, 10000", 30.0),
    ("05 few particles, 1000", 30.0),
    ("06 particle images of one size", 30.0),
    ("07 large particle images, 10 px", 30.0),
    ("08 strong out-of-plane motion", 30.0),
];

/// The true velocities in px/s on the pixel grid of the images.
fn truth(text: &str) -> Result<VectorField, Box<dyn Error>> {
    // lines of i, j, u, v, w for each i and each j from 4 in steps of 8; the origin is the lower left corner
    let axis: Vec<f64> = (0..32).map(|k| 4.0 + 8.0 * f64::from(k)).collect();
    let mut field = VectorField::from_fn(axis.clone(), axis, |_, _| (f64::NAN, f64::NAN));
    for line in text.lines().filter(|l| !l.starts_with(';') && !l.trim().is_empty()) {
        let v: Vec<f64> = line.split_whitespace().map(str::parse).collect::<Result<_, _>>()?;
        let [i, j, u, w] = v[..4] else { return Err("a line needs five numbers".into()) };
        let k = field.index((i as usize - 4) / 8, 31 - (j as usize - 4) / 8);
        (field.u[k], field.v[k]) = (u, -w);
    }
    if field.u.iter().any(|u| u.is_nan()) {
        return Err("velocities are missing".into());
    }
    Ok(field)
}

/// The true displacement in px. It is known up to 4 px from the edges; a window needs 12.
fn displacement(truth: &VectorField, rate: f64, x: f64, y: f64) -> Option<(f64, f64)> {
    let inside = |c: f64| (12.0..=244.0).contains(&c);
    let at = |values: &[f64]| value_at(truth, values, x, y).map(|v| v / rate);
    if inside(x) && inside(y) {
        at(&truth.u).zip(at(&truth.v))
    } else {
        None
    }
}

fn settings(rate: f64) -> Settings {
    let mut passes = vec![Pass::new(64, 32), Pass::new(32, 16), Pass::new(24, 12)];
    if rate < 30.0 {
        passes.insert(0, Pass::new(128, 32));
    }
    Settings { passes, checks: Checks::none(), ..Settings::default() }
}

/// What the median test does to right and to wrong vectors.
pub fn checks(store: &Store) -> Result<Section, Box<dyn Error>> {
    let published = Checks { median_threshold: Some(2.0), median_noise: 0.1, ..Checks::default() };
    let tests = [published, Checks::default()];
    let mut rows = Vec::new();
    let mut row = |name: &str, found: [Verdicts; 2]| {
        let before = found[0].wrong as f64 / (found[0].wrong + found[0].right) as f64;
        let mut cells = row![name, percent(before)];
        for f in found {
            cells.extend(row![percent(f.false_alarms()), percent(f.wrong_after())]);
        }
        rows.push(cells);
        found[1]
    };

    let truth = truth(&String::from_utf8_lossy(&std::fs::read(store.get(&VSJ_TRUTH)?)?))?;
    let mut open = Vec::new();
    for ((name, rate), [first, second]) in CASES.iter().zip(&VSJ_IMAGES) {
        let (a, b) = (read_image(&store.get(first)?)?, read_image(&store.get(second)?)?);
        let field = analyze(&a, &b, None, &settings(*rate))?;
        let mut found = [Verdicts::default(); 2];
        for (found, test) in found.iter_mut().zip(&tests) {
            found.add(&field, test, |x, y| displacement(&truth, *rate, x, y));
        }
        open.push(row(&format!("standard images {name}"), found));
    }

    let unchecked = Settings { checks: Checks::none(), ..Settings::default() };
    let usual = Scene { noise: 0.02, ..Scene::default() };
    let poor = Scene { noise: 0.1, lost: 0.5, density: 0.02, ..Scene::default() };
    let vortex = flow::lamb_oseen(255.5, 255.5, 1500.0, 45.0);
    let waves = flow::taylor_green(3.0, 256.0);
    let synthetic = |scene: Scene, flow: &(dyn Fn(f64, f64) -> (f64, f64) + Sync)| -> Result<_, pivrust::Error> {
        let mut found = [Verdicts::default(); 2];
        for seed in 0..4 {
            let (a, b) = Scene { seed, ..scene }.render(flow);
            let field = analyze(&a, &b, None, &unchecked)?;
            for (found, test) in found.iter_mut().zip(&tests) {
                found.add(&field, test, |x, y| Some(flow(x, y)));
            }
        }
        Ok(found)
    };
    let clean = row("synthetic: rows of vortices", synthetic(usual, &waves)?);
    row("synthetic: one vortex", synthetic(usual, &vortex)?);
    let hard = row("synthetic: rows of vortices, half of the particles lost, 10 % noise", synthetic(poor, &waves)?);
    row("synthetic: one vortex, half of the particles lost, 10 % noise", synthetic(poor, &vortex)?);

    Ok(Section {
        title: "Finding wrong vectors",
        blocks: vec![
            Block::Text(
                "The normalised median test compares a vector with its neighbours (Westerweel & Scarano 2005). If the \
                 test is too strict, it also rejects right vectors, mostly where the velocity has a maximum or a \
                 minimum. If it is too lenient, it keeps wrong ones. The authors recommend a threshold of 2 with an \
                 allowed scatter of 0.1 px. The defaults of pivrust are 2.5 and 0.2 px. They were chosen on synthetic \
                 images like those in the last rows, without using the standard images. In this table, a vector is \
                 wrong if it is off by 1 px or more."
                    .into(),
            ),
            Block::Table {
                head: row![
                    "Images",
                    "Wrong before",
                    "2 and 0.1 px: right ones rejected",
                    "Wrong after",
                    "2.5 and 0.2 px: right ones rejected",
                    "Wrong after"
                ],
                rows,
            },
        ],
        checks: vec![
            Check::new("right vectors rejected, reference case", open[0].false_alarms(), Limit::AtMost(0.03)),
            Check::new("right vectors rejected, rows of vortices", clean.false_alarms(), Limit::AtMost(0.01)),
            Check::new("wrong vectors left, poor images", hard.wrong_after(), Limit::AtMost(0.01)),
        ],
    })
}

/// All eight two-dimensional cases.
pub fn all(store: &Store) -> Result<Section, Box<dyn Error>> {
    let truth = truth(&String::from_utf8_lossy(&std::fs::read(store.get(&VSJ_TRUTH)?)?))?;
    let judge = |field: &VectorField, belongs: Belongs, rate: f64| -> Errors {
        errors(field, belongs, |x, y| displacement(&truth, rate, x, y))
    };
    let mut rows = Vec::new();
    let mut found = Vec::new();
    for ((name, rate), [first, second]) in CASES.iter().zip(&VSJ_IMAGES) {
        let (a, b) = (read_image(&store.get(first)?)?, read_image(&store.get(second)?)?);
        let field = analyze(&a, &b, None, &settings(*rate))?;
        let mut cells = row![name];
        // the share of right vectors before the checks, and the error after them
        let both = |mut field: VectorField, belongs: Belongs| {
            let right = judge(&field, belongs, *rate).right;
            Checks::default().apply(&mut field);
            let e = judge(&field, belongs, *rate);
            (e.rms, right)
        };
        let ours = both(field, Belongs::Midway);
        cells.extend(row![number(ours.0), percent(ours.1)]);
        found.push(ours);
        for (program, belongs) in others::PROGRAMS {
            let theirs = others::raw_field(program, &format!("vsj_{}", &name[..2]))?.map(|f| both(f, belongs));
            cells.extend(theirs.map_or(row!["–", "–"], |(rms, right)| row![number(rms), percent(right)]));
        }
        rows.push(cells);
    }
    let mut head = row!["Case", "pivrust, rms error [px]", "pivrust, right"];
    for (program, _) in others::PROGRAMS {
        head.extend(row![format!("{program}, rms error [px]"), format!("{program}, right")]);
    }
    Ok(Section {
        title: "Standard images",
        blocks: vec![
            Block::Text(
                "The standard images of the Visualization Society of Japan (Okamoto et al. 2000) have 256 × 256 px and \
                 show a plane wall jet from a large-eddy simulation. In the reference case, particles move by 7.5 px \
                 on average and by 15 px at most. Each of the other cases changes one property. The true velocities \
                 are given every 8 px and are interpolated linearly in between, which adds to the errors below. The \
                 windows are 64, 32 and 24 px and overlap by half. Case 02 starts with windows of 128 px.\n\n**Right** \
                 is the share of all vectors that are off by less than 1 px, before any check. The error is that of \
                 the vectors that pass the checks of pivrust, which are used for all programs here."
                    .into(),
            ),
            Block::Table { head, rows },
            Block::Text(
                "Case 02 is too difficult for all three programs with these windows, because particles move by up to a \
                 third of the largest window and the shear is strong. For such a flow, take the two images closer \
                 together in time, as in case 03."
                    .into(),
            ),
        ],
        checks: vec![
            Check::new("rms error, reference case [px]", found[0].0, Limit::AtMost(0.2)),
            Check::new("rms error, small displacement [px]", found[2].0, Limit::AtMost(0.1)),
            Check::new("right vectors, reference case", found[0].1, Limit::AtLeast(0.98)),
        ],
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_true_velocities_are_turned_over_to_image_coordinates() {
        let mut text = String::from("; header\r\n;i j u v w\r\n\r\n");
        for i in 0..32 {
            for j in 0..32 {
                text += &format!("{} {} {}.5 {} 9\r\n", 4 + 8 * i, 4 + 8 * j, i, j);
            }
        }
        let field = truth(&text).unwrap();
        // i = 20 is the third column, j = 252 the first row; v points up in the file and down in images
        let k = field.index(2, 0);
        assert_eq!((field.u[k], field.v[k]), (2.5, -31.0));
        assert!(truth("4 4 1 1 1\n").is_err());
    }
}
