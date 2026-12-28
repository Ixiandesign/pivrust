//! Photographs of an air jet with a more exact reference.

use super::presets;
use crate::data::{Store, JET};
use crate::measure::{errors, Belongs, Coverage};
use crate::others;
use crate::report::{number, percent, Block, Check, Limit, Section};
use crate::row;
use pivrust::io::read_image;
use pivrust::piv::{analyze, Settings};
use pivrust::sample::value_at;
use pivrust::{Status, VectorField};
use rayon::prelude::*;
use std::error::Error;

/// Series, its images, its reference fields and the seeding.
const SERIES: [(&str, &str, &str, &str); 2] = [
    ("F001", "MS_images_F001.zip", "HDR_data_F001.zip", "few particles"),
    ("F005", "MS_Images_F005.zip", "HDR_data_F005.zip", "many particles"),
];
const PAIRS: std::ops::Range<usize> = 10..60;
/// Where the light sheet ends in the images, in px.
const LIT: f64 = 408.0;

/// A field of the reference system, in px of the images. Points without a value are masked.
fn reference(text: &str) -> Result<VectorField, Box<dyn Error>> {
    let mut lines = text.lines();
    let zone = lines.find(|l| l.starts_with("ZONE")).ok_or("no zone")?;
    let size = |name: &str| -> Result<usize, Box<dyn Error>> {
        let rest = zone.split(name).nth(1).ok_or("no size")?;
        Ok(rest.trim_start().split([',', ' ']).next().ok_or("no size")?.parse()?)
    };
    let (columns, rows) = (size(" I=")?, size(" J=")?);
    let values: Vec<Vec<f64>> = lines
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split_whitespace().map(str::parse).collect::<Result<_, _>>())
        .collect::<Result<_, _>>()?;
    if values.len() != columns * rows || values.iter().any(|v| v.len() < 6) {
        return Err("the reference field is incomplete".into());
    }
    // the first pixel is number 1 there and 0 here
    let x = (0..columns).map(|c| values[c][0] - 1.0).collect();
    let y = (0..rows).map(|r| values[r * columns][1] - 1.0).collect();
    let pick = |k: usize| values.iter().map(|v| if v[5] > 0.0 { v[k] } else { f64::NAN }).collect::<Vec<f64>>();
    let mut field = VectorField::new(x, y, pick(2), pick(3))?;
    for k in 0..field.len() {
        if field.u[k].is_nan() {
            field.status[k] = Status::Masked;
        }
    }
    Ok(field)
}

/// Errors and uncertainties against the reference system.
pub fn all(store: &Store) -> Result<Section, Box<dyn Error>> {
    let archive = store.get(&JET)?;
    let mut rows = Vec::new();
    let mut found = Vec::new();
    for (series, images, references, seeding) in SERIES {
        let path = |zip: &str, file: String| {
            store.unpack(&archive, &[&format!("Unsteady Inviscid core/{series}/{zip}"), &file])
        };
        let mut pairs = Vec::new();
        for k in PAIRS {
            let load =
                |k: usize| -> Result<_, Box<dyn Error>> { Ok(read_image(&path(images, format!("B{k:05}.tif"))?)?) };
            let truth = reference(&std::fs::read_to_string(path(references, format!("B{k:05}.dat"))?)?)?;
            pairs.push((load(k)?, load(k + 1)?, truth));
        }
        let known = |truth: &VectorField, x: f64, y: f64| {
            // the light sheet ends at x = 408; a window of 32 px must lie wholly inside it
            if x > LIT - 16.0 {
                return None;
            }
            Some((value_at(truth, &truth.u, x, y)?, value_at(truth, &truth.v, x, y)?))
                .filter(|(u, v)| !u.is_nan() && !v.is_nan())
        };
        let difference = |fields: &[VectorField], belongs: Belongs| {
            let each = fields.iter().zip(&pairs).map(|(f, (.., truth))| errors(f, belongs, |x, y| known(truth, x, y)));
            let (sum, n) = each.fold((0.0, 0.0), |(sum, n), e| {
                let count = e.points as f64;
                (sum + e.rms * e.rms * count, n + count)
            });
            (sum / n).sqrt()
        };
        for (name, settings) in presets().into_iter().skip(1) {
            let settings = Settings { uncertainty: true, ..settings };
            let fields: Vec<VectorField> =
                pairs.par_iter().map(|(a, b, _)| analyze(a, b, None, &settings)).collect::<Result<_, _>>()?;
            let mut c = Coverage::default();
            for (field, (.., truth)) in fields.iter().zip(&pairs) {
                c.add(field, |x, y| known(truth, x, y));
            }
            let rms = difference(&fields, Belongs::Midway);
            rows.push(row![
                format!("{seeding}, pivrust {name}"),
                number(rms),
                number(c.claimed()),
                percent(c.within_one()),
                percent(c.within_two())
            ]);
            found.push(rms);
        }
        for (program, belongs) in others::PROGRAMS {
            let fields: Vec<Option<VectorField>> =
                PAIRS.map(|k| others::field(program, &format!("jet_{series}_{k:05}"))).collect::<Result<_, _>>()?;
            // all pairs or nothing: a comparison needs the same images
            if let Some(fields) = fields.into_iter().collect::<Option<Vec<_>>>() {
                rows.push(row![format!("{seeding}, {program}"), number(difference(&fields, belongs)), "–", "–", "–"]);
            }
        }
    }
    Ok(Section {
        title: "Photographs of an air jet",
        blocks: vec![
            Block::Text(format!(
                "Neal et al. (2015) photographed the same air jet with two PIV systems at the same time. The second \
                 system had almost four times as many pixels per mm and averaged over five image pairs. Its error is \
                 several times smaller, so it can serve as the truth. The images were made to test how well programs \
                 estimate their uncertainty (Sciacchitano et al. 2015) and are free to use (CC0, 4TU.ResearchData, \
                 doi:10.4121/13663376). The table shows {} pairs of two series near the end of the calm core of the \
                 jet. There, vortices roll up at its edges, and the air moves up to 4 px between two images. The \
                 particle images are only about 1.5 px wide. The light sheet ends inside the image, and windows that \
                 reach beyond it are left out.",
                PAIRS.len()
            )),
            Block::Table {
                head: row![
                    "Series and analysis",
                    "Rms difference [px]",
                    "Reported uncertainty [px]",
                    "Within 1 σ (68 %)",
                    "Within 2 σ (95 %)"
                ],
                rows,
            },
            Block::Text(
                "The difference includes the error of the reference. It also includes small structures that a window \
                 of 32 px, almost half as wide as the jet, cannot resolve. The reported uncertainty covers neither of \
                 these, nor does it cover peak locking, so it is too small here. **Treat it as the random part of the \
                 error, not as the whole error.**"
                    .into(),
            ),
        ],
        checks: vec![
            Check::new("rms difference, few particles, default [px]", found[0], Limit::AtMost(0.18)),
            Check::new("rms difference, many particles, default [px]", found[2], Limit::AtMost(0.21)),
        ],
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_reference_field_is_read_with_its_gaps() {
        let text = "TITLE = \"B1\"\nVARIABLES = \"X\"\nZONE T=\"B00003\", I=2, J=2\n10 20 1 2 0 1\n11 20 3 4 0 1\n10 21 0 0 0 0\n11 21 5 6 0 1\n";
        let field = reference(text).unwrap();
        assert_eq!((field.x.as_slice(), field.y.as_slice()), ([9.0, 10.0].as_slice(), [19.0, 20.0].as_slice()));
        assert_eq!((field.u[1], field.v[3]), (3.0, 6.0));
        assert!(field.u[2].is_nan() && field.status[2] == Status::Masked);
        assert!(reference(&text[..text.len() - 13]).is_err());
    }
}
