use pivrust::correlate::Correlation;
use pivrust::piv::{analyze, analyze_ensemble, Interpolation, Pass, Settings, Weighting};
use pivrust::synthetic::{flow, Scene};
use pivrust::validate::Checks;
use pivrust::{Error, Image, Mask, Roi, Status, VectorField};

/// Mean and RMS of the error of measured vectors that lie at least `margin` px inside the image.
fn error(field: &VectorField, truth: impl Fn(f64, f64) -> (f64, f64), size: f64, margin: f64) -> (f64, f64, f64) {
    let (mut n, mut su, mut sv, mut square) = (0.0, 0.0, 0.0, 0.0);
    for (row, &y) in field.y.iter().enumerate() {
        for (column, &x) in field.x.iter().enumerate() {
            let k = field.index(column, row);
            if !field.status[k].is_measured() || x < margin || y < margin || x > size - margin || y > size - margin {
                continue;
            }
            let (u, v) = truth(x, y);
            n += 1.0;
            su += field.u[k] - u;
            sv += field.v[k] - v;
            square += (field.u[k] - u).powi(2) + (field.v[k] - v).powi(2);
        }
    }
    (su / n, sv / n, (square / n / 2.0).sqrt())
}

fn scene(size: usize) -> Scene {
    Scene { width: size, height: size, density: 0.04, ..Scene::default() }
}

#[test]
fn a_uniform_shift_is_measured_everywhere() {
    let truth = flow::uniform(3.4, -2.7);
    let (a, b) = scene(256).render(truth);
    let field = analyze(&a, &b, None, &Settings::default()).unwrap();
    let (du, dv, rms) = error(&field, truth, 256.0, 0.0);
    assert!(du.abs() < 0.02 && dv.abs() < 0.02 && rms < 0.06, "{du} {dv} {rms}");
    assert!(field.valid_share() > 0.98);
    assert!(field.correlation.iter().all(|c| *c > 0.5));
}

#[test]
fn a_shift_larger_than_the_last_window_is_followed_through_the_passes() {
    let truth = flow::uniform(17.6, 9.2);
    let (a, b) = scene(384).render(truth);
    let passes = vec![Pass::new(64, 32), Pass::new(32, 16), Pass::new(16, 8)];
    let field = analyze(&a, &b, None, &Settings { passes, ..Settings::default() }).unwrap();
    let (du, dv, rms) = error(&field, truth, 384.0, 24.0);
    assert!(du.abs() < 0.03 && dv.abs() < 0.03 && rms < 0.15, "{du} {dv} {rms}");
}

#[test]
fn vectors_sit_at_the_window_centres() {
    let (a, b) = scene(128).render(flow::uniform(1.0, 0.0));
    let settings = Settings { passes: vec![Pass::new(32, 16)], ..Settings::default() };
    let field = analyze(&a, &b, None, &settings).unwrap();
    assert_eq!(field.x, [15.5, 31.5, 47.5, 63.5, 79.5, 95.5, 111.5]);
    assert_eq!(field.y, field.x);
    let roi = Roi { x: 32, y: 16, width: 64, height: 48 };
    let part = analyze(&a, &b, None, &Settings { roi: Some(roi), ..settings }).unwrap();
    assert_eq!(part.x, [47.5, 63.5, 79.5]);
    assert_eq!(part.y, [31.5, 47.5]);
}

#[test]
fn solid_rotation_is_measured_without_bias() {
    let truth = flow::rotation(128.0, 128.0, 0.04);
    let (a, b) = scene(256).render(truth);
    let field = analyze(&a, &b, None, &Settings::default()).unwrap();
    let (du, dv, rms) = error(&field, truth, 256.0, 16.0);
    assert!(du.abs() < 0.02 && dv.abs() < 0.02 && rms < 0.08, "{du} {dv} {rms}");
}

/// Share of a sinusoidal motion that the analysis reproduces.
fn response(wavelength: f64, settings: &Settings) -> f64 {
    let truth = flow::sinusoid(2.0, wavelength);
    let (a, b) = Scene { density: 0.08, ..scene(400) }.render(truth);
    let field = analyze(&a, &b, None, settings).unwrap();
    let (mut top, mut bottom) = (0.0, 0.0);
    for (k, (v, s)) in field.v.iter().zip(&field.status).enumerate() {
        let x = field.x[k % field.columns()];
        if s.is_measured() && x > 40.0 && x < 360.0 {
            let shape = truth(x, 0.0).1;
            top += v * shape;
            bottom += shape * shape;
        }
    }
    top / bottom
}

#[test]
fn waves_of_a_few_windows_are_resolved_and_iterating_stays_stable() {
    let settings = Settings { passes: vec![Pass::new(64, 32), Pass::new(32, 8)], ..Settings::default() };
    let r = response(100.0, &settings);
    assert!(r > 0.9 && r < 1.05, "{r}");
    // window deformation without a filter grows errors with every repetition; twelve would show it
    let many = Settings { refinements: 12, ..settings };
    let truth = flow::uniform(2.3, 1.2);
    let (a, b) = scene(256).render(truth);
    let (_, _, rms) = error(&analyze(&a, &b, None, &many).unwrap(), truth, 256.0, 16.0);
    assert!(rms < 0.08, "{rms}");
}

#[test]
fn gaussian_weighting_resolves_shorter_waves() {
    let settings = Settings { passes: vec![Pass::new(64, 32), Pass::new(32, 8)], ..Settings::default() };
    let sharp = Settings { weighting: Weighting::Gaussian, ..settings.clone() };
    let (plain, weighted) = (response(50.0, &settings), response(50.0, &sharp));
    assert!(weighted > plain + 0.05, "{plain} {weighted}");
}

#[test]
fn better_interpolation_gives_less_bias() {
    // small particles and half-pixel shifts of each image are the hard case for interpolation
    let bias = |interpolation| {
        let mut worst = 0.0f64;
        for shift in [0.5, 1.5] {
            let truth = flow::uniform(shift, shift);
            let (a, b) = Scene { diameter: 1.6, bits: 0, ..scene(256) }.render(truth);
            let field = analyze(&a, &b, None, &Settings { interpolation, ..Settings::default() }).unwrap();
            let (du, dv, rms) = error(&field, truth, 256.0, 16.0);
            assert!(rms < 0.25, "{interpolation:?} {rms}");
            worst = worst.max(du.abs()).max(dv.abs());
        }
        worst
    };
    let (none, linear, cubic, sinc) =
        (bias(Interpolation::None), bias(Interpolation::Linear), bias(Interpolation::Cubic), bias(Interpolation::Sinc));
    assert!(cubic < linear && sinc < linear && sinc < 0.02 && none < 0.1, "{none} {linear} {cubic} {sinc}");
}

#[test]
fn nothing_is_measured_inside_the_mask_and_a_bright_wall_does_not_slow_the_flow_beside_it() {
    let truth = flow::uniform(4.0, 0.0);
    let (a, b) = scene(256).render(truth);
    let wall = |i: &Image| Image::from_fn(256, 256, |x, y| if y < 80 { 0.9 } else { i.get(x, y) });
    let mask = Mask::from_fn(256, 256, |_, y| y < 80);
    let field = analyze(&wall(&a), &wall(&b), Some(&mask), &Settings::default()).unwrap();
    let mut beside = Vec::new();
    for (row, &y) in field.y.iter().enumerate() {
        for column in 0..field.columns() {
            let k = field.index(column, row);
            assert_eq!(field.status[k] == Status::Masked, y < 80.0, "row at {y}");
            assert_eq!(field.u[k].is_nan(), !field.status[k].is_measured() && field.status[k] != Status::Replaced);
            if (80.0..96.0).contains(&y) {
                beside.push(field.u[k]);
            }
        }
    }
    let mean = beside.iter().sum::<f64>() / beside.len() as f64;
    assert!(!beside.is_empty() && (mean - 4.0).abs() < 0.05, "{mean}");
}

#[test]
fn a_stationary_pattern_can_be_ignored() {
    let truth = flow::uniform(5.0, 2.0);
    let (a, b) = Scene { density: 0.02, brightness: 0.4, ..scene(256) }.render(truth);
    let (dirt, _) = Scene { density: 0.02, seed: 99, brightness: 0.55, ..scene(256) }.render(flow::uniform(0.0, 0.0));
    let dirty = |i: &Image| Image::from_fn(256, 256, |x, y| (i.get(x, y) + dirt.get(x, y)).min(1.0));
    let run = |ignore_stationary| {
        let field =
            analyze(&dirty(&a), &dirty(&b), None, &Settings { ignore_stationary, ..Settings::default() }).unwrap();
        error(&field, truth, 256.0, 0.0).0
    };
    assert!(run(false) < -3.0);
    assert!(run(true).abs() < 0.2, "{}", run(true));
}

#[test]
fn every_option_measures_a_simple_flow() {
    let truth = flow::uniform(2.3, -1.4);
    let (a, b) = scene(192).render(truth);
    let base = Settings::default();
    for (settings, bias) in [
        (Settings { correlation: Correlation::Linear, ..base.clone() }, 0.03),
        (Settings { repeated_correlation: true, ..base.clone() }, 0.03),
        (Settings { weighting: Weighting::Gaussian, ..base.clone() }, 0.03),
        // linear interpolation is known to be biased by up to 0.053 px (Astarita and Cardone 2005)
        (Settings::fast(), 0.06),
        (Settings::accurate(), 0.03),
    ] {
        let (du, dv, rms) = error(&analyze(&a, &b, None, &settings).unwrap(), truth, 192.0, 8.0);
        assert!(du.abs() < bias && dv.abs() < bias && rms < 0.12, "{settings:?}: {du} {dv} {rms}");
    }
}

#[test]
fn an_ensemble_measures_what_single_pairs_cannot() {
    let truth = flow::uniform(3.0, 1.5);
    let pair = |k: usize| Scene { density: 0.0004, lost: 0.2, noise: 0.03, seed: k as u64, ..scene(192) }.render(truth);
    let settings = Settings { passes: vec![Pass::new(32, 16)], ..Settings::default() };
    let ensemble = analyze_ensemble(60, |k| Ok(pair(k)), None, &settings).unwrap();
    let (du, dv, rms) = error(&ensemble, truth, 192.0, 0.0);
    assert!(du.abs() < 0.06 && dv.abs() < 0.06 && rms < 0.2, "{du} {dv} {rms}");
    let (a, b) = pair(0);
    assert!(error(&analyze(&a, &b, None, &settings).unwrap(), truth, 192.0, 0.0).2 > 1.0);
}

#[test]
fn the_result_does_not_depend_on_the_number_of_threads() {
    let (a, b) = scene(160).render(flow::rotation(80.0, 80.0, 0.03));
    let run = |threads| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        pool.install(|| analyze(&a, &b, None, &Settings::default()).unwrap())
    };
    let (one, many) = (run(1), run(7));
    assert!(one.u.iter().zip(&many.u).all(|(p, q)| p.to_bits() == q.to_bits()));
}

#[test]
fn settings_that_make_no_sense_are_refused_by_name() {
    let (a, b) = scene(100).render(flow::uniform(0.0, 0.0));
    let name = |settings: Settings| match analyze(&a, &b, None, &settings) {
        Err(Error::Setting { name, .. }) => name,
        other => panic!("{other:?}"),
    };
    assert_eq!(name(Settings { passes: vec![], ..Settings::default() }), "passes");
    assert_eq!(name(Settings { passes: vec![Pass::new(31, 16)], ..Settings::default() }), "passes");
    assert_eq!(name(Settings { passes: vec![Pass::new(32, 0)], ..Settings::default() }), "passes");
    assert_eq!(name(Settings { passes: vec![Pass::new(128, 64)], ..Settings::default() }), "passes");
    assert_eq!(name(Settings { max_masked: 1.5, ..Settings::default() }), "max_masked");
    let small = Image::from_fn(50, 100, |_, _| 0.0);
    assert!(matches!(analyze(&a, &small, None, &Settings::default()), Err(Error::Size(_))));
    assert!(matches!(analyze(&a, &b, Some(&Mask::none(5, 5)), &Settings::default()), Err(Error::Size(_))));
}

#[test]
fn an_empty_image_gives_no_vectors_and_no_error() {
    let blank = Image::from_fn(128, 128, |_, _| 0.2);
    let field = analyze(&blank, &blank, None, &Settings::default()).unwrap();
    assert!(field.u.iter().all(|u| u.is_nan()));
    assert!(field.status.iter().all(|s| *s == Status::Rejected));
}

/// Particles that leave the image must not drag the vectors beside its border along.
#[test]
fn vectors_at_the_border_are_nearly_as_good_as_inside() {
    let (mut edge, mut inner) = (Vec::new(), Vec::new());
    for seed in 0..12 {
        let scene = Scene { width: 192, height: 128, seed, ..Scene::default() };
        let (a, b) = scene.render(flow::uniform(6.3, -3.15));
        let f = analyze(&a, &b, None, &Settings::default()).unwrap();
        for k in 0..f.len() {
            let (column, row) = (k % f.columns(), k / f.columns());
            let outer = column == 0 || row == 0 || column == f.columns() - 1 || row == f.rows() - 1;
            let error = (f.u[k] - 6.3).hypot(f.v[k] + 3.15);
            if error.is_finite() {
                (if outer { &mut edge } else { &mut inner }).push(error);
            }
        }
    }
    let rms = |e: &[f64]| (e.iter().map(|v| v * v).sum::<f64>() / e.len() as f64).sqrt();
    assert!(rms(&edge) < 2.5 * rms(&inner), "border {:.4}, inside {:.4}", rms(&edge), rms(&inner));
}

#[test]
fn the_checks_leave_good_vectors_alone() {
    // 16 vectors per wavelength: the published setting of the median test, 2 with 0.1 px, rejects every fifth good vector
    let flow = flow::taylor_green(3.0, 256.0);
    let (mut good, mut lost) = (0, 0);
    for seed in 0..4 {
        let (a, b) = Scene { width: 256, height: 256, noise: 0.02, seed, ..Scene::default() }.render(flow);
        let kept = analyze(&a, &b, None, &Settings::default()).unwrap();
        let all = analyze(&a, &b, None, &Settings { checks: Checks::none(), ..Settings::default() }).unwrap();
        for k in 0..all.len() {
            let (u, v) = flow(all.x[k % all.columns()], all.y[k / all.columns()]);
            if (all.u[k] - u).abs().max((all.v[k] - v).abs()) < 0.5 {
                good += 1;
                lost += usize::from(!kept.status[k].is_measured());
            }
        }
    }
    assert!(good > 800 && lost * 50 < good, "{lost} of {good} good vectors rejected");
}
