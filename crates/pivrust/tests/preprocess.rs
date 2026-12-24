use pivrust::piv::{analyze, Settings};
use pivrust::preprocess::{apply, background, subtract, Background, Step};
use pivrust::synthetic::{flow, Scene};
use pivrust::{Error, Image};

fn one(image: &Image, step: Step) -> Image {
    apply(image, &[step]).unwrap()
}

fn spread(image: &Image) -> (f32, f32) {
    let n = image.data().len() as f32;
    let mean = image.data().iter().sum::<f32>() / n;
    (mean, (image.data().iter().map(|v| (v - mean).powi(2)).sum::<f32>() / n).sqrt())
}

#[test]
fn no_steps_change_nothing_and_steps_run_in_order() {
    let image = Image::from_fn(20, 10, |x, y| (x + y) as f32 / 40.0);
    assert_eq!(apply(&image, &[]).unwrap(), image);
    let blurred_then_inverted = apply(&image, &[Step::Blur { sigma: 1.5 }, Step::Invert]).unwrap();
    assert_eq!(blurred_then_inverted, one(&one(&image, Step::Blur { sigma: 1.5 }), Step::Invert));
}

#[test]
fn stretching_uses_the_whole_range() {
    let image = Image::from_fn(100, 10, |x, _| 0.3 + 0.2 * x as f32 / 99.0);
    let out = one(&image, Step::Stretch { low: 0.0, high: 1.0 });
    assert!((out.get(0, 0), out.get(99, 0)) == (0.0, 1.0) && (out.get(33, 0) - 1.0 / 3.0).abs() < 1e-3);
}

#[test]
fn blurring_keeps_the_mean_and_flat_images() {
    let flat = Image::from_fn(30, 20, |_, _| 0.4);
    assert!(one(&flat, Step::Blur { sigma: 3.0 }).data().iter().all(|v| (v - 0.4).abs() < 1e-5));
    let mut point = Image::from_fn(41, 41, |_, _| 0.0);
    point.data_mut()[20 * 41 + 20] = 1.0;
    let out = one(&point, Step::Blur { sigma: 2.0 });
    assert!((out.get(20, 20) - 1.0 / (2.0 * std::f32::consts::PI * 4.0)).abs() < 1e-3);
    assert!((out.data().iter().sum::<f32>() - 1.0).abs() < 1e-3);
}

#[test]
fn the_high_pass_removes_uneven_light_and_keeps_particles() {
    let light = |x: usize| 0.2 + 0.4 * (x as f32 / 128.0);
    let image = Image::from_fn(128, 64, |x, y| light(x) + if (x % 16, y % 16) == (8, 8) { 0.3 } else { 0.0 });
    let out = one(&image, Step::HighPass { sigma: 6.0 });
    assert!((out.get(28, 28) - out.get(100, 28)).abs() < 0.03, "light remains");
    assert!(out.get(56, 24) - out.get(60, 28) > 0.25, "particles are gone");
}

#[test]
fn capping_limits_only_the_brightest_pixels() {
    let image =
        Image::from_fn(64, 64, |x, y| if (x, y) == (5, 5) { 1.0 } else { 0.1 + 0.02 * ((x * 7 + y * 3) % 5) as f32 });
    let out = one(&image, Step::Cap { deviations: 2.0 });
    assert!(out.get(5, 5) < 0.3 && out.get(6, 6) == image.get(6, 6));
}

#[test]
fn the_median_filter_removes_single_pixels() {
    let image = Image::from_fn(16, 16, |x, y| if (x, y) == (8, 8) { 1.0 } else { 0.2 });
    assert!(one(&image, Step::Median { size: 3 }).data().iter().all(|v| *v == 0.2));
}

#[test]
fn the_wiener_filter_reduces_noise_but_not_particles() {
    let (a, _) = Scene { width: 128, height: 128, noise: 0.03, background: 0.2, density: 0.01, ..Scene::default() }
        .render(flow::uniform(0.0, 0.0));
    let (clean, _) = Scene { width: 128, height: 128, noise: 0.0, background: 0.2, density: 0.01, ..Scene::default() }
        .render(flow::uniform(0.0, 0.0));
    let error = |image: &Image| image.data().iter().zip(clean.data()).map(|(p, q)| (p - q).powi(2)).sum::<f32>();
    assert!(error(&one(&a, Step::Wiener { size: 3 })) < 0.6 * error(&a));
}

#[test]
fn local_normalisation_and_clahe_even_out_contrast() {
    let (a, _) = Scene { width: 256, height: 128, ..Scene::default() }.render(flow::uniform(0.0, 0.0));
    let dim = Image::from_fn(256, 128, |x, y| a.get(x, y) * if x < 128 { 0.1 } else { 0.9 });
    let halves = |image: &Image| {
        let part = |x: usize| spread(&Image::from_fn(90, 128, |i, j| image.get(x + i, j))).1;
        part(0) / part(150)
    };
    assert!(halves(&dim) < 0.2);
    for (step, even) in [(Step::Normalize { size: 15 }, 0.6), (Step::Clahe { tile: 32, clip: 0.2 }, 0.45)] {
        let out = one(&dim, step);
        assert!(halves(&out) > even, "{step:?} {}", halves(&out));
        assert!(out.data().iter().all(|v| (0.0..=1.0).contains(v)), "{step:?}");
    }
    // a low limit restrains the gain
    let gentle = halves(&one(&dim, Step::Clahe { tile: 32, clip: 0.01 }));
    assert!(gentle > halves(&dim) && gentle < 0.4, "{gentle}");
}

#[test]
fn a_standing_background_is_found_and_removed() {
    let wall = |x: usize, y: usize| if (x / 20 + y / 20).is_multiple_of(2) { 0.35 } else { 0.05 };
    let frame = |k: usize| {
        let (a, _) =
            Scene { width: 128, height: 128, density: 0.02, brightness: 0.4, seed: k as u64, ..Scene::default() }
                .render(flow::uniform(0.0, 0.0));
        Ok(Image::from_fn(128, 128, |x, y| a.get(x, y) + wall(x, y)))
    };
    for (kind, tolerance) in [(Background::Minimum, 0.01), (Background::Median, 0.03), (Background::Mean, 0.08)] {
        let found = background(25, frame, kind).unwrap();
        let worst =
            (0..128 * 128).map(|k| (found.data()[k] - wall(k % 128, k / 128)).abs()).sum::<f32>() / (128.0 * 128.0);
        assert!(worst < tolerance, "{kind:?} {worst}");
        let image = subtract(&frame(0).unwrap(), &found).unwrap();
        assert!(image.data().iter().all(|v| *v >= 0.0) && spread(&image).0 < 0.15);
    }
}

#[test]
fn preprocessing_does_not_move_the_particles() {
    let (a, b) = Scene { width: 256, height: 256, noise: 0.01, ..Scene::default() }.render(flow::uniform(3.4, -1.6));
    let steps = [
        Step::HighPass { sigma: 8.0 },
        Step::Cap { deviations: 2.0 },
        Step::Clahe { tile: 64, clip: 0.01 },
        Step::Wiener { size: 3 },
    ];
    let field = analyze(&apply(&a, &steps).unwrap(), &apply(&b, &steps).unwrap(), None, &Settings::default()).unwrap();
    let mean =
        |v: &[f64]| v.iter().filter(|x| !x.is_nan()).sum::<f64>() / v.iter().filter(|x| !x.is_nan()).count() as f64;
    assert!((mean(&field.u) - 3.4).abs() < 0.03 && (mean(&field.v) + 1.6).abs() < 0.03);
}

#[test]
fn impossible_settings_are_refused() {
    let image = Image::from_fn(16, 16, |_, _| 0.5);
    for step in [
        Step::Blur { sigma: 0.0 },
        Step::Median { size: 4 },
        Step::Wiener { size: 1 },
        Step::Clahe { tile: 1, clip: 0.01 },
        Step::Stretch { low: 0.9, high: 0.1 },
        Step::Cap { deviations: -1.0 },
    ] {
        assert!(matches!(apply(&image, &[step]), Err(Error::Setting { name: "preprocess", .. })), "{step:?}");
    }
}
