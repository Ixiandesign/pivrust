use pivrust::correlate::{subpixel_peak, Correlation, Correlator, PhaseFilter, Plane, SubPixel};
use pivrust::synthetic::{flow, Scene};
use pivrust::Image;

fn window(image: &Image, x: usize, y: usize, size: usize) -> Vec<f32> {
    (y..y + size).flat_map(|row| image.row(row)[x..x + size].to_vec()).collect()
}

fn plane(a: &[f32], b: &[f32], size: usize, kind: Correlation) -> Plane {
    let mut correlator = Correlator::new(size, kind, PhaseFilter::Off);
    let mut plane = Plane::new(size);
    correlator.add(a, b, &mut plane);
    plane
}

fn random_pair(size: usize) -> (Vec<f32>, Vec<f32>) {
    let (a, b) = Scene { width: size, height: size, density: 0.1, ..Scene::default() }.render(flow::uniform(1.0, 2.0));
    (a.data().to_vec(), b.data().to_vec())
}

#[test]
fn the_circular_plane_equals_the_direct_sum() {
    let n = 16;
    let (a, b) = random_pair(n);
    let plane = plane(&a, &b, n, Correlation::Circular);
    let mean = |w: &[f32]| w.iter().sum::<f32>() / (n * n) as f32;
    let (ma, mb) = (mean(&a), mean(&b));
    let norm = |w: &[f32], m: f32| w.iter().map(|v| (v - m).powi(2)).sum::<f32>().sqrt();
    for (dx, dy) in [(0i32, 0i32), (1, 2), (-3, 5), (7, -8)] {
        let mut sum = 0.0;
        for y in 0..n as i32 {
            for x in 0..n as i32 {
                let (p, q) = ((x + dx).rem_euclid(16), (y + dy).rem_euclid(16));
                sum += (a[(y * 16 + x) as usize] - ma) * (b[(q * 16 + p) as usize] - mb);
            }
        }
        let expected = sum / (norm(&a, ma) * norm(&b, mb));
        assert!((plane.at(dx, dy) - expected).abs() < 1e-5, "{} {expected}", plane.at(dx, dy));
    }
}

#[test]
fn the_linear_plane_uses_only_overlapping_pixels_and_corrects_for_their_number() {
    let n = 16;
    let (a, b) = random_pair(n);
    let plane = plane(&a, &b, n, Correlation::Linear);
    let mean = |w: &[f32]| w.iter().sum::<f32>() / (n * n) as f32;
    let (ma, mb) = (mean(&a), mean(&b));
    let norm = |w: &[f32], m: f32| w.iter().map(|v| (v - m).powi(2)).sum::<f32>().sqrt();
    for (dx, dy) in [(0i32, 0i32), (1, 2), (-3, 5), (6, -7)] {
        let mut sum = 0.0;
        for y in 0.max(-dy)..16.min(16 - dy) {
            for x in 0.max(-dx)..16.min(16 - dx) {
                sum += (a[(y * 16 + x) as usize] - ma) * (b[((y + dy) * 16 + x + dx) as usize] - mb);
            }
        }
        let overlap = (1.0 - dx.abs() as f32 / 16.0) * (1.0 - dy.abs() as f32 / 16.0);
        let expected = sum / overlap / (norm(&a, ma) * norm(&b, mb));
        assert!((plane.at(dx, dy) - expected).abs() < 1e-5, "{} {expected}", plane.at(dx, dy));
    }
}

#[test]
fn identical_windows_correlate_perfectly_at_zero() {
    let (a, _) = random_pair(32);
    for kind in [Correlation::Circular, Correlation::Linear] {
        let peak = plane(&a, &a, 32, kind).peak(SubPixel::Gauss, None).unwrap();
        assert!(peak.u.abs() < 0.01 && peak.v.abs() < 0.01, "{peak:?}");
        assert!((peak.height - 1.0).abs() < 1e-4);
    }
}

#[test]
fn windows_of_one_brightness_have_no_peak() {
    let flat = vec![0.3; 256];
    assert!(plane(&flat, &flat, 16, Correlation::Circular).peak(SubPixel::Gauss, None).is_none());
}

#[test]
fn a_shifted_texture_gives_its_shift() {
    let (a, b) = Scene { width: 64, height: 64, density: 0.05, ..Scene::clean() }.render(flow::uniform(3.3, -2.6));
    let (a, b) = (window(&a, 16, 16, 32), window(&b, 16, 16, 32));
    for kind in [Correlation::Circular, Correlation::Linear] {
        for fit in [SubPixel::Gauss, SubPixel::Gauss2d, SubPixel::Parabola, SubPixel::Centroid] {
            let peak = plane(&a, &b, 32, kind).peak(fit, None).unwrap();
            assert!((peak.u - 3.3).abs() < 0.25 && (peak.v + 2.6).abs() < 0.25, "{kind:?} {fit:?} {peak:?}");
        }
    }
}

#[test]
fn gaussian_fits_are_exact_for_a_gaussian() {
    let peak = |cx: f64, cy: f64, a: f64, b: f64, c: f64| {
        std::array::from_fn(|k| {
            let (x, y) = ((k % 3) as f64 - 1.0 - cx, (k / 3) as f64 - 1.0 - cy);
            (0.8 * (-(a * x * x + b * y * y + c * x * y)).exp()) as f32
        })
    };
    let (u, v) = subpixel_peak(&peak(0.31, -0.22, 0.4, 0.6, 0.0), SubPixel::Gauss);
    assert!((u - 0.31).abs() < 1e-5 && (v + 0.22).abs() < 1e-5, "{u} {v}");
    // the 9-point fit also handles a peak stretched along a diagonal, where the 3-point fit is off
    let slanted = peak(0.31, -0.22, 0.4, 0.6, 0.5);
    let (u, v) = subpixel_peak(&slanted, SubPixel::Gauss2d);
    assert!((u - 0.31).abs() < 1e-4 && (v + 0.22).abs() < 1e-4, "{u} {v}");
    assert!((subpixel_peak(&slanted, SubPixel::Gauss).0 - 0.31).abs() > 0.02);
}

#[test]
fn a_peak_beyond_the_search_limit_is_ignored() {
    let (a, b) = Scene { width: 64, height: 64, density: 0.05, ..Scene::clean() }.render(flow::uniform(6.0, 0.0));
    let plane = plane(&window(&a, 16, 16, 32), &window(&b, 16, 16, 32), 32, Correlation::Circular);
    assert!((plane.peak(SubPixel::Gauss, None).unwrap().u - 6.0).abs() < 0.3);
    let limited = plane.peak(SubPixel::Gauss, Some(4.into())).unwrap();
    assert!(limited.u.abs() <= 4.5 && limited.v.abs() <= 4.5);
}

#[test]
fn the_second_peak_is_the_other_motion_in_the_window() {
    let half = |shift: f64, seed: u64| {
        Scene { width: 64, height: 64, density: 0.03, seed, ..Scene::clean() }.render(flow::uniform(shift, 0.0))
    };
    let ((a, b), (c, d)) = (half(5.0, 1), half(-6.0, 2));
    let mix = |p: &Image, q: &Image| Image::from_fn(64, 64, |x, y| p.get(x, y) + 0.8 * q.get(x, y));
    let plane = plane(&window(&mix(&a, &c), 16, 16, 32), &window(&mix(&b, &d), 16, 16, 32), 32, Correlation::Circular);
    let peak = plane.peak(SubPixel::Gauss, None).unwrap();
    let (u2, v2) = peak.second.unwrap();
    assert!((peak.u - 5.0).abs() < 0.3 && (u2 + 6.0).abs() < 0.5 && v2.abs() < 0.5, "{peak:?}");
    assert!(peak.ratio > 1.0 && peak.ratio < 2.5);
}

#[test]
fn the_phase_filter_ignores_a_fixed_bright_stripe() {
    // a strong stationary intensity gradient hides the motion from plain correlation
    let (a, b) = Scene { width: 64, height: 64, density: 0.03, brightness: 0.1, ..Scene::clean() }
        .render(flow::uniform(4.0, 3.0));
    let stained =
        |i: &Image| Image::from_fn(64, 64, |x, y| i.get(x, y) + 0.9 * (-((x as f32 - 32.0) / 6.0).powi(2)).exp());
    let (a, b) = (window(&stained(&a), 16, 16, 32), window(&stained(&b), 16, 16, 32));
    let run = |filter| {
        let mut plane = Plane::new(32);
        Correlator::new(32, Correlation::Circular, filter).add(&a, &b, &mut plane);
        plane.peak(SubPixel::Gauss, None).unwrap()
    };
    assert!(run(PhaseFilter::Off).u.abs() < 1.5);
    let robust = run(PhaseFilter::Robust { diameter: 2.5 });
    assert!((robust.u - 4.0).abs() < 0.4 && (robust.v - 3.0).abs() < 0.4, "{robust:?}");
}

#[test]
fn summed_planes_reveal_a_peak_that_single_windows_miss() {
    let mut correlator = Correlator::new(32, Correlation::Circular, PhaseFilter::Off);
    let mut sum = Plane::new(32);
    let mut wrong = 0;
    for seed in 0..60 {
        let scene = Scene { width: 64, height: 64, density: 0.0015, lost: 0.3, noise: 0.03, seed, ..Scene::default() };
        let (a, b) = scene.render(flow::uniform(5.0, -4.0));
        let (a, b) = (window(&a, 16, 16, 32), window(&b, 16, 16, 32));
        let mut single = Plane::new(32);
        correlator.add(&a, &b, &mut single);
        correlator.add(&a, &b, &mut sum);
        wrong += usize::from(single.peak(SubPixel::Gauss, None).is_none_or(|p| (p.u - 5.0).hypot(p.v + 4.0) > 1.0));
    }
    let peak = sum.peak(SubPixel::Gauss, None).unwrap();
    assert!(wrong > 15, "{wrong}");
    assert!((peak.u - 5.0).abs() < 0.2 && (peak.v + 4.0).abs() < 0.2, "{peak:?}");
}

#[test]
fn windows_need_not_be_square() {
    let (w, h) = (24i32, 10i32);
    let (a, b) = Scene { width: 24, height: 10, density: 0.1, ..Scene::default() }.render(flow::uniform(1.0, 1.0));
    let (a, b) = (a.data(), b.data());
    let mean = |v: &[f32]| v.iter().sum::<f32>() / (w * h) as f32;
    let (ma, mb) = (mean(a), mean(b));
    let norm = |v: &[f32], m: f32| v.iter().map(|x| (x - m).powi(2)).sum::<f32>().sqrt();
    for kind in [Correlation::Circular, Correlation::Linear] {
        let mut plane = Plane::new((24, 10));
        Correlator::new((24, 10), kind, PhaseFilter::Off).add(a, b, &mut plane);
        for (dx, dy) in [(0i32, 0i32), (9, 2), (-12, 4), (3, -5)] {
            let (mut sum, mut overlap) = (0.0, 1.0);
            for (y, x) in (0..h).flat_map(|y| (0..w).map(move |x| (y, x))) {
                let (p, q) = (x + dx, y + dy);
                let (p, q) = match kind {
                    Correlation::Circular => (p.rem_euclid(w), q.rem_euclid(h)),
                    Correlation::Linear if p < 0 || q < 0 || p >= w || q >= h => continue,
                    Correlation::Linear => (p, q),
                };
                sum += (a[(y * w + x) as usize] - ma) * (b[(q * w + p) as usize] - mb);
            }
            if kind == Correlation::Linear {
                overlap = (1.0 - dx.abs() as f32 / w as f32) * (1.0 - dy.abs() as f32 / h as f32);
            }
            let expected = sum / overlap / (norm(a, ma) * norm(b, mb));
            assert!((plane.at(dx, dy) - expected).abs() < 1e-5, "{kind:?} {dx} {dy}: {} {expected}", plane.at(dx, dy));
        }
    }
}
