use pivrust::piv::{analyze, analyze_ensemble, Settings, Weighting};
use pivrust::synthetic::{flow, Scene};
use pivrust::{Image, VectorField};

fn rms(values: impl Iterator<Item = f64>) -> f64 {
    let (sum, n) = values.fold((0.0, 0.0), |(s, n), v| (s + v * v, n + 1.0));
    (sum / n).sqrt()
}

/// RMS of the error of `u` and of the uncertainty the analysis claims for it.
fn compare(field: &VectorField, u: f64) -> (f64, f64) {
    let used: Vec<usize> =
        (0..field.len()).filter(|&k| field.status[k].is_measured() && field.uncertainty_u[k].is_finite()).collect();
    assert!(used.len() * 10 > field.len() * 8, "too few estimates");
    let mean = used.iter().map(|&k| field.u[k] - u).sum::<f64>() / used.len() as f64;
    (rms(used.iter().map(|&k| field.u[k] - u - mean)), rms(used.iter().map(|&k| f64::from(field.uncertainty_u[k]))))
}

#[test]
fn the_claimed_uncertainty_follows_the_true_scatter() {
    for (noise, lost, diameter) in
        [(0.02, 0.0, 2.5), (0.05, 0.0, 2.5), (0.1, 0.0, 2.5), (0.02, 0.1, 2.5), (0.05, 0.05, 4.0)]
    {
        let scene = Scene { width: 512, height: 512, noise, lost, diameter, background: 0.15, ..Scene::default() };
        let (a, b) = scene.render(flow::uniform(2.3, 1.2));
        let (truth, claimed) = compare(&analyze(&a, &b, None, &Settings::default()).unwrap(), 2.3);
        assert!(
            (claimed / truth - 1.0).abs() < 0.3,
            "noise {noise} lost {lost} diameter {diameter}: {truth} {claimed}"
        );
    }
}

#[test]
fn noisy_parts_of_an_image_are_less_certain() {
    let render = |noise| {
        Scene { width: 256, height: 256, noise, background: 0.2, ..Scene::default() }.render(flow::uniform(1.0, 1.0))
    };
    let ((a, b), (c, d)) = (render(0.0), render(0.12));
    let halves =
        |p: &Image, q: &Image| Image::from_fn(256, 256, |x, y| if x < 128 { p.get(x, y) } else { q.get(x, y) });
    let field = analyze(&halves(&a, &c), &halves(&b, &d), None, &Settings::default()).unwrap();
    let side = |keep: &dyn Fn(f64) -> bool| {
        rms((0..field.len())
            .filter(|k| keep(field.x[k % field.columns()]))
            .map(|k| f64::from(field.uncertainty_v[k]))
            .filter(|v| v.is_finite()))
    };
    assert!(side(&|x| x > 150.0) > 2.0 * side(&|x| x < 100.0));
}

#[test]
fn an_ensemble_is_more_certain_than_one_pair() {
    let pair = |k: usize| {
        Scene { width: 256, height: 256, noise: 0.08, background: 0.2, seed: k as u64, ..Scene::default() }
            .render(flow::uniform(2.0, 0.0))
    };
    let (a, b) = pair(0);
    let one = compare(&analyze(&a, &b, None, &Settings::default()).unwrap(), 2.0).1;
    let (truth, claimed) = compare(&analyze_ensemble(16, |k| Ok(pair(k)), None, &Settings::default()).unwrap(), 2.0);
    assert!((claimed / (one / 4.0) - 1.0).abs() < 0.3, "{one} {claimed}");
    assert!((claimed / truth - 1.0).abs() < 0.4, "{truth} {claimed}");
}

#[test]
fn it_can_be_left_out() {
    let (a, b) = Scene { width: 128, height: 128, ..Scene::default() }.render(flow::uniform(1.0, 0.0));
    let field = analyze(&a, &b, None, &Settings { uncertainty: false, ..Settings::default() }).unwrap();
    assert!(field.uncertainty_u.is_empty() && field.uncertainty_v.is_empty());
}

#[test]
fn every_measured_vector_has_an_estimate() {
    for weighting in [Weighting::Uniform, Weighting::Gaussian] {
        for noise in [0.0, 0.05] {
            let (a, b) = Scene { width: 256, height: 256, noise, ..Scene::default() }.render(flow::uniform(2.3, 1.2));
            let field = analyze(&a, &b, None, &Settings { weighting, ..Settings::default() }).unwrap();
            let missing =
                (0..field.len()).filter(|&k| field.status[k].is_measured() && !(field.uncertainty_u[k] > 0.0)).count();
            assert_eq!(missing, 0, "{weighting:?} {noise}");
        }
    }
}
