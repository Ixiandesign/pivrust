use pivrust::calibration::{Calibration, Model, Rectification};
use pivrust::synthetic::{flow, Scene};
use pivrust::{Error, Image, VectorField};

fn field() -> VectorField {
    let mut f = VectorField::from_fn(vec![10.0, 20.0, 30.0], vec![5.0, 15.0], |x, y| (x / 10.0, y / 5.0));
    f.uncertainty_u = vec![0.1; 6];
    f.uncertainty_v = vec![0.2; 6];
    f
}

#[test]
fn pixels_become_lengths_and_speeds() {
    // 50 px are 1 mm, the pulses are 2 ms apart
    let c = Calibration {
        length_per_px: 0.02,
        length_unit: "mm".into(),
        interval: 0.002,
        time_unit: "s".into(),
        ..Calibration::default()
    };
    let f = c.apply(&field());
    assert!((f.x[2] - 0.6).abs() < 1e-12 && (f.y[1] - 0.3).abs() < 1e-12);
    assert!((f.u[0] - 10.0).abs() < 1e-9 && (f.v[3] - 30.0).abs() < 1e-9);
    assert!((f.uncertainty_u[0] - 1.0).abs() < 1e-6);
    assert_eq!((f.units.length.as_str(), f.units.velocity.as_str()), ("mm", "mm/s"));
}

#[test]
fn y_can_point_up_from_a_chosen_origin() {
    let c = Calibration { y_up: true, origin: (10.0, 89.0), offset: (0.5, 0.0), ..Calibration::default() };
    let f = c.apply(&field());
    // the origin is given in the image, where y points down
    assert_eq!((f.x[0], f.y[0], f.y[1]), (0.0, 84.0, 74.0));
    assert_eq!((f.u[0], f.v[0]), (0.5, -1.0));
}

#[test]
fn the_scale_follows_from_two_points() {
    let c = Calibration::default().with_distance((10.0, 10.0), (40.0, 50.0), 5.0, "mm").unwrap();
    assert!((c.length_per_px - 0.1).abs() < 1e-12 && c.length_unit == "mm");
    assert!(matches!(
        Calibration::default().with_distance((1.0, 1.0), (1.0, 1.0), 5.0, "mm"),
        Err(Error::Setting { .. })
    ));
}

fn dots(map: impl Fn(f64, f64) -> (f64, f64)) -> Vec<((f64, f64), (f64, f64))> {
    (0..7)
        .flat_map(|r| (0..9).map(move |c| (c as f64 * 25.0 + 10.0, r as f64 * 25.0 + 10.0)))
        .map(|(x, y)| (map(x, y), (x, y)))
        .collect()
}

fn tilted(x: f64, y: f64) -> (f64, f64) {
    let w = 1.0 + 4e-4 * x - 2e-4 * y;
    ((1.05 * x + 0.03 * y + 12.0) / w, (-0.02 * x + 0.98 * y + 8.0) / w)
}

#[test]
fn a_tilted_camera_is_undone_by_a_plane_projection() {
    let r = Rectification::fit(&dots(tilted), Model::Projective).unwrap();
    assert!(r.residual() < 1e-6, "{}", r.residual());
    let (x, y) = r.to_image(77.0, 33.0);
    let want = tilted(77.0, 33.0);
    assert!((x - want.0).abs() < 1e-6 && (y - want.1).abs() < 1e-6);
}

#[test]
fn lens_distortion_needs_the_cubic_model() {
    let lens = |x: f64, y: f64| {
        let (p, q) = (x - 110.0, y - 85.0);
        let k = 1.0 + 3e-6 * (p * p + q * q);
        (110.0 + p * k + 5.0, 85.0 + q * k + 5.0)
    };
    assert!(Rectification::fit(&dots(lens), Model::Projective).unwrap().residual() > 0.5);
    assert!(Rectification::fit(&dots(lens), Model::Cubic).unwrap().residual() < 1e-3);
}

#[test]
fn a_rectified_image_looks_like_the_original() {
    let (flat, _) =
        Scene { width: 230, height: 180, diameter: 4.0, ..Scene::default() }.render(flow::uniform(0.0, 0.0));
    // what the camera sees: the flat scene at the place the tilted camera shows it
    let back =
        Rectification::fit(&dots(tilted).into_iter().map(|(a, b)| (b, a)).collect::<Vec<_>>(), Model::Projective)
            .unwrap();
    let seen = back.image(&flat, 260, 200);
    let again = Rectification::fit(&dots(tilted), Model::Projective).unwrap().image(&seen, 230, 180);
    let inner = |image: &Image| Image::from_fn(150, 110, |x, y| image.get(x + 40, y + 35));
    let (p, q) = (inner(&flat), inner(&again));
    let mean = |i: &Image| i.data().iter().sum::<f32>() / i.data().len() as f32;
    let (mp, mq) = (mean(&p), mean(&q));
    let sum = |f: &dyn Fn(f32, f32) -> f32| p.data().iter().zip(q.data()).map(|(a, b)| f(a - mp, b - mq)).sum::<f32>();
    let correlation = sum(&|a, b| a * b) / (sum(&|a, _| a * a) * sum(&|_, b| b * b)).sqrt();
    assert!(correlation > 0.99, "{correlation}");
}

#[test]
fn too_few_points_or_points_on_a_line_are_refused() {
    let line: Vec<_> = (0..8).map(|k| ((k as f64, 0.0), (k as f64, 0.0))).collect();
    assert!(Rectification::fit(&line, Model::Projective).is_err());
    assert!(Rectification::fit(&dots(tilted)[..9], Model::Cubic).is_err());
}
