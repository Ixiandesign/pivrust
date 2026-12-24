use pivrust::synthetic::{flow, Scene};
use pivrust::wofv::{analyze, Settings};
use pivrust::{Error, Mask, Status, VectorField};

fn error(field: &VectorField, truth: impl Fn(f64, f64) -> (f64, f64)) -> f64 {
    let (mut sum, mut n) = (0.0, 0.0);
    for k in 0..field.len() {
        let (x, y) = (field.x[k % field.columns()], field.y[k / field.columns()]);
        if field.status[k].is_measured() && x > 24.0 && y > 24.0 && x < 232.0 && y < 232.0 {
            let (u, v) = truth(x, y);
            sum += (field.u[k] - u).powi(2) + (field.v[k] - v).powi(2);
            n += 2.0;
        }
    }
    (sum / n).sqrt()
}

#[test]
fn optical_flow_measures_a_vortex_at_every_step() {
    let truth = flow::lamb_oseen(128.0, 128.0, 300.0, 30.0);
    let (a, b) = Scene { width: 257, height: 257, density: 0.08, ..Scene::default() }.render(truth);
    let field = analyze(&a, &b, None, &Settings { step: 4, ..Settings::default() }).unwrap();
    assert_eq!((field.columns(), field.rows()), (64, 64));
    assert_eq!((field.x[0], field.x[1]), (1.5, 5.5));
    let e = error(&field, truth);
    assert!(e < 0.1, "{e}");
}

#[test]
fn masked_parts_stay_empty() {
    let (a, b) = Scene { width: 200, height: 160, ..Scene::default() }.render(flow::uniform(1.5, 0.5));
    let mask = Mask::from_fn(200, 160, |_, y| y < 40);
    let field = analyze(&a, &b, Some(&mask), &Settings { step: 8, ..Settings::default() }).unwrap();
    for k in 0..field.len() {
        let y = field.y[k / field.columns()];
        assert_eq!(field.status[k] == Status::Masked, y < 40.0, "{y}");
        assert_eq!(field.u[k].is_nan(), y < 40.0);
    }
}

#[test]
fn impossible_settings_and_small_images_are_refused() {
    let (a, b) = Scene { width: 100, height: 50, ..Scene::default() }.render(flow::uniform(1.0, 0.0));
    assert!(matches!(analyze(&a, &b, None, &Settings::default()), Err(Error::Size(_))));
    let (a, b) = Scene { width: 100, height: 100, ..Scene::default() }.render(flow::uniform(1.0, 0.0));
    assert!(matches!(
        analyze(&a, &b, None, &Settings { step: 0, ..Settings::default() }),
        Err(Error::Setting { name: "step", .. })
    ));
    assert!(matches!(
        analyze(&a, &b, None, &Settings { smoothness: f64::NAN, ..Settings::default() }),
        Err(Error::Setting { name: "smoothness", .. })
    ));
}
