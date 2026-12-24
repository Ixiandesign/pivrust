use std::f64::consts::PI;

use pivrust::sample::{circulation, flux, inside, profile, streamline, value_at, Region};
use pivrust::VectorField;

fn axis(n: usize, step: f64) -> Vec<f64> {
    (0..n).map(|k| k as f64 * step).collect()
}

fn rotation() -> VectorField {
    VectorField::from_fn(axis(41, 5.0), axis(41, 5.0), |x, y| (-0.2 * (y - 100.0), 0.2 * (x - 100.0)))
}

fn circle(radius: f64, n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|k| 2.0 * PI * k as f64 / n as f64)
        .map(|a| (100.0 + radius * a.cos(), 100.0 + radius * a.sin()))
        .collect()
}

#[test]
fn values_between_grid_points_are_interpolated_and_outside_there_are_none() {
    let f = VectorField::from_fn(axis(4, 2.0), axis(3, 2.0), |x, y| (x + 10.0 * y, 0.0));
    assert!((value_at(&f, &f.u, 1.5, 3.25).unwrap() - 34.0).abs() < 1e-12);
    assert_eq!(value_at(&f, &f.u, 6.0, 4.0), Some(46.0));
    assert_eq!(value_at(&f, &f.u, 6.1, 0.0), None);
    // also with rows from top to bottom
    let mut g = f.clone();
    g.y = vec![4.0, 2.0, 0.0];
    assert!((value_at(&g, &g.u, 0.0, 3.0).unwrap() - 10.0).abs() < 1e-12);
}

#[test]
fn a_profile_has_components_along_and_across_its_line() {
    let line = [(100.0, 100.0), (180.0, 100.0)];
    let p = profile(&rotation(), &line, 10.0).unwrap();
    assert_eq!((p.distance.len(), p.distance[8]), (9, 80.0));
    assert!((p.normal[8].abs() - 16.0).abs() < 1e-9 && p.tangential[8].abs() < 1e-9);
    assert!((p.v[4] - 8.0).abs() < 1e-9);
}

#[test]
fn circulation_equals_vorticity_times_area() {
    let gamma = circulation(&rotation(), &circle(60.0, 720)).unwrap();
    assert!((gamma - 0.4 * PI * 3600.0).abs() < 0.001 * gamma, "{gamma}");
    let mut backwards = circle(60.0, 720);
    backwards.reverse();
    assert!((circulation(&rotation(), &backwards).unwrap() + gamma).abs() < 1e-6 * gamma);
}

#[test]
fn flux_is_the_flow_through_a_line() {
    let f = VectorField::from_fn(axis(11, 1.0), axis(11, 1.0), |_, y| (y, 0.0));
    // from bottom to top the flow in +x crosses from left to right
    assert!((flux(&f, &[(5.0, 0.0), (5.0, 10.0)]).unwrap() - 50.0).abs() < 1e-9);
    assert!((flux(&f, &[(5.0, 10.0), (5.0, 0.0)]).unwrap() + 50.0).abs() < 1e-9);
    assert!(flux(&f, &[(0.0, 5.0), (10.0, 5.0)]).unwrap().abs() < 1e-9);
}

#[test]
fn a_streamline_of_a_vortex_is_a_circle() {
    let line = streamline(&rotation(), (150.0, 100.0), 1.0, 400);
    assert!(line.len() > 300);
    assert!(line.iter().all(|(x, y)| ((x - 100.0).hypot(y - 100.0) - 50.0).abs() < 0.05));
}

#[test]
fn a_streamline_ends_at_the_border_and_where_nothing_is_known() {
    let mut f = VectorField::from_fn(axis(11, 1.0), axis(11, 1.0), |_, _| (1.0, 0.0));
    let line = streamline(&f, (5.0, 5.0), 0.5, 1000);
    assert!((line[0].0).abs() < 0.6 && (line.last().unwrap().0 - 10.0).abs() < 0.6);
    for r in 0..11 {
        let k = f.index(8, r);
        f.u[k] = f64::NAN;
    }
    assert!(streamline(&f, (5.0, 5.0), 0.5, 1000).last().unwrap().0 <= 7.6);
}

#[test]
fn a_region_is_summarised_over_the_points_inside() {
    let f = VectorField::from_fn(axis(11, 1.0), axis(11, 1.0), |x, _| (x, 0.0));
    let square = [(1.5, 1.5), (4.5, 1.5), (4.5, 4.5), (1.5, 4.5)];
    let region = Region::of(&f, &f.u, &square).unwrap();
    assert_eq!((region.count, region.mean, region.minimum, region.maximum), (9, 3.0, 2.0, 4.0));
    assert!((region.deviation - 1.0 * (6.0f64 / 8.0).sqrt()).abs() < 1e-12);
    assert!((region.integral - 27.0).abs() < 1e-12);
    assert!(inside(&square, 2.0, 2.0) && !inside(&square, 0.0, 2.0));
    assert!(Region::of(&f, &f.u, &[(20.0, 20.0), (21.0, 20.0), (21.0, 21.0)]).is_err());
}
