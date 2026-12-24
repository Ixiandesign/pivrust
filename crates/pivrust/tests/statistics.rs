use pivrust::statistics::Statistics;
use pivrust::{Error, Status, VectorField};

fn field(u: f64, v: f64) -> VectorField {
    VectorField::from_fn(vec![0.0, 1.0], vec![0.0, 1.0, 2.0], |_, _| (u, v))
}

#[test]
fn mean_and_stresses_match_the_definition() {
    let samples = [(1.0, 2.0), (3.0, -1.0), (2.0, 0.5), (6.0, 4.5)];
    let mut statistics = Statistics::default();
    for (u, v) in samples {
        statistics.add(&field(u, v)).unwrap();
    }
    let out = statistics.finish(2).unwrap();
    let near = |values: &[f64], want: f64| values.iter().all(|x| (x - want).abs() < 1e-12);
    assert!(near(&out.mean.u, 3.0) && near(&out.mean.v, 1.5));
    // sums of squared deviations over n - 1
    assert!(near(&out.uu, 14.0 / 3.0) && near(&out.vv, 16.5 / 3.0) && near(&out.uv, (-1.0 + 0.0 + 1.0 + 9.0) / 3.0));
    assert!(near(&out.kinetic_energy(), 0.5 * (14.0 + 16.5) / 3.0));
    assert!(out.count.iter().all(|n| *n == 4));
    // standard error of the mean
    assert!((f64::from(out.mean.uncertainty_u[0]) - (14.0f64 / 3.0 / 4.0).sqrt()).abs() < 1e-6);
}

#[test]
fn only_measured_vectors_count() {
    let mut statistics = Statistics::default();
    for k in 0..4 {
        let mut f = field(f64::from(k), 0.0);
        if k == 3 {
            (f.u[0], f.status[0]) = (100.0, Status::Replaced);
        }
        (f.u[1], f.v[1], f.status[1]) = (f64::NAN, f64::NAN, Status::Rejected);
        f.status[2] = Status::Masked;
        statistics.add(&f).unwrap();
    }
    let out = statistics.finish(3).unwrap();
    assert_eq!((out.count[0], out.count[1], out.count[5]), (3, 0, 4));
    assert_eq!(out.mean.u[0], 1.0);
    assert!(out.mean.u[1].is_nan());
    assert_eq!((out.mean.status[1], out.mean.status[2]), (Status::Rejected, Status::Masked));
    assert!(statistics.finish(4).unwrap().mean.u[0].is_nan());
}

#[test]
fn fields_on_other_grids_are_refused() {
    let mut statistics = Statistics::default();
    assert!(matches!(statistics.finish(1), Err(Error::Computation(_))));
    statistics.add(&field(1.0, 1.0)).unwrap();
    let other = VectorField::from_fn(vec![0.0, 1.5], vec![0.0, 1.0, 2.0], |_, _| (0.0, 0.0));
    assert!(matches!(statistics.add(&other), Err(Error::Size(_))));
}
