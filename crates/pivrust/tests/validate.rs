use pivrust::validate::{fill_gaps, smooth, Checks, Limits};
use pivrust::{Reason, Status, VectorField};

fn axis(n: usize) -> Vec<f64> {
    (0..n).map(|k| 8.0 * k as f64).collect()
}

/// A smooth vortex with a little scatter.
fn field() -> VectorField {
    VectorField::from_fn(axis(20), axis(16), |x, y| {
        let wobble = 0.03 * ((x * 1.7 + y * 2.9).sin());
        (0.05 * (y - 60.0) + wobble, -0.05 * (x - 76.0) - wobble)
    })
}

fn off() -> Checks {
    Checks { median_threshold: None, ..Checks::default() }
}

#[test]
fn a_smooth_field_passes_the_median_test() {
    assert!(Checks::default().flag(&field()).iter().all(Option::is_none));
}

#[test]
fn the_median_test_finds_planted_outliers_and_nothing_else() {
    let mut f = field();
    // alone, at an edge, at a corner, and two side by side
    let planted = [f.index(7, 5), f.index(0, 9), f.index(19, 15), f.index(12, 10), f.index(13, 10)];
    for &k in &planted {
        f.u[k] += 4.0;
        f.v[k] -= 3.0;
    }
    let flagged: Vec<usize> = (0..f.len())
        .filter({
            let flags = Checks::default().flag(&f);
            move |&k| flags[k] == Some(Reason::Neighbours)
        })
        .collect();
    let mut expected = planted.to_vec();
    expected.sort_unstable();
    assert_eq!(flagged, expected);
}

#[test]
fn each_check_uses_its_own_quantity() {
    let mut f = field();
    f.correlation = vec![0.8; f.len()];
    f.peak_ratio = vec![3.0; f.len()];
    f.correlation[3] = 0.1;
    f.peak_ratio[4] = 1.05;
    f.u[5] = 9.0;
    let only = |checks: Checks| -> Vec<(usize, Reason)> {
        checks.flag(&f).iter().enumerate().filter_map(|(k, x)| x.map(|reason| (k, reason))).collect()
    };
    assert_eq!(only(Checks { min_correlation: Some(0.3), ..off() }), [(3, Reason::Correlation)]);
    assert_eq!(only(Checks { min_peak_ratio: Some(1.2), ..off() }), [(4, Reason::PeakRatio)]);
    let limits = Some(Limits { u: [-8.0, 8.0], v: [-8.0, 8.0] });
    assert_eq!(only(Checks { limits, ..off() }), [(5, Reason::Limits)]);
    assert_eq!(only(Checks { deviation: Some(4.0), ..off() }), [(5, Reason::Deviation)]);
    // a vector that fails two checks gives the first
    assert_eq!(only(Checks { limits, deviation: Some(4.0), ..off() }), [(5, Reason::Limits)]);
    assert!(only(off()).is_empty());
}

#[test]
fn missing_vectors_are_not_flagged_and_do_not_disturb_their_neighbours() {
    let mut f = field();
    for column in 5..9 {
        let k = f.index(column, 4);
        (f.u[k], f.v[k], f.status[k]) = (f64::NAN, f64::NAN, Status::Masked);
    }
    assert!(Checks::default().flag(&f).iter().all(Option::is_none));
}

#[test]
fn applying_the_checks_empties_the_vectors_and_says_so() {
    let mut f = field();
    let k = f.index(7, 5);
    f.u[k] = 30.0;
    assert_eq!(Checks::default().apply(&mut f), 1);
    assert!(f.u[k].is_nan() && f.v[k].is_nan());
    assert_eq!((f.status[k], f.reason[k]), (Status::Rejected, Some(Reason::Neighbours)));
    assert_eq!(f.reason.iter().flatten().count(), 1);
    assert!(f.valid_share() < 1.0);
    // filling the gap keeps what was wrong
    fill_gaps(&mut f).unwrap();
    assert_eq!((f.status[k], f.reason[k]), (Status::Replaced, Some(Reason::Neighbours)));
}

#[test]
fn gaps_are_filled_smoothly_and_marked_but_masked_points_stay_empty() {
    let truth = field();
    let mut f = truth.clone();
    let (gap, wall) = (f.index(7, 5), f.index(3, 3));
    for (k, status) in [(gap, Status::Rejected), (wall, Status::Masked)] {
        (f.u[k], f.v[k], f.status[k]) = (f64::NAN, f64::NAN, status);
    }
    fill_gaps(&mut f).unwrap();
    assert!((f.u[gap] - truth.u[gap]).abs() < 0.1 && (f.v[gap] - truth.v[gap]).abs() < 0.1);
    assert_eq!(f.status[gap], Status::Replaced);
    assert!(f.u[wall].is_nan() && f.status[wall] == Status::Masked);
}

#[test]
fn smoothing_removes_scatter_and_keeps_the_flow() {
    let truth = VectorField::from_fn(axis(20), axis(16), |x, y| (0.05 * (y - 60.0), -0.05 * (x - 76.0)));
    let mut state = 1u32;
    let mut scatter = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        f64::from(state >> 16) / 65536.0 - 0.5
    };
    let mut f = VectorField::from_fn(axis(20), axis(16), |x, y| {
        (0.05 * (y - 60.0) + scatter(), -0.05 * (x - 76.0) + scatter())
    });
    let error =
        |f: &VectorField| (f.u.iter().zip(&truth.u).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / f.len() as f64).sqrt();
    let before = error(&f);
    smooth(&mut f, None).unwrap();
    assert!(error(&f) < 0.4 * before, "{} {before}", error(&f));
}
