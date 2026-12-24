use pivrust::calibration::Calibration;
use pivrust::derive::{compute, Derivative, Quantity};
use pivrust::{Status, VectorField};

fn axis(n: usize, step: f64) -> Vec<f64> {
    (0..n).map(|k| k as f64 * step).collect()
}

fn linear(a: f64, b: f64, c: f64, d: f64) -> VectorField {
    VectorField::from_fn(axis(12, 2.0), axis(9, 3.0), |x, y| (a * x + b * y, c * x + d * y))
}

fn all_near(values: &[f64], want: f64) -> bool {
    values.iter().all(|v| (v - want).abs() < 1e-9)
}

#[test]
fn a_linear_flow_has_its_known_derivatives_everywhere() {
    let field = linear(0.3, -0.5, 0.7, 0.1);
    for method in [Derivative::Central, Derivative::LeastSquares] {
        let of = |quantity| compute(&field, quantity, method);
        assert!(all_near(&of(Quantity::Vorticity), 0.7 + 0.5));
        assert!(all_near(&of(Quantity::Divergence), 0.4));
        assert!(all_near(&of(Quantity::StrainXx), 0.3) && all_near(&of(Quantity::StrainYy), 0.1));
        assert!(all_near(&of(Quantity::StrainXy), 0.1));
        // du/dx dv/dy - du/dy dv/dx is the determinant; Q of a plane flow is minus half the trace of the squared gradient
        assert!(all_near(&of(Quantity::QCriterion), -0.5 * (0.09 + 0.01 + 2.0 * -0.35)));
        assert!(all_near(&of(Quantity::ShearRate), (2.0 * (0.09 + 0.01 + 2.0 * 0.01f64)).sqrt()));
    }
}

#[test]
fn swirling_strength_is_the_turning_rate_of_a_vortex_and_zero_in_shear() {
    let of = |f: &VectorField| compute(f, Quantity::SwirlingStrength, Derivative::Central);
    assert!(all_near(&of(&linear(0.0, -0.4, 0.4, 0.0)), 0.4));
    assert!(all_near(&of(&linear(0.0, 0.4, 0.0, 0.0)), 0.0));
}

#[test]
fn speed_and_angle_follow_the_vector() {
    let field = VectorField::from_fn(axis(3, 1.0), axis(3, 1.0), |_, _| (-3.0, 4.0));
    assert!(all_near(&compute(&field, Quantity::Speed, Derivative::Central), 5.0));
    assert!(all_near(&compute(&field, Quantity::Angle, Derivative::Central), 126.869_897_645_844_02));
}

#[test]
fn a_missing_vector_spoils_only_itself() {
    let mut field = linear(0.3, -0.5, 0.7, 0.1);
    let hole = field.index(5, 4);
    (field.u[hole], field.v[hole], field.status[hole]) = (f64::NAN, f64::NAN, Status::Rejected);
    for method in [Derivative::Central, Derivative::LeastSquares] {
        for (k, v) in compute(&field, Quantity::Vorticity, method).iter().enumerate() {
            assert!(if k == hole { v.is_nan() } else { (v - 1.2).abs() < 1e-9 }, "{method:?} {k} {v}");
        }
    }
}

#[test]
fn least_squares_passes_on_less_noise() {
    let mut random = pivrust::numerics::random::Random::new(3);
    let field = VectorField::from_fn(axis(40, 1.0), axis(40, 1.0), |_, _| (random.normal(), random.normal()));
    let power = |method| compute(&field, Quantity::Vorticity, method).iter().map(|v| v * v).sum::<f64>();
    assert!(power(Derivative::LeastSquares) < 0.35 * power(Derivative::Central));
}

#[test]
fn a_counterclockwise_vortex_is_positive_once_y_points_up() {
    // in the image y points down: a vortex that turns counterclockwise on the screen has u = y - c, v = -(x - c)
    let image = VectorField::from_fn(axis(9, 8.0), axis(9, 8.0), |x, y| (0.1 * (y - 32.0), -0.1 * (x - 32.0)));
    let turned = Calibration { y_up: true, ..Calibration::default() }.apply(&image);
    assert!(all_near(&compute(&turned, Quantity::Vorticity, Derivative::Central), 0.2));
}

#[test]
fn names_and_units_belong_together() {
    for quantity in Quantity::ALL {
        assert_eq!(quantity.name().parse::<Quantity>().unwrap(), quantity);
    }
    let units = pivrust::Units { length: "mm".into(), velocity: "mm/s".into() };
    assert_eq!(Quantity::Vorticity.unit(&units), "1/s");
    assert_eq!(Quantity::Speed.unit(&units), "mm/s");
    assert_eq!(Quantity::QCriterion.unit(&units), "1/s²");
    assert_eq!(Quantity::Vorticity.unit(&pivrust::Units::default()), "1/pair");
    assert!("nonsense".parse::<Quantity>().is_err());
}
