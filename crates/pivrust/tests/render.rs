use pivrust::calibration::Calibration;
use pivrust::derive::Quantity;
use pivrust::render::{ticks, ColorScale, Plot};
use pivrust::{Image, Status, VectorField};

fn field() -> VectorField {
    let axis = |n: usize| (0..n).map(|k| 15.5 + 16.0 * k as f64).collect::<Vec<f64>>();
    VectorField::from_fn(axis(20), axis(12), |x, y| (0.05 * (y - 100.0), -0.05 * (x - 160.0)))
}

fn count(svg: &str, class: &str) -> usize {
    let tree = roxmltree::Document::parse(svg).expect("well-formed XML");
    let node = tree.descendants().find(|n| n.attribute("class") == Some(class));
    node.and_then(|n| n.attribute("d")).map_or(0, |d| d.matches('M').count())
}

#[test]
fn a_plot_shows_an_arrow_per_vector_and_marks_replaced_ones() {
    let mut f = field();
    f.status[30] = Status::Replaced;
    (f.u[31], f.v[31], f.status[31]) = (f64::NAN, f64::NAN, Status::Rejected);
    let svg = Plot { every: 1, ..Plot::default() }.svg(&f, None).unwrap();
    assert_eq!((count(&svg, "vectors"), count(&svg, "replaced")), (238, 1));
    assert!(svg.contains("x [px]") && svg.contains("replaced"));
}

#[test]
fn dense_fields_are_thinned() {
    let axis = |n: usize| (0..n).map(|k| k as f64).collect::<Vec<f64>>();
    let f = VectorField::from_fn(axis(200), axis(150), |_, _| (1.0, 0.0));
    let n = count(&Plot::default().svg(&f, None).unwrap(), "vectors");
    assert!(n > 200 && n < 4000, "{n}");
}

#[test]
fn a_quantity_brings_its_colours_and_unit() {
    let svg = Plot { quantity: Some(Quantity::Vorticity), title: "a < b & c".into(), ..Plot::default() }
        .svg(&field(), None)
        .unwrap();
    assert!(
        svg.contains("vorticity [1/pair]")
            && svg.contains("a &lt; b &amp; c")
            && svg.contains("data:image/png;base64,")
    );
    roxmltree::Document::parse(&svg).unwrap();
}

#[test]
fn the_image_can_lie_beneath_in_physical_units() {
    let c = Calibration {
        length_per_px: 0.1,
        length_unit: "mm".into(),
        y_up: true,
        origin: (0.0, 191.0),
        ..Calibration::default()
    };
    let image = Image::from_fn(320, 192, |x, _| x as f32 / 320.0);
    let svg = Plot::default().svg(&c.apply(&field()), Some((&image, &c))).unwrap();
    assert!(svg.contains("y [mm]") && svg.contains("data:image/png;base64,"));
}

#[test]
fn signed_quantities_are_centred_on_zero() {
    let signed = ColorScale::new([-2.0, 2.0], true);
    let [r, g, b] = signed.color(0.0);
    assert!(r == g && g == b, "zero is gray");
    assert!(signed.color(2.0)[0] > signed.color(2.0)[2] && signed.color(-2.0)[2] > signed.color(-2.0)[0]);
    let plain = ColorScale::new([0.0, 1.0], false);
    let light = |c: [u8; 3]| c.iter().map(|v| u32::from(*v)).sum::<u32>();
    assert!((1..=10).all(|k| light(plain.color(f64::from(k) / 10.0)) < light(plain.color(f64::from(k - 1) / 10.0))));
    assert_eq!(plain.color(7.0), plain.color(1.0));
    let of = ColorScale::of(&[-1.0, 0.5, f64::NAN, 3.0], true);
    assert_eq!(of.limits[0], -of.limits[1]);
}

#[test]
fn ticks_are_round_numbers() {
    assert_eq!(ticks(0.0, 10.0, 5), [0.0, 2.0, 4.0, 6.0, 8.0, 10.0]);
    assert_eq!(ticks(-0.13, 0.27, 5), [-0.1, 0.0, 0.1, 0.2]);
    assert!(ticks(3.0, 3.0, 5).len() == 1 && ticks(f64::NAN, 1.0, 5).is_empty());
    assert_eq!(ticks(1000.0, 0.0, 2), [0.0, 500.0, 1000.0]);
}

#[test]
fn a_field_without_vectors_still_gives_a_plot() {
    let f = VectorField::from_fn(vec![1.0, 2.0], vec![1.0], |_, _| (f64::NAN, f64::NAN));
    let svg = Plot { quantity: Some(Quantity::Speed), ..Plot::default() }.svg(&f, None).unwrap();
    assert!(!svg.contains("NaN"));
    roxmltree::Document::parse(&svg).unwrap();
}

#[cfg(feature = "png")]
#[test]
fn a_plot_becomes_an_image_of_twice_the_size() {
    let svg = Plot { quantity: Some(Quantity::Speed), width: 300, ..Plot::default() }.svg(&field(), None).unwrap();
    let path = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("plot.png");
    std::fs::write(&path, pivrust::render::png(&svg, 2.0).unwrap()).unwrap();
    let image = pivrust::io::read_image(&path).unwrap();
    assert_eq!(image.width(), 600);
    assert!(image.get(1, 1) > 0.99 && image.data().iter().any(|v| *v < 0.3), "white margin, dark ink");
    assert!(pivrust::render::png("no plot", 1.0).is_err());
}
