use pivrust::synthetic::{flow, Scene};
use pivrust::Image;

fn centroid(image: &Image) -> (f64, f64, f64) {
    let (mut sum, mut sx, mut sy) = (0.0, 0.0, 0.0);
    for y in 0..image.height() {
        for x in 0..image.width() {
            let v = f64::from(image.get(x, y));
            sum += v;
            sx += v * x as f64;
            sy += v * y as f64;
        }
    }
    (sx / sum, sy / sum, sum)
}

#[test]
fn a_seed_always_gives_the_same_images() {
    let scene = Scene { width: 64, height: 48, noise: 0.02, lost: 0.1, ..Scene::default() };
    let (a, b) = scene.render(flow::uniform(1.5, -0.5));
    let (c, d) = scene.render(flow::uniform(1.5, -0.5));
    assert_eq!((a.data(), b.data()), (c.data(), d.data()));
    let (e, _) = Scene { seed: 1, ..scene }.render(flow::uniform(1.5, -0.5));
    assert_ne!(a.data(), e.data());
}

#[test]
fn a_particle_moves_by_the_displacement_and_keeps_its_light() {
    let scene = Scene { width: 41, height: 41, ..Scene::clean() };
    let (a, b) = scene.render_particles(&[(20.0, 20.0)], flow::uniform(2.3, -1.1));
    let ((xa, ya, light_a), (xb, yb, light_b)) = (centroid(&a), centroid(&b));
    // the displacement belongs to the point midway between the two exposures
    assert!((xa - (20.0 - 1.15)).abs() < 1e-3 && (ya - (20.0 + 0.55)).abs() < 1e-3, "{xa} {ya}");
    assert!((xb - xa - 2.3).abs() < 1e-3 && (yb - ya + 1.1).abs() < 1e-3);
    assert!((light_a / light_b - 1.0).abs() < 1e-4);
}

#[test]
fn the_image_diameter_is_four_standard_deviations() {
    let scene = Scene { width: 61, height: 61, diameter: 8.0, ..Scene::clean() };
    let (a, _) = scene.render_particles(&[(30.0, 30.0)], flow::uniform(0.0, 0.0));
    let (cx, _, sum) = centroid(&a);
    let mut variance = 0.0;
    for y in 0..61 {
        for x in 0..61 {
            variance += f64::from(a.get(x, y)) * (x as f64 - cx).powi(2) / sum;
        }
    }
    // averaging over a pixel adds 1/12 px^2
    assert!((variance - (4.0 + 1.0 / 12.0)).abs() < 0.01, "{variance}");
}

#[test]
fn seeding_density_is_the_number_of_particles_per_pixel() {
    let light = |density: f64| {
        centroid(&Scene { width: 256, height: 256, density, ..Scene::clean() }.render(flow::uniform(0.0, 0.0)).0).2
    };
    assert!((light(0.02) / light(0.01) - 2.0).abs() < 0.15);
}

#[test]
fn lost_particles_do_not_appear_in_the_second_image() {
    let overlap = |lost: f64| {
        let (a, b) = Scene { width: 128, height: 128, lost, ..Scene::clean() }.render(flow::uniform(0.0, 0.0));
        let mean = |i: &Image| i.data().iter().sum::<f32>() / i.data().len() as f32;
        let (ma, mb) = (mean(&a), mean(&b));
        let covariance = |p: &Image, mp: f32, q: &Image, mq: f32| {
            p.data().iter().zip(q.data()).map(|(x, y)| (x - mp) * (y - mq)).sum::<f32>()
        };
        covariance(&a, ma, &b, mb) / (covariance(&a, ma, &a, ma) * covariance(&b, mb, &b, mb)).sqrt()
    };
    assert!(overlap(0.0) > 0.999);
    assert!((overlap(0.3) - 0.7).abs() < 0.08, "{}", overlap(0.3));
}

#[test]
fn noise_has_the_requested_deviation() {
    let scene = Scene { width: 200, height: 200, density: 0.0, noise: 0.05, background: 0.5, ..Scene::clean() };
    let (a, _) = scene.render(flow::uniform(0.0, 0.0));
    let mean = a.data().iter().sum::<f32>() / 40000.0;
    let deviation = (a.data().iter().map(|v| (v - mean).powi(2)).sum::<f32>() / 40000.0).sqrt();
    assert!((mean - 0.5).abs() < 0.002 && (deviation - 0.05).abs() < 0.001, "{mean} {deviation}");
}

#[test]
fn vortices_have_the_textbook_profile() {
    let oseen = flow::lamb_oseen(50.0, 50.0, 100.0, 10.0);
    let r: f64 = 14.0;
    let expected = 100.0 / (2.0 * std::f64::consts::PI * r) * (1.0 - (-r * r / 100.0_f64).exp());
    let (u, v) = oseen(50.0 + r, 50.0);
    assert!(u.abs() < 1e-12 && (v - expected).abs() < 1e-12);
    let rankine = flow::rankine(0.0, 0.0, 3.0, 10.0);
    assert!((rankine(5.0, 0.0).1 - 1.5).abs() < 1e-12 && (rankine(20.0, 0.0).1 - 1.5).abs() < 1e-12);
    assert_eq!(rankine(0.0, 0.0), (0.0, 0.0));
}
