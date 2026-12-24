use pivrust::suggest::suggest;
use pivrust::synthetic::{flow, Scene};
use pivrust::{piv, Image};

fn pair(density: f64, diameter: f64, shift: f64) -> (Image, Image) {
    Scene { width: 512, height: 512, density, diameter, noise: 0.01, ..Scene::default() }
        .render(flow::uniform(shift, 0.0))
}

#[test]
fn it_describes_the_images() {
    for (density, diameter, shift) in [(0.02, 2.5, 6.0), (0.01, 4.0, 2.0), (0.04, 3.0, 10.0)] {
        let (a, b) = pair(density, diameter, shift);
        let s = suggest(&a, &b).unwrap();
        assert!((s.particle_diameter / diameter - 1.0).abs() < 0.35, "diameter {diameter}: {}", s.particle_diameter);
        assert!((s.density / density - 1.0).abs() < 0.45, "density {density}: {}", s.density);
        assert!((s.largest_displacement - shift).abs() < 0.5, "shift {shift}: {}", s.largest_displacement);
    }
}

#[test]
fn its_settings_work_and_adapt_to_the_seeding() {
    let last = |s: &piv::Settings| s.passes.last().unwrap().window.width;
    let (a, b) = pair(0.04, 2.5, 5.0);
    let dense = suggest(&a, &b).unwrap().settings;
    let (c, d) = pair(0.004, 2.5, 5.0);
    let sparse = suggest(&c, &d).unwrap().settings;
    assert!(last(&dense) < last(&sparse), "{} {}", last(&dense), last(&sparse));
    let field = piv::analyze(&c, &d, None, &sparse).unwrap();
    assert!(field.valid_share() > 0.97);
}

#[test]
fn the_first_window_is_large_enough_for_the_displacement() {
    let (a, b) = pair(0.02, 2.5, 22.0);
    let s = suggest(&a, &b).unwrap();
    assert!(s.settings.passes[0].window.width >= 4 * 22, "{:?}", s.settings.passes);
}

#[test]
fn it_warns_about_known_problems() {
    let (a, b) = pair(0.02, 1.0, 3.0);
    assert!(suggest(&a, &b).unwrap().notes.iter().any(|n| n.contains("peak locking")));
    let blank = Image::from_fn(128, 128, |_, _| 0.5);
    assert!(suggest(&blank, &blank).is_err());
}

#[test]
fn a_small_vortex_is_seen_with_its_full_speed_and_without_a_false_alarm() {
    let scene = Scene { noise: 0.02, ..Scene::default() };
    let (a, b) = scene.render(flow::lamb_oseen(255.5, 255.5, 1500.0, 45.0));
    let found = suggest(&a, &b).unwrap();
    assert!((found.largest_displacement - 3.38).abs() < 0.25, "{}", found.largest_displacement);
    assert_eq!(found.notes, [""; 0]);
}

#[test]
fn images_that_do_not_belong_together_are_noticed() {
    let render = |seed| Scene { seed, ..Scene::default() }.render(flow::uniform(0.0, 0.0)).0;
    let found = suggest(&render(1), &render(2)).unwrap();
    assert!(found.notes.iter().any(|n| n.contains("passed the checks")), "{:?}", found.notes);
}
