//! Physical units, mean flow, Reynolds stresses and a profile from a series of pairs.
//!
//! cargo run --release --example turbulence

use pivrust::calibration::Calibration;
use pivrust::derive::{compute, Derivative, Quantity};
use pivrust::piv::{analyze, Settings};
use pivrust::sample::{circulation, profile};
use pivrust::statistics::Statistics;
use pivrust::synthetic::{flow, Scene};

fn main() -> pivrust::Result<()> {
    // 20 µm per pixel, 100 µs between the exposures, y upwards from the middle of the image
    let calibration = Calibration {
        length_per_px: 0.02,
        length_unit: "mm".into(),
        interval: 1e-4,
        time_unit: "s".into(),
        origin: (127.5, 127.5),
        y_up: true,
        ..Calibration::default()
    };

    // a vortex that wanders from pair to pair
    let mut statistics = Statistics::default();
    for k in 0..20u32 {
        let wander = 4.0 * f64::from(k).sin();
        let scene = Scene { width: 256, height: 256, noise: 0.02, seed: k.into(), ..Scene::default() };
        let (first, second) = scene.render(flow::lamb_oseen(127.5 + wander, 127.5, 600.0, 30.0));
        let field = analyze(&first, &second, None, &Settings::default())?;
        statistics.add(&calibration.apply(&field))?;
    }

    // only where at least 10 of the 20 fields have a vector
    let averages = statistics.finish(10)?;
    let strongest = averages.kinetic_energy().into_iter().filter(|k| k.is_finite()).fold(0.0, f64::max);
    println!("largest turbulent kinetic energy {strongest:.0} mm²/s²");

    let vorticity = compute(&averages.mean, Quantity::Vorticity, Derivative::Central);
    let peak =
        vorticity.into_iter().filter(|w| w.is_finite()).fold(0.0, |a: f64, w| if w.abs() > a.abs() { w } else { a });
    println!("vorticity in the core {peak:.0} 1/s");

    let square = [(-1.6, -1.6), (1.6, -1.6), (1.6, 1.6), (-1.6, 1.6), (-1.6, -1.6)];
    println!("circulation around a square of 3.2 mm: {:.0} mm²/s", circulation(&averages.mean, &square)?);

    println!("\nx [mm]   v [mm/s]");
    let line = profile(&averages.mean, &[(-2.0, 0.0), (2.0, 0.0)], 0.5)?;
    for (x, v) in line.x.iter().zip(&line.v) {
        println!("{x:6.2} {v:9.1}");
    }
    Ok(())
}
