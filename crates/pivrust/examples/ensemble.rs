//! One field from many pairs of a steady flow with too few particles for single pairs, as in micro-PIV.
//!
//! cargo run --release --example ensemble

use pivrust::piv::{analyze, analyze_ensemble, Settings};
use pivrust::synthetic::{flow, Scene};
use pivrust::VectorField;

fn main() -> pivrust::Result<()> {
    // about one particle per window of 32 px
    let flow = flow::taylor_green(3.0, 256.0);
    let pair = |k: usize| {
        let scene = Scene { width: 256, height: 256, density: 0.001, noise: 0.02, seed: k as u64, ..Scene::default() };
        Ok(scene.render(flow))
    };
    let settings = Settings::default();

    let (first, second) = pair(0)?;
    let single = analyze(&first, &second, None, &settings)?;
    // pairs are read when they are needed, so that long series fit into memory
    let together = analyze_ensemble(100, pair, None, &settings)?;

    let report = |name: &str, field: &VectorField| {
        let (mut sum, mut count) = (0.0, 0);
        for k in 0..field.len() {
            if field.status[k].is_measured() {
                let (u, v) = flow(field.x[k % field.columns()], field.y[k / field.columns()]);
                sum += (field.u[k] - u).powi(2) + (field.v[k] - v).powi(2);
                count += 2;
            }
        }
        let rms = (sum / f64::from(count)).sqrt();
        println!("{name}: {:.0} % of the vectors, rms error {rms:.3} px", 100.0 * field.valid_share());
    };
    report("one pair ", &single);
    report("100 pairs", &together);
    Ok(())
}
