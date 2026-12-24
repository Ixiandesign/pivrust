//! From two images to a table and a plot.
//!
//! cargo run --release --example first_field -- first.tif second.tif
//!
//! Without files it makes its own images of a vortex.

use std::path::Path;

use pivrust::derive::Quantity;
use pivrust::piv::{analyze, Settings};
use pivrust::render::Plot;
use pivrust::{io, suggest, synthetic, validate};

fn main() -> pivrust::Result<()> {
    let files: Vec<String> = std::env::args().skip(1).collect();
    let (first, second, settings) = match files.as_slice() {
        [a, b] => {
            let (first, second) = (io::read_image(Path::new(a))?, io::read_image(Path::new(b))?);
            let found = suggest::suggest(&first, &second)?;
            println!(
                "particle images of {:.1} px, displacements up to {:.1} px",
                found.particle_diameter, found.largest_displacement
            );
            for note in &found.notes {
                println!("{note}");
            }
            (first, second, found.settings)
        }
        _ => {
            let (first, second) = synthetic::Scene { noise: 0.02, ..Default::default() }
                .render(synthetic::flow::lamb_oseen(255.5, 255.5, 1500.0, 45.0));
            (first, second, Settings::default())
        }
    };

    let mut field = analyze(&first, &second, None, &settings)?;
    println!("{} vectors, {:.1} % passed the checks", field.len(), 100.0 * field.valid_share());

    // rejected vectors are NaN; fill them only if a later step cannot do without
    let filled = validate::fill_gaps(&mut field)?;
    println!("{filled} filled in from their neighbours");

    io::write_field(Path::new("field.csv"), &field, &[])?;
    let plot = Plot { quantity: Some(Quantity::Vorticity), ..Plot::default() };
    std::fs::write("field.svg", plot.svg(&field, None)?).expect("the folder can be written to");
    println!("wrote field.csv and field.svg");
    Ok(())
}
