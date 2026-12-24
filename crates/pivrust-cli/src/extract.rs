//! `extract`: values along lines and inside regions.

use std::fmt::Write;
use std::path::PathBuf;

use pivrust::derive::{compute, Derivative, Quantity};
use pivrust::io::read_field;
use pivrust::sample::{circulation, flux, profile, streamline, Region};
use pivrust::VectorField;
use serde_json::{json, Value};

use crate::args::{self, all_points, Points};
use crate::output::{may_write, name, short, value, Failure, Report};

/// A field and the points of a line or region.
#[derive(clap::Args)]
pub struct Place {
    /// A field in CSV or JSON
    field: PathBuf,
    /// Points as X,Y in units of the field; with negative numbers write --points=-1,0:1,0
    #[arg(long, required = true, num_args = 1.., value_name = "X,Y", value_parser = args::points)]
    points: Vec<Points>,
}

impl Place {
    fn read(&self) -> Result<(VectorField, Vec<(f64, f64)>), Failure> {
        Ok((read_field(&self.field)?, all_points(&self.points)))
    }
}

#[derive(clap::Args)]
pub struct Table {
    /// Write the table to this CSV file instead of the screen
    #[arg(long, short, value_name = "FILE")]
    output: Option<PathBuf>,
    /// Replace an existing file
    #[arg(long)]
    force: bool,
}

impl Table {
    fn report(&self, names: &[&str], columns: &[&[f64]]) -> Result<Report, Failure> {
        let mut text = names.join(",") + "\n";
        for row in 0..columns[0].len() {
            let cells: Vec<String> = columns.iter().map(|c| c[row].to_string()).collect();
            let _ = writeln!(text, "{}", cells.join(","));
        }
        let list = |c: &[f64]| Value::Array(c.iter().map(|v| value(*v)).collect());
        let json = Value::Object(names.iter().zip(columns).map(|(n, c)| (n.to_string(), list(c))).collect());
        let Some(path) = &self.output else {
            return Ok(Report::new(text, json));
        };
        may_write([path.as_path()], self.force)?;
        std::fs::write(path, text).map_err(|e| Failure::failed(format!("{}: {e}", path.display())))?;
        Ok(Report::new(format!("wrote {}", name(path)), json))
    }
}

#[derive(clap::Subcommand)]
pub enum Extract {
    /// Velocities along a line
    Profile {
        #[command(flatten)]
        place: Place,
        /// Distance between values; that of the grid if not given
        #[arg(long, value_name = "LENGTH")]
        spacing: Option<f64>,
        #[command(flatten)]
        table: Table,
    },
    /// Integral of the velocity around a closed line
    Circulation(Place),
    /// Integral of the velocity across a line: volume per time and depth
    Flux(Place),
    /// Mean, scatter, extremes and integral of a quantity inside a polygon
    Region {
        #[command(flatten)]
        place: Place,
        #[arg(long, short, value_name = "NAME", value_parser = args::quantity, default_value = "speed",
              help = format!("One of {}", args::QUANTITIES))]
        quantity: Quantity,
    },
    /// The path of a particle that follows the field
    Streamline {
        /// A field in CSV or JSON
        field: PathBuf,
        /// Where it starts, in units of the field
        #[arg(long, value_name = "X,Y", value_parser = args::point, allow_hyphen_values = true)]
        start: (f64, f64),
        /// Distance between points; half that of the grid if not given
        #[arg(long, value_name = "LENGTH")]
        spacing: Option<f64>,
        /// Largest number of points
        #[arg(long, value_name = "N", default_value_t = 1000)]
        steps: usize,
        #[command(flatten)]
        table: Table,
    },
}

fn grid(field: &VectorField) -> f64 {
    let (dx, dy) = field.spacing();
    dx.abs().min(dy.abs())
}

fn single(what: &str, number: f64, unit: String) -> Report {
    Report::new(format!("{what} {} {unit}", short(number)), json!({ "value": value(number), "unit": unit }))
}

impl Extract {
    pub fn run(&self) -> Result<Report, Failure> {
        match self {
            Self::Profile { place, spacing, table } => {
                let (field, points) = place.read()?;
                let p = profile(&field, &points, spacing.unwrap_or_else(|| grid(&field)))?;
                table.report(
                    &["distance", "x", "y", "u", "v", "tangential", "normal"],
                    &[&p.distance, &p.x, &p.y, &p.u, &p.v, &p.tangential, &p.normal],
                )
            }
            Self::Circulation(place) => {
                let (field, points) = place.read()?;
                let unit = format!("{} {}", field.units.velocity, field.units.length);
                Ok(single("circulation", circulation(&field, &points)?, unit))
            }
            Self::Flux(place) => {
                let (field, points) = place.read()?;
                let unit = format!("{} {}", field.units.velocity, field.units.length);
                Ok(single("flux", flux(&field, &points)?, unit))
            }
            Self::Region { place, quantity } => {
                let (field, points) = place.read()?;
                let r = Region::of(&field, &compute(&field, *quantity, Derivative::Central), &points)?;
                let unit = quantity.unit(&field.units);
                let text = format!(
                    "{quantity} at {} points in {unit}\nmean       {}\ndeviation  {}\nsmallest   {}\nlargest    {}\nintegral   {} {unit} {}²\n",
                    r.count, short(r.mean), short(r.deviation), short(r.minimum), short(r.maximum), short(r.integral), field.units.length
                );
                let json = json!({
                    "quantity": quantity.name(), "unit": unit, "points": r.count, "mean": value(r.mean),
                    "deviation": value(r.deviation), "minimum": value(r.minimum), "maximum": value(r.maximum),
                    "integral": value(r.integral),
                });
                Ok(Report::new(text, json))
            }
            Self::Streamline { field, start, spacing, steps, table } => {
                let field = read_field(field)?;
                let line = streamline(&field, *start, spacing.unwrap_or_else(|| grid(&field) / 2.0), *steps);
                if line.len() < 2 {
                    return Err(Failure::failed("there is no flow at the start of the streamline"));
                }
                let (x, y): (Vec<f64>, Vec<f64>) = line.into_iter().unzip();
                table.report(&["x", "y"], &[&x, &y])
            }
        }
    }
}
