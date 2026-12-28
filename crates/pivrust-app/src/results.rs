//! The panel on the right: what is shown, its numbers and plots, and saving.

use std::path::{Path, PathBuf};

use eframe::egui::{
    self, vec2, Button, Color32, ColorImage, ComboBox, DragValue, Grid, RichText, ScrollArea, Sense, Slider, Ui,
};
use egui_phosphor::regular as icon;
use egui_plot::{Bar, BarChart, Line, Plot, PlotPoints, Points, Polygon};
use pivrust::calibration::Calibration;
use pivrust::derive::{compute, Derivative, Quantity};
use pivrust::export::{write_plot, Export};
use pivrust::render::{self, ColorScale};
use pivrust::sample::value_at;
use pivrust::{Image, Reason, Status, VectorField};

use crate::session::Session;
use crate::settings::{choose, named, row, section};
use crate::theme::{palette, REPLACED};
use crate::view::View;

type Point = (f64, f64);

/// The field on screen with everything derived from it.
pub struct Shown {
    key: (u64, usize, bool, Calibration, Quantity, Derivative, Option<[f64; 2]>),
    /// Changes whenever the picture does.
    pub version: u64,
    /// In px, as the canvas needs it.
    pub pixels: VectorField,
    /// In the units of the calibration.
    pub field: VectorField,
    pub values: Vec<f64>,
    pub scale: ColorScale,
    pub unit: String,
    /// A long, but not extreme displacement in px. Sets the length of the arrows.
    pub typical: f64,
}

/// The value below which this share of the finite values lies.
fn quantile(values: &[f64], share: f64) -> Option<f64> {
    let mut sorted: Vec<f64> = values.iter().copied().filter(|v| v.is_finite()).collect();
    sorted.sort_by(f64::total_cmp);
    sorted.get(((sorted.len().max(1) - 1) as f64 * share).round() as usize).copied()
}

impl Shown {
    pub fn picture(&self) -> ColorImage {
        let color = |v: &f64| {
            let [r, g, b] = self.scale.color(*v);
            if v.is_finite() {
                Color32::from_rgb(r, g, b)
            } else {
                Color32::TRANSPARENT
            }
        };
        let size = [self.pixels.columns(), self.pixels.rows()];
        ColorImage::new(size, self.values.iter().map(color).collect())
    }

    /// The vector whose cell holds this pixel.
    pub fn nearest(&self, p: Point) -> Option<usize> {
        let (dx, dy) = self.pixels.spacing();
        let place = |axis: &[f64], step: f64, at: f64| {
            let k = ((at - axis.first()?) / step).round();
            (k >= 0.0 && k < axis.len() as f64).then_some(k as usize)
        };
        let (column, row) = (place(&self.pixels.x, dx, p.0)?, place(&self.pixels.y, dy, p.1)?);
        Some(self.pixels.index(column, row))
    }

    pub fn describe(&self, k: usize) -> String {
        let why = |state: &str| self.field.reason[k].map_or(state.to_string(), |reason| format!("{state}: {reason}"));
        let status = match self.field.status[k] {
            Status::Masked => return "masked".into(),
            Status::Rejected => return why("rejected"),
            Status::Replaced => why("replaced"),
            Status::SecondPeak => "second peak".into(),
            _ => "measured".into(),
        };
        let mut text =
            format!("u {}  v {} {}", number(self.field.u[k]), number(self.field.v[k]), self.field.units.velocity);
        if let (Some(u), Some(v)) = (self.field.uncertainty_u.get(k), self.field.uncertainty_v.get(k)) {
            if u.is_finite() && v.is_finite() {
                text += &format!("  ±{}", number(u.hypot(*v) as f64));
            }
        }
        text + "  " + &status
    }
}

/// Four digits are enough for reading; files keep them all.
fn number(value: f64) -> String {
    let size = value.abs();
    if value != 0.0 && !(1e-4..1e6).contains(&size) {
        return format!("{value:.2e}").replace('-', "−");
    }
    let digits = if value == 0.0 { 0 } else { (3 - size.log10().floor() as i32).clamp(0, 5) as usize };
    let text = format!("{value:.digits$}");
    let text = if text.contains('.') { text.trim_end_matches('0').trim_end_matches('.') } else { &text };
    text.replace('-', "−")
}

/// The quantity along a line, both in units: distance, value.
pub fn along(shown: &Shown, line: [Point; 2], length_per_px: f64) -> Vec<[f64; 2]> {
    let [a, b] = line;
    let length = (b.0 - a.0).hypot(b.1 - a.1);
    let (dx, dy) = shown.pixels.spacing();
    let steps = (length / dx.min(dy) * 2.0).ceil().clamp(1.0, 4000.0) as usize;
    let at = |k: usize| {
        let t = k as f64 / steps as f64;
        let value = value_at(&shown.pixels, &shown.values, a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1));
        value.map(|value| [t * length * length_per_px, value])
    };
    (0..=steps).filter_map(at).collect()
}

/// Bars of a histogram: middle and share in percent.
fn histogram(values: &[f64], limits: [f64; 2], count: usize) -> Vec<(f64, f64)> {
    let width = (limits[1] - limits[0]) / count as f64;
    if !(width > 0.0) {
        return Vec::new();
    }
    let mut bins = vec![0.0; count];
    let mut total = 0.0;
    for v in values.iter().filter(|v| v.is_finite()) {
        total += 1.0;
        let k = ((v - limits[0]) / width).floor();
        if (0.0..count as f64).contains(&k) || *v == limits[1] {
            bins[(k as usize).min(count - 1)] += 1.0;
        }
    }
    let middle = |k: usize| limits[0] + (k as f64 + 0.5) * width;
    bins.iter().enumerate().map(|(k, n)| (middle(k), 100.0 * n / f64::max(total, 1.0))).collect()
}

const FORMATS: [(&str, &str); 9] = [
    ("csv", "CSV table"),
    ("npz", "NumPy"),
    ("mat", "MATLAB"),
    ("vtk", "ParaView (VTK)"),
    ("nc", "NetCDF"),
    ("dat", "Tecplot"),
    ("json", "JSON"),
    ("svg", "Plot, SVG"),
    ("png", "Plot, PNG"),
];

fn title(quantity: Quantity) -> &'static str {
    match quantity {
        Quantity::U => "Velocity u",
        Quantity::V => "Velocity v",
        Quantity::Speed => "Speed",
        Quantity::Angle => "Direction",
        Quantity::Vorticity => "Vorticity",
        Quantity::Divergence => "Divergence",
        Quantity::StrainXx => "Strain rate xx",
        Quantity::StrainYy => "Strain rate yy",
        Quantity::StrainXy => "Strain rate xy",
        Quantity::ShearRate => "Shear rate",
        Quantity::QCriterion => "Q criterion",
        Quantity::SwirlingStrength => "Swirling strength",
        other => other.name(),
    }
}

pub struct Results {
    pub quantity: Quantity,
    pub derivative: Derivative,
    /// Ends of the colour scale, if not automatic.
    pub limits: Option<[f64; 2]>,
    shown: Option<Shown>,
    count: u64,
    formats: Vec<&'static str>,
    extra: Vec<Quantity>,
    average: bool,
    /// A folder whose files would be replaced.
    replace: Option<PathBuf>,
}

impl Default for Results {
    fn default() -> Self {
        Self {
            quantity: Quantity::Speed,
            derivative: Derivative::Central,
            limits: None,
            shown: None,
            count: 0,
            formats: vec!["csv"],
            extra: vec![Quantity::Vorticity],
            average: true,
            replace: None,
        }
    }
}

impl Results {
    pub fn shown(&self) -> Option<&Shown> {
        self.shown.as_ref()
    }

    /// Follow the session.
    pub fn update(&mut self, session: &mut Session) {
        let calibration = session.config.calibration.clone();
        let place = (session.version(), session.current, session.show_mean);
        let (quantity, derivative) = (self.quantity, self.derivative);
        let key = (place.0, place.1, place.2, calibration, quantity, derivative, self.limits);
        if self.shown.as_ref().is_some_and(|s| s.key == key) {
            return;
        }
        let Some(pixels) = session.field().cloned() else {
            self.shown = None;
            return;
        };
        let field = if key.3 == Calibration::default() { pixels.clone() } else { key.3.apply(&pixels) };
        let values = compute(&field, quantity, derivative);
        let scale = match self.limits {
            Some(limits) => ColorScale::new(limits, quantity.signed()),
            None => ColorScale::of(&values, quantity.signed()),
        };
        self.count += 1;
        let typical = quantile(&pixels.magnitude(), 0.95).unwrap_or(0.0);
        let unit = quantity.unit(&field.units);
        self.shown = Some(Shown { key, version: self.count, pixels, field, values, scale, unit, typical });
    }

    pub fn show(&mut self, ui: &mut Ui, session: &mut Session, view: &mut View) {
        ScrollArea::vertical().auto_shrink(false).show(ui, |ui| {
            // room for the scroll bar
            ui.set_width(ui.available_width() - 8.0);
            if self.shown.is_none() {
                ui.add_space(8.0);
                ui.strong("Results");
                ui.weak(if session.has_images() {
                    "Analyse a pair to see its vectors here, with colour maps, statistics and profiles."
                } else {
                    "Vectors, statistics and profiles appear here after the analysis."
                });
                return;
            }
            section(ui, "Display", title(self.quantity), true, |ui| self.display(ui, view));
            section(ui, "Numbers", "", true, |ui| self.numbers(ui));
            section(ui, "Distribution", "", true, |ui| self.distribution(ui, session));
            let hint = if view.profile_line.is_some() { "" } else { "draw a line" };
            section(ui, "Profile", hint, view.profile_line.is_some(), |ui| self.profile(ui, session, view));
            let count = session.result_count();
            let text = if count == 1 { "1 field".into() } else { format!("{count} fields") };
            section(ui, "Save", &text, true, |ui| self.save(ui, session, view));
        });
    }

    fn display(&mut self, ui: &mut Ui, view: &mut View) {
        row(ui, "Colour by", "The quantity behind the arrows", |ui| {
            let combo =
                ComboBox::from_id_salt("quantity").selected_text(title(self.quantity)).width(150.0).show_ui(ui, |ui| {
                    for q in Quantity::ALL {
                        if ui.selectable_value(&mut self.quantity, q, title(q)).clicked() {
                            self.limits = None;
                        }
                    }
                });
            named(combo.response, "Colour by");
        });
        let Some(shown) = &self.shown else { return };
        colour_bar(ui, shown);
        let scale = shown.scale.limits;
        row(ui, "Limits", "Ends of the colour scale", |ui| {
            let mut own = self.limits.is_some();
            if ui.checkbox(&mut own, "Fixed").on_hover_text("Keep the same scale for every pair").changed() {
                self.limits = own.then_some(scale);
            }
            if let Some([low, high]) = &mut self.limits {
                let speed = ((*high - *low).abs() * 0.01).max(1e-6);
                ui.add(DragValue::new(low).speed(speed).max_decimals(4));
                ui.add(DragValue::new(high).speed(speed).max_decimals(4));
                if *high <= *low {
                    *high = *low + speed;
                }
            }
        });
        let derived = !matches!(self.quantity, Quantity::U | Quantity::V | Quantity::Speed | Quantity::Angle);
        if derived {
            row(ui, "Derivative", "How velocity gradients are calculated", |ui| {
                choose(ui, "Derivative", &mut self.derivative, &DERIVATIVES);
            });
        }
        row(ui, "Arrow length", "1 makes long arrows reach the next one", |ui| {
            let slider = Slider::new(&mut view.arrow_scale, 0.2..=6.0).logarithmic(true).max_decimals(1);
            named(ui.add(slider), "Arrow length");
        });
    }

    fn numbers(&mut self, ui: &mut Ui) {
        let Some(shown) = &self.shown else { return };
        let field = &shown.field;
        let count = |f: &dyn Fn(Status) -> bool| field.status.iter().filter(|s| f(**s)).count();
        let all = field.len() - count(&|s| s == Status::Masked);
        let share = |n: usize| format!("{n}  ({:.1} %)", 100.0 * n as f64 / all.max(1) as f64);
        let finite = |values: &[f64]| values.iter().copied().filter(|v| v.is_finite()).collect::<Vec<f64>>();
        let summary = |values: &[f64]| {
            let v = finite(values);
            let mean = v.iter().sum::<f64>() / v.len().max(1) as f64;
            let spread = (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / v.len().max(1) as f64).sqrt();
            format!("{} ± {}", number(mean), number(spread))
        };
        Grid::new("numbers").num_columns(2).spacing(vec2(12.0, 4.0)).show(ui, |ui| {
            let mut line = |name: &str, value: String, hint: &str| {
                ui.weak(name).on_hover_text(hint);
                ui.label(value);
                ui.end_row();
            };
            line("Vectors", format!("{} × {}", field.columns(), field.rows()), "Columns and rows of the grid");
            line("Measured", share(count(&Status::is_measured)), "Passed all checks");
            line(
                "Replaced",
                share(count(&|s| s == Status::Replaced)),
                "Filled in from their neighbours; orange arrows",
            );
            line("Rejected", share(count(&|s| s == Status::Rejected)), "Failed a check and left empty; orange crosses");
            for reason in Reason::ALL {
                let failed = |k: &usize| !field.status[*k].is_measured() && field.reason[*k] == Some(reason);
                let n = (0..field.len()).filter(failed).count();
                if n > 0 {
                    line(&format!("  {reason}"), share(n), "Why vectors were rejected or replaced");
                }
            }
            let velocity = format!("Mean and standard deviation over the field, in {}", field.units.velocity);
            line("Mean u", summary(&field.u), &velocity);
            line("Mean v", summary(&field.v), &velocity);
            let quantity = format!("{} over the field, in {}", title(shown.key.4), shown.unit);
            line(title(shown.key.4), summary(&shown.values), &quantity);
            let errors: Vec<f64> =
                field.uncertainty_u.iter().zip(&field.uncertainty_v).map(|(u, v)| u.hypot(*v) as f64).collect();
            if let Some(error) = quantile(&errors, 0.5) {
                let hint = "Median standard uncertainty of the vectors, from the correlation statistics. It does not include bias.";
                line("Uncertainty", format!("{} {}", number(error), field.units.velocity), hint);
            }
        });
    }

    fn distribution(&mut self, ui: &mut Ui, session: &Session) {
        let Some(shown) = &self.shown else { return };
        let mark = palette(ui.visuals().dark_mode).mark;
        let bars = histogram(&shown.values, shown.scale.limits, 40);
        let width = (shown.scale.limits[1] - shown.scale.limits[0]) / 40.0;
        let chart: Vec<Bar> = bars.iter().map(|(x, y)| Bar::new(*x, *y).width(width * 0.85)).collect();
        ui.label(RichText::new(format!("{} in {}, % of vectors", title(shown.key.4), shown.unit)).small());
        let unit = shown.unit.clone();
        plain(ui, "histogram", 110.0)
            .label_formatter(move |hover| hovered(hover, "", &unit, " %"))
            .show(ui, |plot| plot.bar_chart(BarChart::new("share", chart).color(mark)));

        ui.add_space(4.0);
        ui.label(RichText::new(format!("v over u in {}", shown.field.units.velocity)).small());
        let field = &shown.field;
        let every = (field.len() / 4000).max(1);
        let of = |replaced: bool| -> PlotPoints<'static> {
            let points = (0..field.len()).filter(|k| (field.status[*k] == Status::Replaced) == replaced);
            points.step_by(every).filter(|k| field.u[*k].is_finite()).map(|k| [field.u[k], field.v[k]]).collect()
        };
        let (measured, replaced) = (of(false), of(true));
        let calibration = &session.config.calibration;
        let limits = session.config.piv.checks.limits.map(|l| {
            let speed = calibration.length_per_px / calibration.interval;
            let up = if calibration.y_up { -1.0 } else { 1.0 };
            let at = |u: f64, v: f64| [u * speed - calibration.offset.0, up * v * speed - calibration.offset.1];
            let ([a, b], [c, d]) = (l.u, l.v);
            vec![at(a, c), at(b, c), at(b, d), at(a, d)]
        });
        let unit = shown.field.units.velocity.clone();
        plain(ui, "scatter", 170.0)
            .data_aspect(1.0)
            .label_formatter(move |hover| hovered(hover, &unit, &unit, ""))
            .show(ui, |plot| {
                if let Some(limits) = limits {
                    let edge = egui::Stroke::new(1.5, mark);
                    plot.polygon(Polygon::new("limits", limits).fill_color(Color32::TRANSPARENT).stroke(edge));
                }
                plot.points(Points::new("measured", measured).radius(1.6).color(mark.gamma_multiply(0.6)));
                plot.points(Points::new("replaced", replaced).radius(2.0).color(REPLACED));
            });
        ui.horizontal(|ui| {
            key(ui, mark, "measured");
            key(ui, REPLACED, "replaced");
        });
    }

    fn profile(&mut self, ui: &mut Ui, session: &mut Session, view: &mut View) {
        let Some(shown) = &self.shown else { return };
        let Some(line) = view.profile_line else {
            ui.weak("Pick the profile tool above the image and drag a line across the flow.");
            return;
        };
        let points = along(shown, line, session.config.calibration.length_per_px);
        if points.is_empty() {
            ui.weak("There are no vectors along this line.");
        }
        let length = shown.field.units.length.clone();
        ui.label(RichText::new(format!("{} in {} over {length}", title(shown.key.4), shown.unit)).small());
        let mark = palette(ui.visuals().dark_mode).mark;
        let unit = shown.unit.clone();
        let curve = Line::new("profile", points.iter().copied().collect::<PlotPoints<'_>>()).color(mark).width(2.0);
        let (near, value) = (length.clone(), unit.clone());
        plain(ui, "profile", 150.0)
            .label_formatter(move |hover| hovered(hover, &near, &value, ""))
            .show(ui, |plot| plot.line(curve));
        ui.horizontal(|ui| {
            if ui.button("Save as CSV…").clicked() {
                let dialog = rfd::FileDialog::new().add_filter("CSV table", &["csv"]).set_file_name("profile.csv");
                if let Some(path) = dialog.save_file() {
                    let head = format!("distance [{length}],{} [{unit}]\n", shown.key.4);
                    let rows: String = points.iter().map(|[d, v]| format!("{d},{v}\n")).collect();
                    session.report(std::fs::write(&path, head + &rows), &path);
                }
            }
            if ui.button("Remove line").clicked() {
                view.profile_line = None;
            }
        });
    }

    fn figure(&self) -> render::Plot {
        render::Plot {
            quantity: Some(self.quantity),
            derivative: self.derivative,
            limits: self.limits,
            ..render::Plot::default()
        }
    }

    pub fn export(&self) -> Export {
        // the first quantity colours the plots, so it is the one on screen
        let mut quantities = vec![self.quantity];
        quantities.extend(self.extra.iter().copied().filter(|q| *q != self.quantity));
        Export { formats: self.formats.iter().map(ToString::to_string).collect(), quantities, plot: self.figure() }
    }

    fn save(&mut self, ui: &mut Ui, session: &mut Session, view: &View) {
        ui.weak("Formats");
        Grid::new("formats").num_columns(2).spacing(vec2(16.0, 2.0)).show(ui, |ui| {
            for (k, (extension, name)) in FORMATS.iter().enumerate() {
                let mut on = self.formats.contains(extension);
                if ui.checkbox(&mut on, *name).changed() {
                    self.formats.retain(|f| f != extension);
                    if on {
                        self.formats.push(extension);
                    }
                }
                if k % 2 == 1 {
                    ui.end_row();
                }
            }
        });
        let chosen = self.extra.len();
        ui.collapsing(format!("Further quantities ({chosen})"), |ui| {
            for q in Quantity::ALL.into_iter().filter(|q| !matches!(q, Quantity::U | Quantity::V)) {
                let mut on = self.extra.contains(&q);
                if ui.checkbox(&mut on, title(q)).changed() {
                    self.extra.retain(|e| *e != q);
                    if on {
                        self.extra.push(q);
                    }
                }
            }
        });
        let several = session.result_count() > 1;
        if several {
            ui.checkbox(&mut self.average, "Also the mean, with Reynolds stresses");
        }
        let ready = !session.busy() && !self.formats.is_empty();
        ui.horizontal(|ui| {
            let button = Button::new(format!("{}  Save results…", icon::FLOPPY_DISK));
            let hint = "Choose a folder for all fields and the settings behind them";
            if ui.add_enabled(ready, button).on_hover_text(hint).clicked() {
                self.pick_and_save(session);
            }
            if ui.button("Save figure…").on_hover_text("The field on screen as SVG or PNG").clicked() {
                let dialog = rfd::FileDialog::new().add_filter("SVG", &["svg"]).add_filter("PNG", &["png"]);
                if let Some(path) = dialog.set_file_name("field.svg").save_file() {
                    let written = self.write_figure(&path, session, view.show_image);
                    session.report(written, &path);
                }
            }
        });
    }

    /// Ask for a folder and save everything there.
    pub fn pick_and_save(&mut self, session: &mut Session) {
        if let Some(folder) = rfd::FileDialog::new().set_title("Folder for the results").pick_folder() {
            self.save_in(folder, session, false);
        }
    }

    /// The question whether files may be replaced, if it is open.
    pub fn question(&mut self, ui: &mut Ui, session: &mut Session) -> bool {
        let Some(folder) = self.replace.clone() else { return false };
        ui.label(icon::WARNING);
        ui.label(format!("{} already holds results with these names.", folder.display()));
        if ui.button("Replace them").clicked() {
            self.save_in(folder, session, true);
        }
        if ui.button("Keep them").clicked() {
            self.replace = None;
        }
        true
    }

    /// Save, or ask first if files would be replaced.
    pub fn save_in(&mut self, folder: PathBuf, session: &mut Session, replace: bool) {
        let (export, mean) = (self.export(), self.average && session.result_count() > 1);
        if !replace && session.would_replace(&folder, &export, mean) {
            self.replace = Some(folder);
            return;
        }
        self.replace = None;
        session.save(folder, export, mean);
    }

    fn write_figure(&self, path: &Path, session: &mut Session, beneath: bool) -> pivrust::Result<()> {
        let Some(shown) = &self.shown else { return Ok(()) };
        let calibration = session.config.calibration.clone();
        let image: Option<Image> = if beneath { session.image().cloned() } else { None };
        write_plot(path, &self.figure().svg(&shown.field, image.as_ref().map(|i| (i, &calibration)))?)
    }
}

const DERIVATIVES: [(Derivative, &str, &str); 2] = [
    (Derivative::Central, "Central difference", "From two neighbours; resolves the most"),
    (Derivative::LeastSquares, "Least squares", "From five points; less than half the scatter, smooths small vortices"),
];

fn key(ui: &mut Ui, color: Color32, name: &str) {
    let (rect, _) = ui.allocate_exact_size(vec2(8.0, 12.0), Sense::hover());
    ui.painter().circle_filled(rect.center(), 4.0, color);
    ui.label(RichText::new(name).small());
}

/// A plot that shows its data and nothing else: it does not move.
fn plain(ui: &Ui, name: &'static str, height: f32) -> Plot<'static> {
    Plot::new(name)
        .height(height)
        .allow_drag(false)
        .allow_zoom(false)
        .allow_scroll(false)
        .allow_boxed_zoom(false)
        .show_background(false)
        .y_axis_min_width(34.0)
        .grid_spacing(egui::Rangef::new(16.0, 60.0))
        .grid_color(palette(ui.visuals().dark_mode).line)
        .grid_fade(0.0)
}

fn hovered(hover: &egui_plot::HoverPosition<'_>, x: &str, y: &str, percent: &str) -> Option<String> {
    let position = match hover {
        egui_plot::HoverPosition::NearDataPoint { position, .. } => position,
        egui_plot::HoverPosition::Elsewhere { .. } => return None,
    };
    let y = if percent.is_empty() { format!(" {y}") } else { percent.to_string() };
    Some(format!("{} {x}\n{}{y}", number(position.x), number(position.y)))
}

fn colour_bar(ui: &mut Ui, shown: &Shown) {
    let (rect, response) = ui.allocate_exact_size(vec2(ui.available_width(), 34.0), Sense::hover());
    let bar = egui::Rect::from_min_size(rect.min + vec2(14.0, 2.0), vec2(rect.width() - 28.0, 12.0));
    let [low, high] = shown.scale.limits;
    let at = |t: f64| low + t * (high - low);
    let painter = ui.painter_at(rect);
    let steps = bar.width().max(1.0) as usize;
    for k in 0..steps {
        let [r, g, b] = shown.scale.color(at((k as f64 + 0.5) / steps as f64));
        let from = egui::pos2(bar.left() + k as f32, bar.top());
        painter.rect_filled(egui::Rect::from_min_size(from, vec2(1.5, bar.height())), 0.0, Color32::from_rgb(r, g, b));
    }
    let (ink, font) = (ui.visuals().text_color(), egui::FontId::proportional(11.5));
    for tick in render::ticks(low, high, 4) {
        let x = bar.left() + ((tick - low) / (high - low)) as f32 * bar.width();
        painter.vline(x, bar.bottom()..=bar.bottom() + 3.0, egui::Stroke::new(1.0, ink));
        painter.text(
            egui::pos2(x, bar.bottom() + 4.0),
            egui::Align2::CENTER_TOP,
            render::number(tick),
            font.clone(),
            ink,
        );
    }
    response.on_hover_text(format!("{} in {}", title(shown.key.4), shown.unit));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn shown() -> Shown {
        let axis = |n: usize| (0..n).map(|k| 8.0 + 16.0 * k as f64).collect::<Vec<f64>>();
        let pixels = VectorField::from_fn(axis(6), axis(4), |x, _| (x, 0.0));
        let values = compute(&pixels, Quantity::Speed, Derivative::Central);
        Shown {
            key: (0, 0, false, Calibration::default(), Quantity::Speed, Derivative::Central, None),
            version: 1,
            scale: ColorScale::of(&values, false),
            field: pixels.clone(),
            unit: "px/pair".into(),
            typical: 1.0,
            pixels,
            values,
        }
    }

    #[test]
    fn the_vector_under_the_pointer_is_found() {
        let shown = shown();
        assert_eq!(shown.nearest((25.0, 38.0)), Some(shown.pixels.index(1, 2)));
        assert_eq!((shown.nearest((-20.0, 8.0)), shown.nearest((8.0, 80.0))), (None, None));
        assert!(shown.describe(1).contains("u 24") && shown.describe(1).contains("measured"));
    }

    #[test]
    fn a_profile_is_in_units_and_skips_what_lies_outside() {
        let line = along(&shown(), [(8.0, 8.0), (88.0, 8.0)], 0.5);
        assert_eq!((line[0], *line.last().unwrap()), ([0.0, 8.0], [40.0, 88.0]));
        assert!(along(&shown(), [(300.0, 300.0), (400.0, 300.0)], 1.0).is_empty());
    }

    #[test]
    fn numbers_are_short() {
        let texts = [0.0, 1.130897, -0.000332496, 961.04, 12345.6, 2.6e-5, 100.0].map(number);
        assert_eq!(texts, ["0", "1.131", "−0.00033", "961", "12346", "2.60e−5", "100"]);
    }

    #[test]
    fn a_histogram_gives_shares() {
        let bars = histogram(&[0.0, 0.1, 0.9, 1.0, f64::NAN], [0.0, 1.0], 2);
        assert_eq!(bars, [(0.25, 50.0), (0.75, 50.0)]);
        assert!(histogram(&[1.0], [1.0, 1.0], 4).is_empty());
    }
}
