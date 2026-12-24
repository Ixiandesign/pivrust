//! Plots of vector fields as SVG, and the colour scales they use.

use std::fmt::Write;

use image::{ExtendedColorType, ImageEncoder};

use crate::calibration::Calibration;
use crate::derive::{compute, Derivative, Quantity};
use crate::{Error, Image, Result, Status, VectorField};

const INK: &str = "#191919";
const QUIET: &str = "#666666";
const REPLACED: &str = "#f47230";
/// Light to dark blue for magnitudes.
const BLUES: [[u8; 3]; 7] = [
    [0xf4, 0xf8, 0xfe],
    [0xcc, 0xe3, 0xfd],
    [0x9d, 0xc8, 0xf7],
    [0x6a, 0xab, 0xf1],
    [0x33, 0x8c, 0xed],
    [0x1b, 0x64, 0xbe],
    [0x0e, 0x3d, 0x7e],
];
/// Blue over gray to red for signed values.
const SIGNED: [[u8; 3]; 7] = [
    [0x0e, 0x3d, 0x7e],
    [0x33, 0x8c, 0xed],
    [0x9d, 0xc8, 0xf7],
    [0xef, 0xef, 0xef],
    [0xf4, 0xa9, 0xa6],
    [0xdc, 0x3c, 0x3d],
    [0x7d, 0x14, 0x18],
];

/// Colours for a range of values.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ColorScale {
    /// The values at the two ends. Values beyond take the colour of the end.
    pub limits: [f64; 2],
    /// Blue over gray to red instead of light to dark blue. Use it with limits that lie equally far from zero.
    pub signed: bool,
}

impl ColorScale {
    /// A scale between two limits.
    pub fn new(limits: [f64; 2], signed: bool) -> Self {
        Self { limits, signed }
    }

    /// A scale that spans all but the most extreme 1 % of the values; centred on zero if signed.
    pub fn of(values: &[f64], signed: bool) -> Self {
        let mut found: Vec<f64> = values.iter().copied().filter(|v| v.is_finite()).collect();
        if found.is_empty() {
            return Self::new([0.0, 1.0], signed);
        }
        found.sort_by(f64::total_cmp);
        let at = |q: f64| found[((found.len() - 1) as f64 * q).round() as usize];
        let (low, high) = (at(0.005), at(0.995));
        let limits = if signed {
            let far = low.abs().max(high.abs());
            [-far, far]
        } else {
            [low, high]
        };
        // a constant field needs a range as well
        if limits[1] - limits[0] > 1e-12 * limits[1].abs().max(1e-300) {
            Self::new(limits, signed)
        } else {
            Self::new([limits[0] - 0.5, limits[1] + 0.5], signed)
        }
    }

    /// Red, green and blue for a value.
    pub fn color(&self, value: f64) -> [u8; 3] {
        let stops = if self.signed { &SIGNED } else { &BLUES };
        let place =
            ((value - self.limits[0]) / (self.limits[1] - self.limits[0])).clamp(0.0, 1.0) * (stops.len() - 1) as f64;
        let k = (place as usize).min(stops.len() - 2);
        let f = place - k as f64;
        std::array::from_fn(|c| (f64::from(stops[k][c]) * (1.0 - f) + f64::from(stops[k + 1][c]) * f).round() as u8)
    }
}

/// About `count` round numbers between two values, in rising order.
pub fn ticks(from: f64, to: f64, count: usize) -> Vec<f64> {
    let (low, high) = (from.min(to), from.max(to));
    if !(from - to).is_finite() {
        return Vec::new();
    }
    if high == low {
        return vec![low];
    }
    let rough = (high - low) / count.max(1) as f64;
    let power = 10f64.powf(rough.log10().floor());
    let step =
        [1.0, 2.0, 5.0, 10.0].into_iter().map(|m| m * power).find(|s| *s >= rough * 0.999).unwrap_or(10.0 * power);
    let decimals = (-(step.log10() + 1e-9).floor()).max(0.0) as i32;
    let round = |v: f64| {
        let scale = 10f64.powi(decimals);
        (v * scale).round() / scale + 0.0
    };
    let first = (low / step - 1e-9).ceil() as i64;
    let last = (high / step + 1e-9).floor() as i64;
    (first..=last).map(|k| round(k as f64 * step)).collect()
}

/// What a plot shows.
#[derive(Clone, Debug, PartialEq)]
pub struct Plot {
    /// Colour the background by this quantity.
    pub quantity: Option<Quantity>,
    /// How to take its derivatives.
    pub derivative: Derivative,
    /// Ends of the colour scale; from the values if not set.
    pub limits: Option<[f64; 2]>,
    /// Draw arrows.
    pub arrows: bool,
    /// Draw every n-th arrow along both axes; 0 chooses so that they do not crowd.
    pub every: usize,
    /// Length of the arrows relative to the automatic choice.
    pub arrow_scale: f64,
    /// Title, or an empty string.
    pub title: String,
    /// Width of the drawing in px.
    pub width: usize,
}

impl Default for Plot {
    fn default() -> Self {
        Self {
            quantity: None,
            derivative: Derivative::Central,
            limits: None,
            arrows: true,
            every: 0,
            arrow_scale: 1.0,
            title: String::new(),
            width: 900,
        }
    }
}

impl Plot {
    /// Draw the field as an SVG document. The first row of the grid is on top, as in the image. An image, with the
    /// calibration that was applied to the field, can lie beneath.
    ///
    /// # Errors
    /// If the width is too small for a plot.
    pub fn svg(&self, field: &VectorField, beneath: Option<(&Image, &Calibration)>) -> Result<String> {
        if self.width < 200 || !(self.arrow_scale > 0.0) {
            return Err(Error::setting("width", "a plot needs at least 200 px and a positive arrow scale"));
        }
        let (dx, dy) = field.spacing();
        let ends = |axis: &[f64], step: f64| (axis[0] - step / 2.0, axis[axis.len() - 1] + step / 2.0);
        // with an image the plot shows all of it, without one the cells of the grid
        let (x, y) = match beneath {
            Some((image, c)) => {
                let (scale, up) = (c.length_per_px, if c.y_up { -1.0 } else { 1.0 });
                let at_x = |p: f64| (p - c.origin.0) * scale;
                let at_y = |p: f64| up * (p - c.origin.1) * scale;
                ((at_x(-0.5), at_x(image.width() as f64 - 0.5)), (at_y(-0.5), at_y(image.height() as f64 - 0.5)))
            }
            None => (ends(&field.x, dx), ends(&field.y, dy)),
        };
        let bar = self.quantity.is_some();
        let (left, top) = (64.0, if self.title.is_empty() { 14.0 } else { 40.0 });
        let right = if bar { 104.0 } else { 18.0 };
        let wide = self.width as f64 - left - right;
        let tall = (wide * ((y.1 - y.0) / (x.1 - x.0)).abs()).clamp(40.0, 6.0 * wide);
        let height = top + tall + 80.0;
        let px = |v: f64| left + (v - x.0) / (x.1 - x.0) * wide;
        let py = |v: f64| top + (v - y.0) / (y.1 - y.0) * tall;

        let mut out = format!(
            r##"<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="{0}" height="{1:.0}" viewBox="0 0 {0} {1:.0}" font-family="Segoe UI, Helvetica, Arial, sans-serif" font-size="13" fill="{QUIET}">
<rect width="100%" height="100%" fill="#ffffff"/>
"##,
            self.width, height
        );
        if !self.title.is_empty() {
            let _ = writeln!(
                out,
                r#"<text x="{left}" y="25" font-size="16" font-weight="600" fill="{INK}">{}</text>"#,
                escape(&self.title)
            );
        }
        let picture = |out: &mut String, png: &[u8], from: (f64, f64), to: (f64, f64)| {
            let (w, h) = (to.0 - from.0, to.1 - from.1);
            let data = base64(png);
            let _ = writeln!(
                out,
                r#"<image x="{:.2}" y="{:.2}" width="{w:.2}" height="{h:.2}" preserveAspectRatio="none" style="image-rendering:pixelated" xlink:href="data:image/png;base64,{data}"/>"#,
                from.0, from.1
            );
        };
        if let Some((image, _)) = beneath {
            let pixels = image.to_u8();
            picture(
                &mut out,
                &encode(&pixels, image.width(), image.height(), ExtendedColorType::L8),
                (left, top),
                (left + wide, top + tall),
            );
        }
        if let Some(quantity) = self.quantity {
            let values = compute(field, quantity, self.derivative);
            let scale = self
                .limits
                .map_or_else(|| ColorScale::of(&values, quantity.signed()), |l| ColorScale::new(l, quantity.signed()));
            let opacity = if beneath.is_some() { 170 } else { 255 };
            let pixels: Vec<u8> = values
                .iter()
                .flat_map(|v| {
                    let [r, g, b] = scale.color(*v);
                    if v.is_nan() {
                        [0; 4]
                    } else {
                        [r, g, b, opacity]
                    }
                })
                .collect();
            let (cx, cy) = (ends(&field.x, dx), ends(&field.y, dy));
            let heat = encode(&pixels, field.columns(), field.rows(), ExtendedColorType::Rgba8);
            picture(&mut out, &heat, (px(cx.0), py(cy.0)), (px(cx.1), py(cy.1)));
            color_bar(
                &mut out,
                &scale,
                &label(quantity.name(), &quantity.unit(&field.units)),
                left + wide + 18.0,
                top,
                tall,
            );
        }
        if self.arrows {
            self.draw_arrows(&mut out, field, beneath.is_some(), &px, &py, top + tall);
        }
        axes(&mut out, field, (x, y), (left, top, wide, tall), &px, &py);
        out.push_str("</svg>\n");
        Ok(out)
    }

    fn draw_arrows(
        &self,
        out: &mut String,
        field: &VectorField,
        on_image: bool,
        px: &dyn Fn(f64) -> f64,
        py: &dyn Fn(f64) -> f64,
        bottom: f64,
    ) {
        let (dx, dy) = field.spacing();
        let cell = (px(dx) - px(0.0)).abs().min((py(dy) - py(0.0)).abs());
        let every = if self.every > 0 { self.every } else { (14.0 / cell).ceil().max(1.0) as usize };
        let mut speeds: Vec<f64> = field.magnitude().into_iter().filter(|s| s.is_finite()).collect();
        speeds.sort_by(f64::total_cmp);
        let fast = speeds.get(speeds.len().saturating_sub(1) * 99 / 100).copied().unwrap_or(0.0);
        if fast <= 0.0 {
            return;
        }
        let length = 1.3 * cell * every as f64 * self.arrow_scale;
        // the drawing may stretch the axes and turn y around, and so must the arrows
        let turn = ((px(1.0) - px(0.0)).signum(), (py(1.0) - py(0.0)).signum());
        let scale = length / fast;
        let mut paths = [String::new(), String::new()];
        for row in (every / 2..field.rows()).step_by(every) {
            for column in (every / 2..field.columns()).step_by(every) {
                let k = field.index(column, row);
                let (u, v) = (field.u[k] * scale * turn.0, field.v[k] * scale * turn.1);
                if (u + v).is_finite() {
                    let group = usize::from(field.status[k] == Status::Replaced);
                    arrow(&mut paths[group], px(field.x[column]), py(field.y[row]), u, v);
                }
            }
        }
        let main = if on_image { "#ffd84d" } else { INK };
        let mut legend = px(field.x[0]).min(px(field.x[field.columns() - 1])).max(64.0);
        for (class, color, path) in [("vectors", main, &paths[0]), ("replaced", REPLACED, &paths[1])] {
            if !path.is_empty() {
                let _ = writeln!(out, r#"<path class="{class}" fill="{color}" d="{path}"/>"#);
            }
        }
        // an arrow of a round length as the key
        let round = ticks(0.0, fast * (40.0 / length).max(1.0), 2).into_iter().find(|t| *t > 0.0).unwrap_or(fast);
        let y = bottom + 62.0;
        let mut key = String::new();
        arrow(&mut key, legend, y - 4.0, round * scale, 0.0);
        let _ = writeln!(out, r#"<path class="key" fill="{INK}" d="{key}"/>"#);
        legend += round * scale + 8.0;
        let text = format!("{} {}", number(round), field.units.velocity);
        let _ = writeln!(out, r#"<text x="{legend:.1}" y="{y:.1}">{}</text>"#, escape(&text));
        if !paths[1].is_empty() {
            legend += 7.5 * text.chars().count() as f64 + 24.0;
            let mut key = String::new();
            arrow(&mut key, legend, y - 4.0, 18.0, 0.0);
            let _ = writeln!(out, r#"<path class="key" fill="{REPLACED}" d="{key}"/>"#);
            let _ = writeln!(out, r#"<text x="{:.1}" y="{y:.1}">replaced</text>"#, legend + 26.0);
        }
    }
}

/// Outline of an arrow from `(x, y)` along `(u, v)`.
fn arrow(path: &mut String, x: f64, y: f64, u: f64, v: f64) {
    let length = u.hypot(v);
    if length < 0.3 {
        let _ = write!(path, "M{:.1} {:.1}h1v1h-1z", x - 0.5, y - 0.5);
        return;
    }
    let (a, b) = (u / length, v / length);
    let head = (0.38 * length).clamp(1.5, 8.0);
    let (thin, thick) = ((0.05 * length).clamp(0.45, 0.9), 0.42 * head);
    let at = |along: f64, across: f64| (x + along * a - across * b, y + along * b + across * a);
    let neck = length - head;
    let points = [
        at(0.0, thin),
        at(neck, thin),
        at(neck, thick),
        at(length, 0.0),
        at(neck, -thick),
        at(neck, -thin),
        at(0.0, -thin),
    ];
    for (k, (p, q)) in points.iter().enumerate() {
        let _ = write!(path, "{}{p:.1} {q:.1}", if k == 0 { 'M' } else { 'L' });
    }
    path.push('z');
}

fn axes(
    out: &mut String,
    field: &VectorField,
    (x, y): ((f64, f64), (f64, f64)),
    (left, top, wide, tall): (f64, f64, f64, f64),
    px: &dyn Fn(f64) -> f64,
    py: &dyn Fn(f64) -> f64,
) {
    let _ = writeln!(
        out,
        r##"<rect x="{left}" y="{top}" width="{wide:.1}" height="{tall:.1}" fill="none" stroke="#b8b8b8"/>"##
    );
    let bottom = top + tall;
    let mut marks = String::new();
    for t in ticks(x.0, x.1, (wide / 90.0) as usize) {
        let at = px(t);
        let _ = write!(marks, "M{at:.1} {bottom:.1}v5");
        let _ =
            writeln!(out, r#"<text x="{at:.1}" y="{:.1}" text-anchor="middle">{}</text>"#, bottom + 19.0, number(t));
    }
    for t in ticks(y.0, y.1, (tall / 60.0).max(1.0) as usize) {
        let at = py(t);
        let _ = write!(marks, "M{left} {at:.1}h-5");
        let _ = writeln!(out, r#"<text x="{}" y="{:.1}" text-anchor="end">{}</text>"#, left - 9.0, at + 4.5, number(t));
    }
    let _ = writeln!(out, r##"<path d="{marks}" stroke="#b8b8b8"/>"##);
    let (across, down) = (escape(&label("x", &field.units.length)), escape(&label("y", &field.units.length)));
    let _ = writeln!(
        out,
        r#"<text x="{:.1}" y="{:.1}" text-anchor="middle">{across}</text>"#,
        left + wide / 2.0,
        bottom + 38.0
    );
    let _ = writeln!(
        out,
        r#"<text transform="translate(15 {:.1}) rotate(-90)" text-anchor="middle">{down}</text>"#,
        top + tall / 2.0
    );
}

fn color_bar(out: &mut String, scale: &ColorScale, name: &str, x: f64, top: f64, tall: f64) {
    let steps = 64;
    let [low, high] = scale.limits;
    out.push_str("<g>");
    for k in 0..steps {
        let [r, g, b] = scale.color(high - (high - low) * (k as f64 + 0.5) / f64::from(steps));
        let y = top + tall * f64::from(k) / f64::from(steps);
        let _ = write!(
            out,
            r##"<rect x="{x:.1}" y="{y:.2}" width="14" height="{:.2}" fill="#{r:02x}{g:02x}{b:02x}"/>"##,
            tall / f64::from(steps) + 0.5
        );
    }
    out.push_str("</g>\n");
    for t in ticks(low, high, (tall / 50.0).clamp(2.0, 8.0) as usize) {
        let y = top + (high - t) / (high - low) * tall;
        let _ = writeln!(out, r#"<text x="{:.1}" y="{:.1}">{}</text>"#, x + 20.0, y + 4.5, number(t));
    }
    let _ = writeln!(
        out,
        r#"<text transform="translate({:.1} {:.1}) rotate(-90)" text-anchor="middle">{}</text>"#,
        x + 78.0,
        top + tall / 2.0,
        escape(name)
    );
}

fn label(name: &str, unit: &str) -> String {
    let name = name.replace('_', " ");
    if unit.is_empty() {
        name
    } else {
        format!("{name} [{unit}]")
    }
}

/// A short text for a tick: no exponent for everyday sizes, a true minus sign.
pub fn number(value: f64) -> String {
    let size = value.abs();
    let text = if size != 0.0 && !(1e-4..1e6).contains(&size) { format!("{value:e}") } else { format!("{value}") };
    text.replace('-', "\u{2212}")
}

fn escape(text: &str) -> String {
    text.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

/// Turn an SVG document into a PNG image, `scale` px per unit. Text uses the fonts of the system.
///
/// # Errors
/// If the document is no SVG or the image would be empty or too large.
#[cfg(feature = "png")]
pub fn png(svg: &str, scale: f32) -> Result<Vec<u8>> {
    use resvg::{tiny_skia, usvg};
    let failed = |reason: String| Error::Computation(format!("the plot cannot be drawn: {reason}"));
    let fonts = usvg::FontdbResolver::system();
    let resolvers = usvg::Resolvers { font: &fonts, ..usvg::Resolvers::default() };
    let tree = usvg::Tree::from_str(svg, &usvg::Options::default(), &resolvers).map_err(|e| failed(e.to_string()))?;
    let side = |length: f32| (length * scale).round() as u32;
    let mut pixels = tiny_skia::Pixmap::new(side(tree.size().width()), side(tree.size().height()))
        .ok_or_else(|| failed("its size is impossible".into()))?;
    resvg::render(&tree, tiny_skia::Transform::from_scale(scale, scale), &mut pixels.as_mut());
    pixels.encode_png().map_err(|e| failed(e.to_string()))
}

fn encode(pixels: &[u8], width: usize, height: usize, kind: ExtendedColorType) -> Vec<u8> {
    let mut out = Vec::new();
    let encoder = image::codecs::png::PngEncoder::new(&mut out);
    encoder.write_image(pixels, width as u32, height as u32, kind).expect("the buffer has the size of the image");
    out
}

fn base64(bytes: &[u8]) -> String {
    const LETTERS: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for part in bytes.chunks(3) {
        let bits = (0..3).fold(0u32, |sum, k| sum << 8 | u32::from(*part.get(k).unwrap_or(&0)));
        for k in 0..4 {
            out.push(if k <= part.len() { LETTERS[(bits >> (18 - 6 * k)) as usize & 63] as char } else { '=' });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    #[test]
    fn base64_matches_the_published_examples() {
        for (plain, coded) in [("", ""), ("f", "Zg=="), ("fo", "Zm8="), ("foo", "Zm9v"), ("foobar", "Zm9vYmFy")] {
            assert_eq!(super::base64(plain.as_bytes()), coded);
        }
    }
}
