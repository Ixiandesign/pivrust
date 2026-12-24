//! Small line charts as SVG.

use std::fmt::Write;

/// Blue, orange and green-blue: told apart by people with any kind of colour vision. Charts have at most three lines.
const COLOURS: [&str; 3] = ["#257de0", "#f47230", "#00b894"];
const INK: &str = "#191919";
const QUIET: &str = "#666666";
const GRID: &str = "#e7e7e7";
const FONT: &str = "font-family=\"system-ui, 'Segoe UI', Helvetica, Arial, sans-serif\"";

/// A scale of a chart.
#[derive(Clone, Debug)]
pub struct Axis {
    pub label: &'static str,
    /// The marked values. The first and last are the ends of the scale.
    pub ticks: Vec<f64>,
    /// Equal distances for equal ratios.
    pub ratio: bool,
}

/// A line of a chart.
#[derive(Clone, Debug)]
pub struct Line {
    pub name: String,
    pub points: Vec<(f64, f64)>,
}

/// A line chart.
#[derive(Clone, Debug)]
pub struct Chart {
    pub x: Axis,
    pub y: Axis,
    pub lines: Vec<Line>,
    /// Dashed horizontal lines with a name: a limit, or what others found.
    pub levels: Vec<(f64, String)>,
}

impl Axis {
    /// Position between the ends, from 0 to 1 and beyond.
    fn place(&self, value: f64) -> f64 {
        let scale = |v: f64| if self.ratio { v.ln() } else { v };
        let (low, high) = (scale(self.ticks[0]), scale(self.ticks[self.ticks.len() - 1]));
        (scale(value) - low) / (high - low)
    }
}

impl Chart {
    /// Draw it.
    pub fn svg(&self) -> String {
        assert!(self.lines.len() <= COLOURS.len(), "a chart with more lines cannot be read");
        let (width, height) = (640.0, 360.0);
        let (left, right, bottom) = (64.0, 20.0, 52.0);
        let top = if self.lines.len() > 1 { 44.0 } else { 20.0 };
        let px = |x: f64| left + self.x.place(x) * (width - left - right);
        let py = |y: f64| height - bottom - self.y.place(y) * (height - top - bottom);
        let mut s = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {width} {height}\" width=\"{width}\" height=\"{height}\" {FONT} font-size=\"12\">\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n"
        );
        for &t in &self.y.ticks {
            let y = py(t);
            let _ = writeln!(
                s,
                "<line x1=\"{left}\" x2=\"{:.1}\" y1=\"{y:.1}\" y2=\"{y:.1}\" stroke=\"{GRID}\"/><text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" fill=\"{QUIET}\">{t}</text>",
                width - right,
                left - 8.0,
                y + 4.0
            );
        }
        for &t in &self.x.ticks {
            let _ = writeln!(
                s,
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"{QUIET}\">{t}</text>",
                px(t),
                height - bottom + 18.0
            );
        }
        let _ = writeln!(
            s,
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"{INK}\">{}</text>",
            (left + width - right) / 2.0,
            height - 12.0,
            escape(self.x.label)
        );
        let middle = (top + height - bottom) / 2.0;
        let _ = writeln!(
            s,
            "<text transform=\"translate(16 {middle:.1}) rotate(-90)\" text-anchor=\"middle\" fill=\"{INK}\">{}</text>",
            escape(self.y.label)
        );
        for (level, name) in &self.levels {
            let y = py(*level);
            let _ = writeln!(
                s,
                "<line x1=\"{left}\" x2=\"{:.1}\" y1=\"{y:.1}\" y2=\"{y:.1}\" stroke=\"{QUIET}\" stroke-width=\"1.5\" stroke-dasharray=\"5 4\"/><text x=\"{:.1}\" y=\"{:.1}\" fill=\"{QUIET}\">{}</text>",
                width - right,
                left + 4.0,
                y - 6.0,
                escape(name)
            );
        }
        let mut legend = left;
        for (line, colour) in self.lines.iter().zip(COLOURS) {
            let points: Vec<String> = line
                .points
                .iter()
                .filter(|p| p.0.is_finite() && p.1.is_finite())
                .map(|&(x, y)| format!("{:.1},{:.1}", px(x), py(y)))
                .collect();
            let _ = writeln!(
                s,
                "<polyline points=\"{}\" fill=\"none\" stroke=\"{colour}\" stroke-width=\"2\" stroke-linejoin=\"round\"/>",
                points.join(" ")
            );
            for p in &points {
                let (x, y) = p.split_once(',').expect("a pair");
                let _ = writeln!(s, "<circle cx=\"{x}\" cy=\"{y}\" r=\"3.5\" fill=\"{colour}\" stroke=\"#ffffff\" stroke-width=\"1.5\"/>");
            }
            if self.lines.len() > 1 {
                let _ = writeln!(
                    s,
                    "<line x1=\"{legend:.1}\" x2=\"{:.1}\" y1=\"20\" y2=\"20\" stroke=\"{colour}\" stroke-width=\"2\"/><circle cx=\"{:.1}\" cy=\"20\" r=\"3.5\" fill=\"{colour}\"/><text x=\"{:.1}\" y=\"24\" fill=\"{INK}\">{}</text>",
                    legend + 20.0,
                    legend + 10.0,
                    legend + 26.0,
                    escape(&line.name)
                );
                legend += 44.0 + 6.6 * line.name.chars().count() as f64;
            }
        }
        s + "</svg>\n"
    }
}

fn escape(text: &str) -> String {
    text.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lines_run_between_the_ends_of_the_scales() {
        let chart = Chart {
            x: Axis { label: "wavelength", ticks: vec![20.0, 100.0, 500.0], ratio: true },
            y: Axis { label: "a < b", ticks: vec![0.0, 1.0], ratio: false },
            lines: vec![
                Line { name: "one".into(), points: vec![(20.0, 0.0), (100.0, 0.5), (500.0, 1.0)] },
                Line { name: "two".into(), points: vec![(20.0, 1.1), (500.0, f64::NAN)] },
            ],
            levels: vec![(0.9, "limit".into())],
        };
        let svg = chart.svg();
        assert!(svg.contains("points=\"64.0,308.0 342.0,176.0 620.0,44.0\""), "{svg}");
        assert!(
            svg.contains("points=\"64.0,17.6\""),
            "values off the scale are drawn off the scale, missing ones are left out"
        );
        assert!(svg.contains("a &lt; b") && svg.contains(">limit<") && svg.contains(">two<"));
    }
}
