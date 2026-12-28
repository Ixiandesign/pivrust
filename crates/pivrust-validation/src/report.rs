//! The report and the limits that results must keep.

use crate::chart::Chart;
use std::fmt::Write;

/// Something to show in a section.
pub enum Block {
    Text(String),
    Table {
        head: Vec<String>,
        rows: Vec<Vec<String>>,
    },
    /// A chart with its file name, without extension, and what it shows in words.
    Chart(&'static str, String, Chart),
}

/// A number that must stay within a limit, so that a change that makes results worse is noticed.
#[derive(Clone, Debug)]
pub struct Check {
    pub what: String,
    pub value: f64,
    pub limit: Limit,
}

#[derive(Clone, Copy, Debug)]
pub enum Limit {
    AtMost(f64),
    AtLeast(f64),
}

impl Check {
    pub fn new(what: impl Into<String>, value: f64, limit: Limit) -> Self {
        Self { what: what.into(), value, limit }
    }

    /// Whether the limit is kept. A value that is not a number does not keep it.
    pub fn kept(&self) -> bool {
        match self.limit {
            Limit::AtMost(limit) => self.value <= limit,
            Limit::AtLeast(limit) => self.value >= limit,
        }
    }
}

/// One study.
pub struct Section {
    pub title: &'static str,
    pub blocks: Vec<Block>,
    pub checks: Vec<Check>,
}

/// A row of cells from anything that can be printed.
#[macro_export]
macro_rules! row {
    ($($cell:expr),* $(,)?) => { vec![$($cell.to_string()),*] };
}

/// The report as Markdown. Charts are expected in the folder `charts` beside it.
pub fn markdown(intro: &str, sections: &[Section], references: &str) -> String {
    let mut s = String::from(intro);
    s.push_str("\n## Limits\n\nEvery run of the validation compares these numbers with their limits and fails if one of them is exceeded.\n\n");
    s.push_str("| Study | Number | Result | Limit |\n| --- | --- | ---: | ---: |\n");
    for section in sections {
        for check in &section.checks {
            let limit = match check.limit {
                Limit::AtMost(l) => format!("≤ {l}"),
                Limit::AtLeast(l) => format!("≥ {l}"),
            };
            let mark = if check.kept() { "" } else { " **broken**" };
            let _ = writeln!(s, "| {} | {} | {}{mark} | {limit} |", section.title, check.what, number(check.value));
        }
    }
    for section in sections {
        let _ = write!(s, "\n## {}\n", section.title);
        for block in &section.blocks {
            s.push('\n');
            match block {
                Block::Text(text) => {
                    s.push_str(text.trim());
                    s.push('\n');
                }
                Block::Table { head, rows } => {
                    let _ = writeln!(s, "| {} |", head.join(" | "));
                    let marks: Vec<&str> = (0..head.len()).map(|k| if k == 0 { "---" } else { "---:" }).collect();
                    let _ = writeln!(s, "| {} |", marks.join(" | "));
                    for row in rows {
                        let _ = writeln!(s, "| {} |", row.join(" | "));
                    }
                }
                Block::Chart(name, words, _) => {
                    let _ = writeln!(s, "![{words}](charts/{name}.svg)");
                }
            }
        }
    }
    s.push('\n');
    s.push_str(references);
    s
}

/// Three significant digits.
pub fn number(value: f64) -> String {
    if value == 0.0 || !value.is_finite() {
        return format!("{value}");
    }
    let digits = (2 - value.abs().log10().floor() as i32).max(0) as usize;
    format!("{value:.digits$}")
}

/// A share as a percentage.
pub fn percent(share: f64) -> String {
    format!("{:.1} %", 100.0 * share)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn broken_limits_are_named() {
        let section = Section {
            title: "Study",
            blocks: vec![
                Block::Text("Words.".into()),
                Block::Table { head: row!["a", "b"], rows: vec![row!["x", 1.5]] },
            ],
            checks: vec![
                Check::new("good", 0.01, Limit::AtMost(0.02)),
                Check::new("bad", 0.5, Limit::AtLeast(0.9)),
                Check::new("missing", f64::NAN, Limit::AtMost(1.0)),
            ],
        };
        let kept: Vec<bool> = section.checks.iter().map(Check::kept).collect();
        assert_eq!(kept, [true, false, false]);
        let text = markdown("# T\n", &[section], "## References\n");
        assert!(text.contains("| Study | good | 0.0100 | ≤ 0.02 |"), "{text}");
        assert!(text.contains("| Study | bad | 0.500 **broken** | ≥ 0.9 |"), "{text}");
        assert!(text.contains("| a | b |\n| --- | ---: |\n| x | 1.5 |\n"), "{text}");
    }

    #[test]
    fn numbers_have_three_digits() {
        let got: Vec<String> = [0.004321, 0.0999999, 12.345, 1234.5, 0.0].into_iter().map(number).collect();
        assert_eq!(got, ["0.00432", "0.1000", "12.3", "1234", "0"]);
    }
}
