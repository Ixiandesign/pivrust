//! Particle image velocimetry on the command line. See `README.md` for a tour and `pivrust help` for the reference.

mod args;
mod extract;
mod fields;
mod images;
mod output;
mod recipe;
mod run;

use std::process::ExitCode;

use clap::{Parser, Subcommand};

use output::{Failure, Report};

const EXAMPLES: &str = "\
Examples:
  pivrust suggest a.tif b.tif -o settings.toml    look at a pair and suggest settings
  pivrust run images/ -c settings.toml -o out     analyse a folder of image pairs
  pivrust plot out/0001_a.csv -q vorticity -o plot.png

Exit codes: 0 done, 1 a file or an analysis failed, 2 wrong usage or settings, 130 interrupted.";

/// Particle image velocimetry: from particle images to vector fields
#[derive(Parser)]
#[command(name = "pivrust", version, after_help = EXAMPLES, arg_required_else_help = true)]
struct Cli {
    #[command(subcommand)]
    command: Command,
    /// Print one JSON document instead of text; errors become JSON on standard error
    #[arg(long, global = true)]
    json: bool,
    /// Print errors only
    #[arg(long, short = 'Q', global = true)]
    quiet: bool,
    /// Number of threads [default: all processor cores]; it does not change the results
    #[arg(long, global = true, value_name = "N")]
    threads: Option<usize>,
}

#[derive(Subcommand)]
enum Command {
    /// Analyse images: correlation, ensemble correlation or optical flow
    Run(Box<run::Args>),
    /// Look at an image pair and suggest settings
    Suggest(recipe::Suggest),
    /// Write a settings file, or check one
    Config(recipe::Args),
    /// Prepare images: subtract the background, filter
    Preprocess(images::Preprocess),
    /// Make particle images with a known displacement
    Synth(images::Synth),
    /// Check, fill and smooth saved fields
    Clean(fields::Clean),
    /// Add vorticity, strain and other quantities to saved fields
    Derive(fields::Derive),
    /// Calculate mean flow and turbulence from several fields
    Stats(fields::Stats),
    /// Get values along lines and inside regions
    #[command(subcommand)]
    Extract(extract::Extract),
    /// Write a field in another format or in physical units
    Convert(fields::Convert),
    /// Show how much two fields differ, for example a result and the truth
    Compare(fields::Compare),
    /// Draw a field as SVG or PNG
    Plot(fields::Draw),
    /// Describe images and fields
    Info(images::Info),
}

fn execute(cli: &Cli) -> Result<Report, Failure> {
    if let Some(threads) = cli.threads {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build_global();
        pool.map_err(|e| Failure::usage(format!("--threads {threads}: {e}")))?;
    }
    match &cli.command {
        Command::Run(args) => args.run(!cli.json && !cli.quiet),
        Command::Suggest(args) => args.run(),
        Command::Config(args) => args.run(),
        Command::Preprocess(args) => args.run(),
        Command::Synth(args) => args.run(),
        Command::Clean(args) => args.run(),
        Command::Derive(args) => args.run(),
        Command::Stats(args) => args.run(),
        Command::Extract(args) => args.run(),
        Command::Convert(args) => args.run(),
        Command::Compare(args) => args.run(),
        Command::Plot(args) => args.run(),
        Command::Info(args) => args.run(),
    }
}

/// The arguments, or why they make no sense. A program that asks for JSON gets that as JSON, too.
fn arguments() -> Result<Cli, Failure> {
    let json = std::env::args_os().skip(1).take_while(|a| a != "--").any(|a| a == "--json");
    Cli::try_parse().map_err(|e| {
        if !(json && e.use_stderr()) {
            e.exit(); // prints the error or the help
        }
        let text = e.render().to_string();
        Failure::usage(text.trim_start_matches("error: ").trim_end())
    })
}

fn main() -> ExitCode {
    let cli = match arguments() {
        Ok(cli) => cli,
        Err(failure) => {
            failure.print(true);
            return ExitCode::from(failure.code);
        }
    };
    match execute(&cli) {
        Ok(report) => {
            report.print(cli.json, cli.quiet);
            ExitCode::SUCCESS
        }
        Err(failure) => {
            failure.print(cli.json);
            ExitCode::from(failure.code)
        }
    }
}

#[cfg(test)]
mod tests {
    use clap::CommandFactory;

    #[test]
    fn the_arguments_are_consistent() {
        super::Cli::command().debug_assert();
    }
}
