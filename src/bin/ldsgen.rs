//! Command-line low-discrepancy sequence generator.
//!
//! This is the Rust equivalent of the C++ `LdsGen` standalone executable. It
//! supports the same sequence types and options:
//!
//! ```text
//! ldsgen [OPTIONS]
//!
//!   -s, --sequence <TYPE>  Sequence type: vdc, halton, circle, disk, sphere
//!   -n, --count <N>        Number of points to generate (default: 10)
//!   -b, --base <BASE>      Base for VdCorput/circle sequences (default: 2)
//!   -l, --logger           Enable logging to ldsgen.log
//!   -h, --help             Show help
//! ```

use lds_rs::logger::log_to_file;
use lds_rs::{Circle, Disk, Halton, Sphere, VdCorput};
use std::process::ExitCode;

/// Parsed command-line options.
struct Options {
    sequence: String,
    count: usize,
    base: u64,
    logger: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            sequence: "vdc".to_owned(),
            count: 10,
            base: 2,
            logger: false,
        }
    }
}

fn print_help() {
    println!(
        "\
LdsGen - Low Discrepancy Sequence Generator

Usage: ldsgen [OPTIONS]

Options:
  -s, --sequence <TYPE>  Sequence type: vdc, halton, circle, disk, sphere
                         [default: vdc]
  -n, --count <N>        Number of points to generate [default: 10]
  -b, --base <BASE>      Base for VdCorput/circle sequences [default: 2]
  -l, --logger           Enable logging to ldsgen.log
  -h, --help             Show this help"
    );
}

/// Consumes the value following an option.
fn take_value(args: &mut impl Iterator<Item = String>, option: &str) -> Result<String, String> {
    args.next()
        .ok_or_else(|| format!("missing value for {option}"))
}

/// Returns the inline value of `--option=value`, if present.
fn inline_value<'a>(arg: &'a str, option: &str) -> Option<&'a str> {
    arg.strip_prefix(option)
        .and_then(|rest| rest.strip_prefix('='))
}

fn parse_args(mut args: impl Iterator<Item = String>) -> Result<Option<Options>, String> {
    let mut options = Options::default();

    while let Some(arg) = args.next() {
        match arg.as_str() {
            "-h" | "--help" => return Ok(None),
            "-l" | "--logger" => options.logger = true,
            "-s" | "--sequence" => options.sequence = take_value(&mut args, &arg)?,
            "-n" | "--count" => {
                let value = take_value(&mut args, &arg)?;
                options.count = value
                    .parse()
                    .map_err(|_| format!("invalid count: {value}"))?;
            }
            "-b" | "--base" => {
                let value = take_value(&mut args, &arg)?;
                options.base = value
                    .parse()
                    .map_err(|_| format!("invalid base: {value}"))?;
            }
            other => {
                if let Some(value) = inline_value(other, "--sequence") {
                    options.sequence = value.to_owned();
                } else if let Some(value) = inline_value(other, "--count") {
                    options.count = value
                        .parse()
                        .map_err(|_| format!("invalid count: {value}"))?;
                } else if let Some(value) = inline_value(other, "--base") {
                    options.base = value
                        .parse()
                        .map_err(|_| format!("invalid base: {value}"))?;
                } else {
                    return Err(format!("unknown option: {arg}"));
                }
            }
        }
    }

    Ok(Some(options))
}

fn log(enabled: bool, message: &str) {
    if !enabled {
        return;
    }
    if let Err(error) = log_to_file(message) {
        eprintln!("warning: could not write ldsgen.log: {error}");
    }
}

fn run(options: &Options) -> Result<(), String> {
    log(options.logger, "LdsGen standalone started");
    log(
        options.logger,
        &format!("Generating {} points", options.count),
    );

    println!(
        "Generating {} points using {} sequence",
        options.count, options.sequence
    );

    match options.sequence.as_str() {
        "vdc" => {
            let mut generator = VdCorput::new(options.base);
            for i in 0..options.count {
                println!("  Point {i}: {}", generator.pop());
            }
        }
        "halton" => {
            let mut generator = Halton::new([2, 3]);
            for i in 0..options.count {
                let point = generator.pop();
                println!("  Point {i}: ({}, {})", point[0], point[1]);
            }
        }
        "circle" => {
            let mut generator = Circle::new(options.base);
            for i in 0..options.count {
                let point = generator.pop();
                println!("  Point {i}: ({}, {})", point[0], point[1]);
            }
        }
        "disk" => {
            let mut generator = Disk::new([2, 3]);
            for i in 0..options.count {
                let point = generator.pop();
                println!("  Point {i}: ({}, {})", point[0], point[1]);
            }
        }
        "sphere" => {
            let mut generator = Sphere::new([2, 3]);
            for i in 0..options.count {
                let point = generator.pop();
                println!("  Point {i}: ({}, {}, {})", point[0], point[1], point[2]);
            }
        }
        other => {
            return Err(format!(
                "unknown sequence type: {other}\navailable types: vdc, halton, circle, disk, sphere"
            ));
        }
    }

    log(options.logger, "Sequence generation completed");
    println!("Done!");
    Ok(())
}

fn main() -> ExitCode {
    match parse_args(std::env::args().skip(1)) {
        Ok(None) => {
            print_help();
            ExitCode::SUCCESS
        }
        Ok(Some(options)) => match run(&options) {
            Ok(()) => ExitCode::SUCCESS,
            Err(error) => {
                eprintln!("{error}");
                ExitCode::FAILURE
            }
        },
        Err(error) => {
            eprintln!("{error}");
            eprintln!("Try 'ldsgen --help' for more information.");
            ExitCode::FAILURE
        }
    }
}
