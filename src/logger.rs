//! Logging utilities.
//!
//! The C++ sibling project provides `ldsgen::log_with_spdlog`, which appends
//! messages to a `ldsgen.log` file. Rust applications usually prefer the
//! `log` or `tracing` facades, so this module offers three complementary
//! entry points:
//!
//! * `log_to_file` - dependency-free file logging (the direct equivalent of
//!   the C++ helper).
//! * `log_with_log` - forwards to the `log` facade (feature `env_logger`).
//! * `log_with_tracing` - forwards to `tracing` (feature `tracing`).
//!
//! # Examples
//!
//! ```no_run
//! use lds_rs::logger::log_to_file;
//!
//! // A best-effort log call; inspect the error when it matters.
//! let _ = log_to_file("lds-rs started");
//! ```

use std::fs::OpenOptions;
use std::io::{self, Write};
use std::path::Path;

/// Default log file name used by `log_to_file`.
pub const LOG_FILE: &str = "ldsgen.log";

/// Appends an info-level message to `ldsgen.log`.
///
/// This is the dependency-free analogue of the C++ `log_with_spdlog` helper.
/// Each call opens the file in append mode and flushes immediately, so the
/// message survives process termination.
///
/// # Errors
///
/// Returns any error produced while opening or writing the log file.
pub fn log_to_file(message: &str) -> io::Result<()> {
    log_to_path(LOG_FILE, message)
}

/// Appends an info-level message to an arbitrary path.
fn log_to_path<P: AsRef<Path>>(path: P, message: &str) -> io::Result<()> {
    let mut file = OpenOptions::new().create(true).append(true).open(path)?;
    writeln!(file, "[info] LdsGen message: {message}")
}

/// Logs a message through the `log` facade.
///
/// Enable the `env_logger` feature to use this helper with `env_logger`.
#[cfg(feature = "env_logger")]
#[inline]
pub fn log_with_log(message: &str) {
    log::info!("LdsGen message: {}", message);
}

/// Logs a message through `tracing`.
///
/// Enable the `tracing` feature to use this helper with a tracing subscriber.
#[cfg(feature = "tracing")]
#[inline]
pub fn log_with_tracing(message: &str) {
    tracing::info!("LdsGen message: {}", message);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_log_to_path_appends() {
        let path = std::env::temp_dir().join(format!(
            "lds-rs-logger-test-{}-{}.log",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));

        log_to_path(&path, "first").unwrap();
        log_to_path(&path, "second").unwrap();

        let contents = std::fs::read_to_string(&path).unwrap();
        assert!(contents.contains("first"));
        assert!(contents.contains("second"));
        assert_eq!(contents.lines().count(), 2);

        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn test_log_file_name() {
        assert_eq!(LOG_FILE, "ldsgen.log");
    }
}
