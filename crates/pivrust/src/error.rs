//! What can go wrong.

/// The error type of this crate.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// Images, masks or fields whose sizes do not fit together, or are empty.
    #[error("{0}")]
    Size(String),
    /// A setting outside its allowed range.
    #[error("invalid setting `{name}`: {reason}")]
    Setting {
        /// Name of the setting as it appears in a configuration file.
        name: &'static str,
        /// What is wrong and what would be accepted.
        reason: String,
    },
    /// A calculation that has no result for this input.
    #[error("{0}")]
    Computation(String),
    /// A file that could not be read or written.
    #[error("{path}: {source}")]
    Io {
        /// The file.
        path: String,
        /// The error of the operating system.
        source: std::io::Error,
    },
    /// A file whose content was not understood.
    #[error("{path}: {reason}")]
    Format {
        /// The file.
        path: String,
        /// What was expected.
        reason: String,
    },
    /// The caller asked the run to stop.
    #[error("cancelled")]
    Cancelled,
}

/// The result type of this crate.
pub type Result<T> = std::result::Result<T, Error>;

impl Error {
    pub(crate) fn setting(name: &'static str, reason: impl Into<String>) -> Self {
        Self::Setting { name, reason: reason.into() }
    }
}
