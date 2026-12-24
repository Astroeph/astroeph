use core::fmt;

/// Every way a call into this crate can fail.
///
/// Public functions never panic; they return one of these instead.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// An argument was NaN or infinite.
    NotFinite,
    /// A calendar date or time of day does not exist (e.g. 30 February, minute 61).
    InvalidDate,
    /// UTC is only defined from 1961-01-01. Use UT1, TT or TDB for earlier dates.
    UtcOutOfRange,
    /// The kernel file is not a valid SPK file, or is damaged.
    InvalidKernel(&'static str),
    /// The only data for this body at this time are in an SPK segment of a
    /// type this crate does not read.
    UnsupportedSegmentType(i32),
    /// No loaded kernel covers this body at this time.
    NoCoverage {
        /// NAIF ID of the body that could not be found.
        naif_id: i32,
        /// The requested time, TDB seconds past J2000.
        tdb_seconds: f64,
    },
    /// Light-time iteration did not converge (only possible with corrupt data).
    NoConvergence,
    /// Reading the kernel failed.
    Io(String),
    /// An argument is outside its valid range (the text says which).
    OutOfRange(&'static str),
    /// No body, house system or ayanamsha has this name.
    UnknownName(String),
}

impl Error {
    /// A number for this kind of error that never changes between versions,
    /// for other languages and for logs.
    pub fn code(&self) -> i32 {
        match self {
            Error::NotFinite => 1,
            Error::InvalidDate => 2,
            Error::UtcOutOfRange => 3,
            Error::InvalidKernel(_) => 4,
            Error::UnsupportedSegmentType(_) => 5,
            Error::NoCoverage { .. } => 6,
            Error::NoConvergence => 7,
            Error::Io(_) => 8,
            Error::OutOfRange(_) => 9,
            Error::UnknownName(_) => 10,
        }
    }
}

/// `name` without case, spaces and punctuation, to compare names.
pub(crate) fn plain_name(name: &str) -> String {
    name.chars()
        .filter(|c| c.is_alphanumeric())
        .flat_map(char::to_lowercase)
        .collect()
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::NotFinite => write!(f, "argument is NaN or infinite"),
            Error::InvalidDate => write!(f, "invalid calendar date or time of day"),
            Error::OutOfRange(what) => write!(f, "argument out of range: {what}"),
            Error::UtcOutOfRange => {
                write!(
                    f,
                    "UTC is not defined before 1961-01-01; use UT1, TT or TDB"
                )
            }
            Error::InvalidKernel(why) => write!(f, "invalid SPK kernel: {why}"),
            Error::UnsupportedSegmentType(t) => write!(f, "unsupported SPK segment type {t}"),
            Error::NoCoverage {
                naif_id,
                tdb_seconds,
            } => {
                let name = match crate::Body::Naif(*naif_id).name() {
                    "unknown" => "",
                    name => name,
                };
                write!(
                    f,
                    "no loaded data file covers {name}{}NAIF body {naif_id} at TDB {tdb_seconds} s past J2000",
                    if name.is_empty() { "" } else { ", " }
                )
            }
            Error::NoConvergence => write!(f, "light-time iteration did not converge"),
            Error::Io(msg) => write!(f, "I/O error: {msg}"),
            Error::UnknownName(name) => write!(f, "unknown name: {name}"),
        }
    }
}

impl std::error::Error for Error {}
