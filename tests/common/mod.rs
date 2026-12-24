//! Shared by the test programs.

/// The ephemeris file to test with: `AEPH_DE440` if set (NASA's `.bsp` or
/// any `.aeph` file), otherwise the 1600–2599 file in `data/`.
pub fn data_file() -> String {
    std::env::var("AEPH_DE440").unwrap_or_else(|_| {
        concat!(env!("CARGO_MANIFEST_DIR"), "/data/de440_1600-2599ce.aeph").into()
    })
}
