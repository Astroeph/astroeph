//! Data files of the large validation runs, relative to the repository root.

/// NASA's DE441, from <https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/>.
pub const NASA_FILES: [&str; 2] = [
    "../raw-data/de441_part-1.bsp",
    "../raw-data/de441_part-2.bsp",
];

/// Our DE441 set, in name order, from the folder `AEPH_DE441_DIR` (if not
/// given: `../astroeph-data`).
pub fn aeph_files() -> Vec<String> {
    let dir = std::env::var("AEPH_DE441_DIR").unwrap_or_else(|_| "../astroeph-data".into());
    let mut files: Vec<String> = std::fs::read_dir(&dir)
        .expect("run from the repository root")
        .map(|e| e.unwrap().path().display().to_string())
        .filter(|p| p.ends_with(".aeph") && p.contains("de441_"))
        .collect();
    files.sort();
    assert!(!files.is_empty(), "no de441_*.aeph files in {dir}");
    files
}
