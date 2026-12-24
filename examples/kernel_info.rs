//! List the segments of SPK/.aeph files: `cargo run --example kernel_info -- a.bsp [b.bsp …]`
fn main() -> astroeph::Result<()> {
    let paths: Vec<String> = std::env::args().skip(1).collect();
    let eph = astroeph::Engine::load_files(&paths)?;
    for s in eph.segments() {
        println!(
            "target {:>6} center {:>6} frame {:>3} type {:>2} supported {} {:.0}..{:.0}",
            s.target,
            s.center,
            s.frame,
            s.data_type,
            s.supported,
            s.start_tdb_seconds,
            s.end_tdb_seconds
        );
    }
    Ok(())
}
