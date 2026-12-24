//! Cross-platform determinism check for `.aeph` decoding: the same file must
//! decode to bit-identical f64 values natively and in WebAssembly (and on
//! every CPU), because unpacking a page involves floating-point calculation.
//!
//! ```sh
//! cd tools/wasm_determinism
//! cargo build --release --target wasm32-unknown-unknown
//! cargo run --release --example native -- FILE.aeph native.bin
//! node run.mjs target/wasm32-unknown-unknown/release/wasm_determinism.wasm FILE.aeph wasm.bin
//! cmp native.bin wasm.bin
//! ```
//!
//! The file must cover 1855–2144 (e.g. built from `de440s.bsp`, as in CI).
//!
//! `expected.sha256` holds the SHA-256 of the output for the two built-in
//! files (`data/*.aeph`), measured on x86-64 and wasm32 (identical); CI
//! checks every runner, x86-64 and aarch64, against it.

use astroeph::{Body, Engine, Time};

const BODIES: [Body; 10] = [
    Body::Sun,
    Body::Moon,
    Body::Mercury,
    Body::Venus,
    Body::Mars,
    Body::Jupiter,
    Body::Saturn,
    Body::Uranus,
    Body::Neptune,
    Body::Pluto,
];

/// Geocentric positions and velocities at 200 spread-out times (cold pages).
pub fn compute(bytes: Vec<u8>) -> Vec<f64> {
    let eph = Engine::load_bytes(bytes).expect("parse");
    let mut out = Vec::new();
    for i in 0..200 {
        let et = (-145.0 + 1.45 * i as f64) * 365.25 * 86_400.0 + i as f64 * 7_919.0;
        let t = Time::from_tdb_seconds(et).unwrap();
        for b in BODIES {
            let s = eph.state(b, Body::Earth, t).expect("state");
            out.extend_from_slice(&s.position);
            out.extend_from_slice(&s.velocity);
        }
    }
    out
}

#[unsafe(no_mangle)]
pub extern "C" fn alloc(n: usize) -> *mut u8 {
    let mut v = Vec::<u8>::with_capacity(n);
    let p = v.as_mut_ptr();
    core::mem::forget(v);
    p
}

/// Decodes the file at (ptr, len); returns a pointer to [count, values...] as f64.
#[unsafe(no_mangle)]
pub extern "C" fn run(ptr: *mut u8, len: usize) -> *const f64 {
    let bytes = unsafe { Vec::from_raw_parts(ptr, len, len) };
    let mut r = compute(bytes);
    r.insert(0, (r.len()) as f64);
    let p = r.as_ptr();
    core::mem::forget(r);
    p
}
