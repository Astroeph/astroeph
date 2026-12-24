# Fuzzing

Coverage-guided fuzzing with [cargo-fuzz](https://github.com/rust-fuzz/cargo-fuzz)
(needs the nightly toolchain: `rustup toolchain install nightly`,
`cargo install cargo-fuzz`).

| Target | What it throws at the library |
|---|---|
| `kernel_bytes` | Arbitrary bytes as a data file (`.bsp` or `.aeph`), then position queries on whatever opens |
| `numeric_api` | Arbitrary numbers and strings into houses, ayanamshas, star lookup, magnitudes, the visibility model, time conversion and formatting |
| `aeph_decoder` | Damaged `.aeph` files with corrected checksums, so the damage reaches the decoder |
| `engine_api` | Arbitrary bodies, times, places and options into positions, houses and event searches on the built-in data; also checks that no result is NaN |

Every call must return `Ok` or `Err`; any panic is a bug.

```sh
cd fuzz
cargo +nightly fuzz run kernel_bytes corpus/kernel_bytes seeds/kernel_bytes ../tests/data -- -max_total_time=900
cargo +nightly fuzz run numeric_api  corpus/numeric_api  seeds/numeric_api  -- -max_total_time=900
cargo +nightly fuzz run aeph_decoder corpus/aeph_decoder seeds/aeph_decoder -- -max_total_time=900 -timeout=20
cargo +nightly fuzz run engine_api corpus/engine_api seeds/engine_api -- -max_total_time=900 -timeout=20
```

`seeds/` holds small starting inputs (a one-year `.aeph` file, star names,
a set of ordinary numbers). The fuzzer's growing corpus (`corpus/`), crash
files (`artifacts/`) and build (`target/`) are not kept in git. A crash
input goes into a regular test in `tests/robustness.rs` once fixed.

Result on 2026-12-16, at least 15 minutes per target: no crash or hang in
54,210 (`kernel_bytes`), 38,981 (`numeric_api`), 347,828 (`aeph_decoder`) and
25,616 (`engine_api`) inputs, after fixing two bugs the decoder target found.
After the data format changed the same day, 8 minutes each: no crash or hang
in 96,887 (`kernel_bytes`) and 11,346 (`aeph_decoder`) inputs.
CI fuzzes each target for two minutes.
