fn main() {
    let bytes = std::fs::read(std::env::args().nth(1).unwrap()).unwrap();
    let r = wasm_determinism::compute(bytes);
    let raw: Vec<u8> = r.iter().flat_map(|v| v.to_le_bytes()).collect();
    std::fs::write(std::env::args().nth(2).unwrap(), raw).unwrap();
    println!("native: {} values", r.len());
}
