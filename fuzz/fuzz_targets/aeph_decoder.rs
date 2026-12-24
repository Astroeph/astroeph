//! Damaged `.aeph` files whose checksums are right, so that the damage
//! reaches the stream table and the page decoder: every call must return Ok
//! or Err, never panic or hang.
#![no_main]
use astroeph::{Body, Engine, Time};
use libfuzzer_sys::fuzz_target;

const HEADER: usize = 64;
const STREAM: usize = 64;
const RECORD: usize = 16;

/// CRC-32 (ISO 3309).
fn crc32(data: &[u8]) -> u32 {
    !data.iter().fold(!0u32, |crc, &byte| {
        (0..8).fold(crc ^ u32::from(byte), |c, _| {
            (c >> 1) ^ (0xEDB8_8320 & (c & 1).wrapping_neg())
        })
    })
}

fn u32_at(f: &[u8], at: usize) -> Option<usize> {
    let b = f.get(at..at.checked_add(4)?)?;
    Some(u32::from_le_bytes(b.try_into().ok()?) as usize)
}

/// Corrects the checksums of the pages and the table; `None` if the sizes
/// do not fit the file.
fn repair(f: &mut [u8]) -> Option<()> {
    let (mut at, mut pages) = (HEADER, 0usize);
    for _ in 0..u32_at(f, 12)?.min(256) {
        pages += u32_at(f, at + 20)?;
        at += STREAM + usize::from(*f.get(at + 11)?) * RECORD;
    }
    let end = at.checked_add(pages.checked_mul(RECORD)?)?;
    f.get(..end)?;
    for p in (at..end).step_by(RECORD) {
        let (start, len) = (u32_at(f, p)?, u32_at(f, p + 8)?);
        if let Some(page) = f.get(start..start.checked_add(len)?) {
            let crc = crc32(page).to_le_bytes();
            f[p + 12..p + 16].copy_from_slice(&crc);
        }
    }
    let table = [&f[..56], &f[HEADER..end]].concat();
    f[56..60].copy_from_slice(&crc32(&table).to_le_bytes());
    Some(())
}

fuzz_target!(|data: &[u8]| {
    let mut file = data.to_vec();
    if repair(&mut file).is_none() {
        return;
    }
    let Ok(eph) = Engine::load_bytes(file) else {
        return;
    };
    for b in Body::ALL {
        let Some(astroeph::TimeSpan { start: a, end: z }) = eph.coverage(b) else {
            continue;
        };
        for f in [0.0, 0.5, 1.0] {
            let s = a.tdb_seconds() + f * (z.tdb_seconds() - a.tdb_seconds());
            if let Ok(t) = Time::from_tdb_seconds(s) {
                let _ = eph.state(b, Body::SolarSystemBarycenter, t);
            }
        }
    }
});
