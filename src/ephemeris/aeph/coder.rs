//! Adaptive binary range coder and the integer code built on it.
//!
//! Range coding: G. N. N. Martin, "Range encoding: an algorithm for removing
//! redundancy from a digitised message", Video & Data Recording Conference,
//! Southampton (1979). This is our own implementation of the textbook
//! carry-propagating binary variant: 32-bit range, 15-bit adaptive
//! probabilities that settle as they are used, byte-wise output with a cache byte
//! for carry handling.
//!
//! Integer code: a signed value `v` is zigzag-mapped to `z` (0, −1, 1, −2, … →
//! 0, 1, 2, 3, …). Its bit length `b` (0 for z = 0, at most 64) is coded with
//! an adaptive 7-level binary tree (one probability per tree node, separate per
//! context); the `b − 1` bits below the leading one are sent as plain bits.
//!
//! The decoder never panics: reading past the end of the input yields zero
//! bytes, and callers validate what they decode.

/// Probabilities have 15 bits.
const PROB_BITS: u32 = 15;
/// Slowest adaptation: 1/64 of the way.
const SLOW: u8 = 6;
const TOP: u32 = 1 << 24;
/// Tree depth for bit lengths 0..=64 (needs 7 bits).
const TREE_BITS: usize = 7;

/// Adaptive model for one integer context: probabilities of the bit-length tree.
#[derive(Clone)]
pub struct IntModel {
    probs: [u16; 1 << TREE_BITS],
    /// How fast each still moves: 1/2, 1/4, … of the way, down to [`SLOW`].
    uses: [u8; 1 << TREE_BITS],
}

impl IntModel {
    /// 15-bit probabilities that move fast at
    /// first (1/2, 1/4, … of the way) and slow down to 1/64.
    pub fn new() -> Self {
        IntModel {
            probs: [1 << 14; 1 << TREE_BITS],
            uses: [1; 1 << TREE_BITS],
        }
    }

    /// As [`IntModel::new`], expecting numbers of about `len` bits.
    pub fn expecting(len: u32) -> Self {
        let mut m = IntModel::new();
        m.probs = expected_probs(len);
        m.uses = [3; 1 << TREE_BITS];
        m
    }
}

/// Starting probabilities (15 bits, of going left) of the bit-length tree
/// when lengths near `len` are likely: 1/4 as likely for each bit more or
/// less.
pub fn expected_probs(len: u32) -> [u16; 1 << TREE_BITS] {
    const NODES: usize = 1 << TREE_BITS;
    // The tree's nodes, then its leaves.
    let mut weight = [0u64; 2 * NODES];
    for (b, w) in (0u32..).zip(&mut weight[NODES..]) {
        *w = ((1u64 << 20) >> (2 * b.abs_diff(len)).min(20)).max(1);
    }
    let mut probs = [1u16 << 14; NODES];
    for i in (1..NODES).rev() {
        let (left, right) = (weight[2 * i], weight[2 * i + 1]);
        weight[i] = left + right;
        let p = (left << 15) / (left + right);
        probs[i] = p.clamp(1 << 8, (1 << 15) - (1 << 8)) as u16;
    }
    probs
}

/// The signed integer behind a zigzag code (0, 1, 2, 3, … → 0, −1, 1, −2, …).
#[inline]
pub fn unzigzag(z: u64) -> i64 {
    ((z >> 1) as i64) ^ -((z & 1) as i64)
}

/// Range decoder over a byte slice.
pub struct Decoder<'a> {
    code: u32,
    range: u32,
    data: &'a [u8],
    pos: usize,
}

impl<'a> Decoder<'a> {
    /// Starts decoding `data`.
    pub fn new(data: &'a [u8]) -> Self {
        let mut d = Decoder {
            code: 0,
            range: u32::MAX,
            data,
            pos: 0,
        };
        for _ in 0..5 {
            d.code = (d.code << 8) | u32::from(d.next_byte());
        }
        d
    }

    #[inline]
    fn next_byte(&mut self) -> u8 {
        let b = self.data.get(self.pos).copied().unwrap_or(0);
        self.pos += 1;
        b
    }

    /// True if the decoder has read past the end of its input (corrupt data).
    pub fn overrun(&self) -> bool {
        self.pos > self.data.len() + 5
    }

    fn bit(&mut self, model: &mut IntModel, node: usize) -> bool {
        let prob = &mut model.probs[node];
        let shift = u32::from(model.uses[node]);
        if model.uses[node] < SLOW {
            model.uses[node] += 1;
        }
        let bound = (self.range >> PROB_BITS) * u32::from(*prob);
        let bit = if self.code < bound {
            self.range = bound;
            *prob += ((1 << PROB_BITS) - *prob) >> shift;
            false
        } else {
            self.code -= bound;
            self.range -= bound;
            *prob -= *prob >> shift;
            true
        };
        while self.range < TOP {
            self.range <<= 8;
            self.code = (self.code << 8) | u32::from(self.next_byte());
        }
        bit
    }

    fn direct(&mut self, nbits: u32) -> u64 {
        let mut v = 0u64;
        for _ in 0..nbits {
            self.range >>= 1;
            let bit = self.code >= self.range;
            if bit {
                self.code -= self.range;
            }
            v = (v << 1) | u64::from(bit);
            while self.range < TOP {
                self.range <<= 8;
                self.code = (self.code << 8) | u32::from(self.next_byte());
            }
        }
        v
    }

    /// Decodes a signed integer with an adaptive model.
    pub fn int(&mut self, model: &mut IntModel) -> i64 {
        let mut node = 1usize;
        for _ in 0..TREE_BITS {
            let bit = self.bit(model, node);
            node = (node << 1) | usize::from(bit);
        }
        let b = (node - (1 << TREE_BITS)) as u32;
        let z = match b {
            0 => 0,
            1 => 1,
            // Corrupt input can produce b > 64; clamp instead of overflowing.
            _ => {
                let b = b.min(64);
                (1u64 << (b - 1)) | self.direct(b - 1)
            }
        };
        unzigzag(z)
    }
}

/// CRC-32 (IEEE 802.3, reflected polynomial 0xEDB88320), bitwise form.
///
/// Source: the CRC-32 definition in ISO/IEC 3309 / ITU-T V.42.
pub fn crc32(data: &[u8]) -> u32 {
    let mut crc = !0u32;
    for &byte in data {
        crc ^= u32::from(byte);
        for _ in 0..8 {
            let mask = (crc & 1).wrapping_neg();
            crc = (crc >> 1) ^ (0xEDB8_8320 & mask);
        }
    }
    !crc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zigzag_codes() {
        let want = [0, -1, 1, -2, 2, -3];
        assert!((0..).zip(want).all(|(z, v)| unzigzag(z) == v));
        assert_eq!(
            (unzigzag(u64::MAX), unzigzag(u64::MAX - 1)),
            (i64::MIN, i64::MAX)
        );
    }

    #[test]
    fn crc32_check_value() {
        // Standard check value for "123456789".
        assert_eq!(crc32(b"123456789"), 0xCBF4_3926);
    }

    #[test]
    fn garbage_input_never_panics() {
        let mut seed = 7u64;
        for len in 0..200 {
            let data: Vec<u8> = (0..len)
                .map(|_| {
                    seed ^= seed << 13;
                    seed ^= seed >> 7;
                    seed ^= seed << 17;
                    seed as u8
                })
                .collect();
            let mut d = Decoder::new(&data);
            let (mut a, mut b) = (IntModel::new(), IntModel::expecting(9));
            for _ in 0..50 {
                let _ = (d.int(&mut a), d.int(&mut b));
            }
        }
    }
}
