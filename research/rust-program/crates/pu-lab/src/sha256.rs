//! Minimal SHA-256 (FIPS 180-4), dependency-free.
//!
//! The round constants are not copied from a table. They are the first 32
//! bits of the fractional parts of the cube roots of the first 64 primes, and
//! the initial state uses the square roots of the first 8 primes. Both are
//! computed exactly with integer arithmetic (\S{}4.2.2 of FIPS 180-4), and
//! the implementation is checked against the standard test vectors.

/// Integer square root, robust against overflow (division-based comparison).
fn isqrt_u128(x: u128) -> u128 {
    let mut lo = 0u128;
    let mut hi = 1u128 << 64;
    while lo + 1 < hi {
        let mid = lo + (hi - lo) / 2;
        if mid == 0 || mid <= x / mid {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// Integer cube root. Arguments here are below 2^105, so `mid^2` fits u128.
fn icbrt_u128(x: u128) -> u128 {
    let mut lo = 0u128;
    let mut hi = 1u128 << 43;
    while lo + 1 < hi {
        let mid = lo + (hi - lo) / 2;
        if mid == 0 || mid <= x / (mid * mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// The first 64 primes by trial division.
fn primes64() -> [u32; 64] {
    let mut out = [0u32; 64];
    let mut found = 0usize;
    let mut candidate = 2u32;
    while found < 64 {
        let mut prime = true;
        let mut d = 2u32;
        while d * d <= candidate {
            if candidate % d == 0 {
                prime = false;
                break;
            }
            d += 1;
        }
        if prime {
            out[found] = candidate;
            found += 1;
        }
        candidate += 1;
    }
    out
}

/// `(H_0..H_7, K_0..K_63)` from the mathematical definition.
fn constants() -> ([u32; 8], [u32; 64]) {
    let primes = primes64();
    let mut h = [0u32; 8];
    for (slot, &p) in h.iter_mut().zip(primes.iter()) {
        let fraction_root = isqrt_u128((p as u128) << 64) as u64;
        let integer = isqrt_u128(p as u128) as u64;
        *slot = (fraction_root - (integer << 32)) as u32;
    }
    let mut k = [0u32; 64];
    for (slot, &p) in k.iter_mut().zip(primes.iter()) {
        let fraction_root = icbrt_u128((p as u128) << 96) as u64;
        let integer = icbrt_u128(p as u128) as u64;
        *slot = (fraction_root - (integer << 32)) as u32;
    }
    (h, k)
}

fn compress(state: &mut [u32; 8], block: &[u8; 64], k: &[u32; 64]) {
    let mut w = [0u32; 64];
    for i in 0..16 {
        w[i] = u32::from_be_bytes([
            block[4 * i],
            block[4 * i + 1],
            block[4 * i + 2],
            block[4 * i + 3],
        ]);
    }
    for i in 16..64 {
        let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
        let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16]
            .wrapping_add(s0)
            .wrapping_add(w[i - 7])
            .wrapping_add(s1);
    }

    let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = *state;
    for i in 0..64 {
        let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
        let ch = (e & f) ^ ((!e) & g);
        let t1 = h
            .wrapping_add(s1)
            .wrapping_add(ch)
            .wrapping_add(k[i])
            .wrapping_add(w[i]);
        let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
        let maj = (a & b) ^ (a & c) ^ (b & c);
        let t2 = s0.wrapping_add(maj);
        h = g;
        g = f;
        f = e;
        e = d.wrapping_add(t1);
        d = c;
        c = b;
        b = a;
        a = t1.wrapping_add(t2);
    }
    for (slot, value) in state.iter_mut().zip([a, b, c, d, e, f, g, h]) {
        *slot = slot.wrapping_add(value);
    }
}

/// SHA-256 of a byte string.
pub fn digest(bytes: &[u8]) -> [u8; 32] {
    let (mut state, k) = constants();
    let bit_len = (bytes.len() as u64).wrapping_mul(8);

    let mut offset = 0;
    while offset + 64 <= bytes.len() {
        let mut block = [0u8; 64];
        block.copy_from_slice(&bytes[offset..offset + 64]);
        compress(&mut state, &block, &k);
        offset += 64;
    }

    let rem = &bytes[offset..];
    let mut last = [0u8; 64];
    last[..rem.len()].copy_from_slice(rem);
    last[rem.len()] = 0x80;
    if rem.len() >= 56 {
        compress(&mut state, &last, &k);
        last = [0u8; 64];
    }
    last[56..].copy_from_slice(&bit_len.to_be_bytes());
    compress(&mut state, &last, &k);

    let mut out = [0u8; 32];
    for (i, value) in state.iter().enumerate() {
        out[4 * i..4 * i + 4].copy_from_slice(&value.to_be_bytes());
    }
    out
}

/// Lowercase hexadecimal rendering.
pub fn hex(bytes: &[u8]) -> String {
    use core::fmt::Write as _;
    let mut out = String::with_capacity(2 * bytes.len());
    for byte in bytes {
        write!(out, "{byte:02x}").expect("String write");
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn derived_constants_match_the_published_values() {
        // FIPS 180-4 examples: H_0 = 6a09e667, K_0 = 428a2f98.
        let (h, k) = constants();
        assert_eq!(h[0], 0x6a09_e667);
        assert_eq!(h[1], 0xbb67_ae85);
        assert_eq!(k[0], 0x428a_2f98);
        assert_eq!(k[1], 0x7137_4491);
        assert_eq!(k[63], 0xc671_78f2);
    }

    #[test]
    fn standard_vectors() {
        assert_eq!(
            hex(&digest(b"")),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            hex(&digest(b"abc")),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        assert_eq!(
            hex(&digest(
                b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"
            )),
            "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
        );
    }

    #[test]
    fn length_boundaries_and_sensitivity() {
        // The padding branch differs at 55/56/64 bytes; all must hash without
        // panic and change with one bit of input.
        for n in [0usize, 1, 55, 56, 63, 64, 65, 119, 120, 128] {
            let input = vec![b'a'; n];
            let a = digest(&input);
            let mut mutated = input.clone();
            mutated.push(b'b');
            assert_ne!(a, digest(&mutated), "n={n}");
        }
    }
}
