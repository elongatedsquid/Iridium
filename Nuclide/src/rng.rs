/*
   PRNG for decay chain
*/

/// Deterministic, seedable PRNG (SplitMix64; Steele, Lea, & Flood, OOPSLA 2014)
/// for reproducible Monte Carlo decay simulations.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct DecayRng {
    state: u64,
}

impl DecayRng {
    /// Construct a new `DecayRng` from an arbitrary 64-bit seed.
    pub const fn from_seed(seed: u64) -> Self {
        Self { state: seed }
    }

    /// Generate the next uniformly distributed `u64`.
    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Generate a uniformly distributed `f64` in `[0.0, 1.0)` with 53 bits of precision.
    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

// Possible improvements
// The higher bits of x are going to be identical in most cases so some copying/XOR-ing of
// lower bits into higher positions could improve entropy
#[inline(always)]
fn default_xor() -> u64 {
    let mut x = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos() as u64;

    x ^= x.wrapping_shr(12);
    x ^= x.wrapping_shl(25);
    x ^= x.wrapping_shr(27);
    x.wrapping_mul(0x2545F4914F6CDD1D)
}

pub(crate) fn rand() -> u64 {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    if is_x86_feature_detected!("rdrand") {
        // USE RDRAND if possible
        let mut x: u64 = 0;
        unsafe { core::arch::x86_64::_rdrand64_step(&mut x) };
        return x;
    }

    // Fallback to xor shift when RDRAND is unavailable or on other architectures
    default_xor()
}
