//! Four-lane `f32` helpers for SIMD without SIMD code.
//!
//! The functions work on `[f32; 4]` with simple, branch-free loops over the
//! lanes. LLVM turns these into vector instructions where the target has
//! them (WebAssembly `simd128` when built with `-C target-feature=+simd128`,
//! SSE on x86-64) and into plain scalar code elsewhere (a build without
//! `simd128`, or a Pentium under DOS). Floating-point results are the same
//! either way: Rust does not reorder or fuse floating-point operations, so a
//! vectorised lane computes exactly what the scalar loop would.
//!
//! [`exp_approx`] replaces `f32::exp` in the hot loops: there is no vector
//! instruction for `exp`, and the library function is a call per value that
//! blocks vectorisation (and needs a maths library that DOS does not have).

#[cfg(not(feature = "std"))]
#[allow(unused_imports)]
use crate::math::FloatExt;
/// Number of lanes processed together.
pub const LANES: usize = 4;

/// Four `f32` values processed together.
pub type F4 = [f32; LANES];

/// All lanes set to `v`.
///
/// # Arguments
/// * `v` – value for every lane.
#[inline(always)]
pub fn splat(v: f32) -> F4 {
    [v; LANES]
}

const LOG2E: f32 = core::f32::consts::LOG2_E;
// ln 2 split into a part with few mantissa bits and a correction, so that
// n * LN2_HI is exact for the n that occur (Cody-Waite range reduction)
const LN2_HI: f32 = 0.693_145_75;
const LN2_LO: f32 = 1.428_606_8e-6;
// 1.5 * 2^23: adding and subtracting it rounds to the nearest integer
const ROUND: f32 = 12_582_912.0;

/// exp(x) without branches or library calls, relative error below 3e-7
/// (about two units in the last place of `f32`).
///
/// x is reduced to r = x - n ln 2 with integer n and |r| <= ln 2 / 2, e^r is
/// a degree-6 polynomial, and 2^n is put directly into the exponent bits.
/// Arguments are clamped to [-87, 88], the range of normal `f32` results.
///
/// # Arguments
/// * `x` – exponent; the program only uses x <= 0.
#[inline(always)]
pub fn exp_approx(x: f32) -> f32 {
    // min/max instead of clamp: clamp has to handle NaN and keeps the loop
    // scalar; min/max become vector instructions (minps/maxps, f32x4.min/max)
    #[allow(clippy::manual_clamp)]
    let x = x.max(-87.0).min(88.0);
    // t holds round(x / ln 2) in its low mantissa bits: bits(t) = bits(ROUND) + n
    let t = x * LOG2E + ROUND;
    let n = t - ROUND;
    let r = x - n * LN2_HI - n * LN2_LO;
    let p = 1.0
        + r * (1.0
            + r * (0.5
                + r * (1.0 / 6.0 + r * (1.0 / 24.0 + r * (1.0 / 120.0 + r * (1.0 / 720.0))))));
    // 2^n built in the exponent field, without a float-to-int conversion
    let n_bits = t.to_bits().wrapping_sub(ROUND.to_bits());
    let scale = f32::from_bits(n_bits.wrapping_add(127) << 23);
    p * scale
}

/// [`exp_approx`] on four lanes.
///
/// # Arguments
/// * `x` – exponents.
#[inline(always)]
pub fn exp4(x: F4) -> F4 {
    let mut out = [0.0; LANES];
    for i in 0..LANES {
        out[i] = exp_approx(x[i]);
    }
    out
}

/// Gaussian exp(-a · r²) on four lanes, exactly 0 where a · r² >= 40
/// (below 5e-18, negligible next to the other terms).
///
/// # Arguments
/// * `a` – exponent of the Gaussian in bohr⁻².
/// * `r2` – squared distances in bohr².
#[inline(always)]
pub fn gauss4(a: f32, r2: F4) -> F4 {
    let mut out = [0.0; LANES];
    for i in 0..LANES {
        let x = a * r2[i];
        let keep = if x < 40.0 { 1.0 } else { 0.0 };
        out[i] = exp_approx(-x) * keep;
    }
    out
}

/// Square roots on four lanes.
///
/// # Arguments
/// * `x` – non-negative values.
#[inline(always)]
pub fn sqrt4(x: F4) -> F4 {
    let mut out = [0.0; LANES];
    for i in 0..LANES {
        out[i] = x[i].sqrt();
    }
    out
}

/// Turn a scalar field into a four-lane field (each lane evaluated on its
/// own). For fields without a vectorised version, mainly in tests.
///
/// # Arguments
/// * `f` – scalar field, position in bohr.
pub fn per_lane(f: impl Fn([f32; 3]) -> f32) -> impl Fn(F4, f32, f32) -> F4 {
    move |xs, y, z| {
        let mut out = [0.0; LANES];
        for i in 0..LANES {
            out[i] = f([xs[i], y, z]);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exp_approx_accuracy() {
        let mut worst = 0.0f64;
        let mut x = -87.0f32;
        while x <= 10.0 {
            let exact = (x as f64).exp();
            let rel = ((exp_approx(x) as f64 - exact) / exact).abs();
            worst = worst.max(rel);
            x += 0.001_37;
        }
        assert!(worst < 3e-7, "worst relative error {worst:e}");
        assert_eq!(exp_approx(0.0), 1.0);
    }

    #[test]
    fn gauss_cutoff_and_lanes() {
        let g = gauss4(2.0, [0.0, 1.0, 19.9, 20.1]);
        assert_eq!(g[0], 1.0);
        assert!((g[1] - (-2.0f32).exp()).abs() < 1e-7);
        assert!(g[2] > 0.0 && g[3] == 0.0);
        assert_eq!(exp4([-1.0; 4]), [exp_approx(-1.0); 4]);
    }
}
