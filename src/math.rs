//! Floating-point functions without the standard library.
//!
//! `core` has no `sqrt`, `exp`, `sin` … (they come from a maths library that
//! `std` links). For the build without the `std` feature – the DOS edition –
//! this module provides them in plain Rust, accurate to about one unit in the
//! last place for the arguments that occur here.
//!
//! The functions are attached to `f32` and `f64` through the trait
//! [`FloatExt`], which the modules import only when `std` is off. With `std`
//! the inherent methods of the standard library take precedence, so the
//! normal builds are unchanged and the call sites read the same either way.

use core::f64::consts::{FRAC_PI_2, LN_2};

/// Portable implementations (always compiled, so they can be tested against
/// the standard library).
pub mod soft {
    use super::*;

    // ln 2 and pi/2 split into a part with few mantissa bits and a
    // correction (Cody-Waite range reduction)
    const LN2_HI: f64 = 6.931_471_803_691_238e-1;
    const LN2_LO: f64 = 1.908_214_929_270_587_7e-10;
    const PIO2_HI: f64 = 1.570_796_326_734_125_6;
    const PIO2_LO: f64 = 6.077_100_506_506_192e-11;

    /// Round half away from zero to an integer value (|x| < 2^52).
    pub fn round(x: f64) -> f64 {
        let t = trunc(x.abs() + 0.5);
        if x < 0.0 {
            -t
        } else {
            t
        }
    }

    /// Integer part (|x| < 2^62; larger values are already integers).
    pub fn trunc(x: f64) -> f64 {
        if x.abs() >= 4.5e18 {
            x
        } else {
            x as i64 as f64
        }
    }

    /// Smallest integer value >= x.
    pub fn ceil(x: f64) -> f64 {
        let t = trunc(x);
        if t < x {
            t + 1.0
        } else {
            t
        }
    }

    /// Square root by Newton's method from an estimate built in the bits.
    pub fn sqrt(x: f64) -> f64 {
        if x <= 0.0 {
            return if x == 0.0 { 0.0 } else { f64::NAN };
        }
        if x.is_infinite() {
            return x;
        }
        // halve the exponent: a guess within a few percent
        let mut y = f64::from_bits((x.to_bits() >> 1) + 0x1FF8_0000_0000_0000);
        for _ in 0..5 {
            y = 0.5 * (y + x / y);
        }
        y
    }

    /// e^x: x = n ln 2 + r with |r| <= ln 2 / 2, e^r by its Taylor series,
    /// 2^n written into the exponent.
    pub fn exp(x: f64) -> f64 {
        if x > 709.0 {
            return f64::INFINITY;
        }
        if x < -708.0 {
            return 0.0;
        }
        let n = round(x / LN_2);
        let r = x - n * LN2_HI - n * LN2_LO;
        // sum r^k / k! for k = 0..=13, Horner form
        let mut p = 1.0;
        for k in (1..=13).rev() {
            p = 1.0 + r * p / k as f64;
        }
        p * f64::from_bits(((n as i64 + 1023) as u64) << 52)
    }

    /// Natural logarithm: x = m 2^e with m in [sqrt(1/2), sqrt(2)),
    /// ln m = 2 atanh((m - 1) / (m + 1)).
    pub fn ln(x: f64) -> f64 {
        if x <= 0.0 {
            return if x == 0.0 {
                f64::NEG_INFINITY
            } else {
                f64::NAN
            };
        }
        let bits = x.to_bits();
        let mut e = ((bits >> 52) & 0x7ff) as i64 - 1023;
        let mut m = f64::from_bits((bits & 0x000F_FFFF_FFFF_FFFF) | 0x3FF0_0000_0000_0000);
        if m > core::f64::consts::SQRT_2 {
            m *= 0.5;
            e += 1;
        }
        let s = (m - 1.0) / (m + 1.0);
        let s2 = s * s;
        let mut sum = 0.0;
        for k in (0..12).rev() {
            sum = 1.0 / (2 * k + 1) as f64 + s2 * sum;
        }
        2.0 * s * sum + e as f64 * LN_2
    }

    /// x^y for x > 0 as exp(y ln x).
    pub fn powf(x: f64, y: f64) -> f64 {
        if y == 0.0 {
            return 1.0;
        }
        exp(y * ln(x))
    }

    /// x^n by repeated squaring.
    pub fn powi(x: f64, n: i32) -> f64 {
        let mut base = if n < 0 { 1.0 / x } else { x };
        let mut e = n.unsigned_abs();
        let mut acc = 1.0;
        while e > 0 {
            if e & 1 == 1 {
                acc *= base;
            }
            base *= base;
            e >>= 1;
        }
        acc
    }

    /// Sine and cosine of the reduced argument |r| <= pi/4 (Taylor series).
    fn sin_cos_kernel(r: f64) -> (f64, f64) {
        let r2 = r * r;
        let (mut s, mut c) = (1.0, 1.0);
        for k in (1..=9).rev() {
            s = 1.0 - r2 * s / ((2 * k) * (2 * k + 1)) as f64;
            c = 1.0 - r2 * c / ((2 * k - 1) * (2 * k)) as f64;
        }
        (r * s, c)
    }

    /// Sine and cosine: x = n pi/2 + r, then the quadrant of n.
    pub fn sin_cos(x: f64) -> (f64, f64) {
        let n = round(x / FRAC_PI_2);
        let r = x - n * PIO2_HI - n * PIO2_LO;
        let (s, c) = sin_cos_kernel(r);
        match (n as i64).rem_euclid(4) {
            0 => (s, c),
            1 => (c, -s),
            2 => (-s, -c),
            _ => (-c, s),
        }
    }
}

/// The float functions that `core` lacks, implemented with [`soft`].
pub trait FloatExt: Sized {
    /// Square root.
    fn sqrt(self) -> Self;
    /// e^self.
    fn exp(self) -> Self;
    /// Sine (radians).
    fn sin(self) -> Self;
    /// Cosine (radians).
    fn cos(self) -> Self;
    /// Tangent (radians).
    fn tan(self) -> Self;
    /// Sine and cosine (radians).
    fn sin_cos(self) -> (Self, Self);
    /// self^y, for self > 0.
    ///
    /// # Arguments
    /// * `y` – exponent.
    fn powf(self, y: Self) -> Self;
    /// self^n.
    ///
    /// # Arguments
    /// * `n` – integer exponent.
    fn powi(self, n: i32) -> Self;
    /// Cube root, for self >= 0.
    fn cbrt(self) -> Self;
    /// Smallest integer value >= self.
    fn ceil(self) -> Self;
    /// Nearest integer value, halves away from zero.
    fn round(self) -> Self;
}

impl FloatExt for f64 {
    fn sqrt(self) -> f64 {
        soft::sqrt(self)
    }
    fn exp(self) -> f64 {
        soft::exp(self)
    }
    fn sin(self) -> f64 {
        soft::sin_cos(self).0
    }
    fn cos(self) -> f64 {
        soft::sin_cos(self).1
    }
    fn tan(self) -> f64 {
        let (s, c) = soft::sin_cos(self);
        s / c
    }
    fn sin_cos(self) -> (f64, f64) {
        soft::sin_cos(self)
    }
    fn powf(self, y: f64) -> f64 {
        soft::powf(self, y)
    }
    fn powi(self, n: i32) -> f64 {
        soft::powi(self, n)
    }
    fn cbrt(self) -> f64 {
        if self == 0.0 {
            0.0
        } else {
            soft::powf(self, 1.0 / 3.0)
        }
    }
    fn ceil(self) -> f64 {
        soft::ceil(self)
    }
    fn round(self) -> f64 {
        soft::round(self)
    }
}

// f32 through f64: accurate, and the x87 FPU of a Pentium computes in
// extended precision anyway
impl FloatExt for f32 {
    fn sqrt(self) -> f32 {
        soft::sqrt(self as f64) as f32
    }
    fn exp(self) -> f32 {
        soft::exp(self as f64) as f32
    }
    fn sin(self) -> f32 {
        soft::sin_cos(self as f64).0 as f32
    }
    fn cos(self) -> f32 {
        soft::sin_cos(self as f64).1 as f32
    }
    fn tan(self) -> f32 {
        let (s, c) = soft::sin_cos(self as f64);
        (s / c) as f32
    }
    fn sin_cos(self) -> (f32, f32) {
        let (s, c) = soft::sin_cos(self as f64);
        (s as f32, c as f32)
    }
    fn powf(self, y: f32) -> f32 {
        soft::powf(self as f64, y as f64) as f32
    }
    fn powi(self, n: i32) -> f32 {
        soft::powi(self as f64, n) as f32
    }
    fn cbrt(self) -> f32 {
        (self as f64).cbrt() as f32
    }
    fn ceil(self) -> f32 {
        soft::ceil(self as f64) as f32
    }
    fn round(self) -> f32 {
        soft::round(self as f64) as f32
    }
}

#[cfg(all(test, feature = "std"))]
mod tests {
    use super::soft;

    fn max_rel(f: impl Fn(f64) -> (f64, f64), xs: impl Iterator<Item = f64>) -> f64 {
        xs.map(|x| {
            let (a, b) = f(x);
            if b == 0.0 {
                a.abs()
            } else {
                ((a - b) / b).abs()
            }
        })
        .fold(0.0, f64::max)
    }

    fn range(lo: f64, hi: f64, n: usize) -> impl Iterator<Item = f64> {
        (0..=n).map(move |i| lo + (hi - lo) * i as f64 / n as f64)
    }

    #[test]
    fn soft_functions_match_std() {
        let e = max_rel(|x| (soft::exp(x), x.exp()), range(-700.0, 700.0, 20011));
        assert!(e < 1e-15, "exp {e:e}");
        let e = max_rel(|x| (soft::sqrt(x), x.sqrt()), range(1e-12, 1e6, 20011));
        assert!(e < 2.3e-16, "sqrt {e:e}");
        let e = max_rel(
            |x| (soft::ln(x), x.ln()),
            range(1e-8, 1e8, 20011).filter(|x| (x - 1.0).abs() > 1e-3),
        );
        assert!(e < 1e-15, "ln {e:e}");
        let e = max_rel(
            |x| (soft::powf(x, 0.75), x.powf(0.75)),
            range(1e-3, 1e4, 5001),
        );
        assert!(e < 1e-14, "powf {e:e}");
        let e = max_rel(|x| (soft::powi(x, -3), x.powi(-3)), range(0.1, 10.0, 501));
        assert!(e < 1e-15, "powi {e:e}");
        // sin and cos: absolute error (relative is meaningless at the zeros)
        for x in range(-100.0, 100.0, 40011) {
            let (s, c) = soft::sin_cos(x);
            assert!(
                (s - x.sin()).abs() < 2e-15 && (c - x.cos()).abs() < 2e-15,
                "x = {x}"
            );
        }
        assert_eq!(soft::ceil(1.2), 2.0);
        assert_eq!(soft::ceil(-1.2), -1.0);
        assert_eq!(soft::round(2.5), 3.0);
        assert_eq!(soft::round(-2.5), -3.0);
    }
}
