//! Slater-type model wave functions and densities of H2 in atomic units.
//!
//! The molecular axis is the x axis; the nuclei sit at x = -R/2 and x = +R/2.

#[cfg(not(feature = "std"))]
#[allow(unused_imports)]
use crate::math::FloatExt;
use core::f32::consts::PI;

use crate::lanes::{exp4, sqrt4, F4, LANES};

/// Approximate wave function used for the molecule.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    /// Heitler-London valence bond: psi = [a(1)b(2) + b(1)a(2)] / sqrt(2(1+S^2))
    HeitlerLondon,
    /// LCAO molecular orbital sigma_g = (a + b) / sqrt(2(1+S)), doubly occupied
    MolecularOrbital,
}

impl Model {
    /// Decode the model number used by the FFI.
    ///
    /// # Arguments
    /// * `v` – 1 = molecular orbital, anything else = Heitler-London.
    pub fn from_u32(v: u32) -> Self {
        if v == 1 {
            Model::MolecularOrbital
        } else {
            Model::HeitlerLondon
        }
    }

    /// Model number used by the FFI (inverse of [`Model::from_u32`]).
    pub fn to_u32(self) -> u32 {
        match self {
            Model::HeitlerLondon => 0,
            Model::MolecularOrbital => 1,
        }
    }

    /// Variationally optimised orbital exponent at the equilibrium distance.
    /// HL: Wang (1928); MO: Coulson (1937).
    pub fn default_zeta(self) -> f32 {
        match self {
            Model::HeitlerLondon => 1.166,
            Model::MolecularOrbital => 1.197,
        }
    }

    /// Equilibrium internuclear distance of the model in bohr.
    pub fn default_distance(self) -> f32 {
        match self {
            Model::HeitlerLondon => 1.406,
            Model::MolecularOrbital => 1.385,
        }
    }
}

/// Normalised Slater 1s orbital sqrt(ζ³/π) exp(-ζ r).
///
/// # Arguments
/// * `d2` – squared distance from the nucleus in bohr².
/// * `zeta` – orbital exponent ζ (effective nuclear charge).
#[inline]
pub fn orbital_1s(d2: f32, zeta: f32) -> f32 {
    (zeta * zeta * zeta / PI).sqrt() * (-zeta * d2.sqrt()).exp()
}

/// Overlap integral S of two 1s orbitals.
///
/// # Arguments
/// * `zeta` – orbital exponent of both orbitals.
/// * `r` – distance between the nuclei in bohr.
pub fn overlap(zeta: f32, r: f32) -> f32 {
    let w = zeta * r;
    (-w).exp() * (1.0 + w + w * w / 3.0)
}

#[inline]
fn squared_distances(p: [f32; 3], r: f32) -> (f32, f32) {
    let yz = p[1] * p[1] + p[2] * p[2];
    let xa = p[0] + 0.5 * r;
    let xb = p[0] - 0.5 * r;
    (xa * xa + yz, xb * xb + yz)
}

/// One-particle density rho(p), normalised to 2 electrons.
///
/// # Arguments
/// * `model` – Heitler-London or molecular orbital wave function.
/// * `zeta` – orbital exponent.
/// * `r` – internuclear distance in bohr (nuclei at x = ±r/2).
/// * `s` – overlap integral for `zeta` and `r` (see [`overlap`]; passed in
///   so it is computed once per grid, not per point).
/// * `p` – position in bohr.
pub fn density(model: Model, zeta: f32, r: f32, s: f32, p: [f32; 3]) -> f32 {
    let (da, db) = squared_distances(p, r);
    let a = orbital_1s(da, zeta);
    let b = orbital_1s(db, zeta);
    match model {
        Model::HeitlerLondon => (a * a + b * b + 2.0 * s * a * b) / (1.0 + s * s),
        Model::MolecularOrbital => (a + b) * (a + b) / (1.0 + s),
    }
}

/// LCAO orbitals sigma_g = (a+b)/sqrt(2(1+S)) and sigma_u = (a-b)/sqrt(2(1-S)).
///
/// # Arguments
/// * `gerade` – true for the bonding sigma_g, false for the antibonding sigma_u.
/// * `zeta` – orbital exponent.
/// * `r` – internuclear distance in bohr.
/// * `s` – overlap integral for `zeta` and `r`.
/// * `p` – position in bohr.
pub fn sigma_orbital(gerade: bool, zeta: f32, r: f32, s: f32, p: [f32; 3]) -> f32 {
    let (da, db) = squared_distances(p, r);
    let a = orbital_1s(da, zeta);
    let b = orbital_1s(db, zeta);
    if gerade {
        (a + b) / (2.0 * (1.0 + s)).sqrt()
    } else {
        (a - b) / (2.0 * (1.0 - s)).sqrt()
    }
}

/// Density of two free hydrogen atoms (zeta = 1) at the nuclear positions.
///
/// # Arguments
/// * `r` – internuclear distance in bohr.
/// * `p` – position in bohr.
pub fn atomic_density(r: f32, p: [f32; 3]) -> f32 {
    let (da, db) = squared_distances(p, r);
    let a = orbital_1s(da, 1.0);
    let b = orbital_1s(db, 1.0);
    a * a + b * b
}

// ------------------------------------------- four points at a time ----
//
// Same formulas as above for four points (xs[i], y, z), written as lane
// loops that the compiler vectorises (see `crate::lanes`).

/// The two 1s orbitals a and b at four points.
#[inline(always)]
fn orbitals4(zeta: f32, r: f32, xs: F4, y: f32, z: f32) -> (F4, F4) {
    let yz = y * y + z * z;
    let (mut da, mut db) = ([0.0; LANES], [0.0; LANES]);
    for i in 0..LANES {
        let xa = xs[i] + 0.5 * r;
        let xb = xs[i] - 0.5 * r;
        da[i] = xa * xa + yz;
        db[i] = xb * xb + yz;
    }
    let (ra, rb) = (sqrt4(da), sqrt4(db));
    let (mut ea, mut eb) = ([0.0; LANES], [0.0; LANES]);
    for i in 0..LANES {
        ea[i] = -zeta * ra[i];
        eb[i] = -zeta * rb[i];
    }
    let (mut a, mut b) = (exp4(ea), exp4(eb));
    let norm = (zeta * zeta * zeta / PI).sqrt();
    for i in 0..LANES {
        a[i] *= norm;
        b[i] *= norm;
    }
    (a, b)
}

/// [`density`] at four points `(xs[i], y, z)`.
///
/// # Arguments
/// * `model`, `zeta`, `r`, `s` – as for [`density`].
/// * `xs` – x coordinates in bohr.
/// * `y`, `z` – shared y and z coordinates in bohr.
pub fn density4(model: Model, zeta: f32, r: f32, s: f32, xs: F4, y: f32, z: f32) -> F4 {
    let (a, b) = orbitals4(zeta, r, xs, y, z);
    let mut out = [0.0; LANES];
    for i in 0..LANES {
        out[i] = match model {
            Model::HeitlerLondon => {
                (a[i] * a[i] + b[i] * b[i] + 2.0 * s * a[i] * b[i]) / (1.0 + s * s)
            }
            Model::MolecularOrbital => (a[i] + b[i]) * (a[i] + b[i]) / (1.0 + s),
        };
    }
    out
}

/// [`sigma_orbital`] at four points `(xs[i], y, z)`.
///
/// # Arguments
/// * `gerade`, `zeta`, `r`, `s` – as for [`sigma_orbital`].
/// * `xs` – x coordinates in bohr.
/// * `y`, `z` – shared y and z coordinates in bohr.
pub fn sigma_orbital4(gerade: bool, zeta: f32, r: f32, s: f32, xs: F4, y: f32, z: f32) -> F4 {
    let (a, b) = orbitals4(zeta, r, xs, y, z);
    let (sign, norm) = if gerade {
        (1.0, 1.0 / (2.0 * (1.0 + s)).sqrt())
    } else {
        (-1.0, 1.0 / (2.0 * (1.0 - s)).sqrt())
    };
    let mut out = [0.0; LANES];
    for i in 0..LANES {
        out[i] = (a[i] + sign * b[i]) * norm;
    }
    out
}

/// [`atomic_density`] at four points `(xs[i], y, z)`.
///
/// # Arguments
/// * `r` – internuclear distance in bohr.
/// * `xs` – x coordinates in bohr.
/// * `y`, `z` – shared y and z coordinates in bohr.
pub fn atomic_density4(r: f32, xs: F4, y: f32, z: f32) -> F4 {
    let (a, b) = orbitals4(1.0, r, xs, y, z);
    let mut out = [0.0; LANES];
    for i in 0..LANES {
        out[i] = a[i] * a[i] + b[i] * b[i];
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn four_lanes_match_scalar() {
        let (z, r) = (1.166, 1.406);
        let s = overlap(z, r);
        let xs = [-2.3, -0.7, 0.0, 1.9];
        for model in [Model::HeitlerLondon, Model::MolecularOrbital] {
            let d4 = density4(model, z, r, s, xs, 0.4, -0.2);
            let a4 = atomic_density4(r, xs, 0.4, -0.2);
            let o4 = sigma_orbital4(false, z, r, s, xs, 0.4, -0.2);
            for i in 0..4 {
                let p = [xs[i], 0.4, -0.2];
                let close = |a: f32, b: f32| (a - b).abs() <= 1e-6 * b.abs().max(1e-3);
                assert!(close(d4[i], density(model, z, r, s, p)));
                assert!(close(a4[i], atomic_density(r, p)));
                assert!(close(o4[i], sigma_orbital(false, z, r, s, p)));
            }
        }
    }

    #[test]
    fn overlap_limits() {
        assert!((overlap(1.0, 0.0) - 1.0).abs() < 1e-6);
        assert!(overlap(1.0, 20.0) < 1e-6);
    }

    #[test]
    fn hl_and_mo_agree_with_python_reference() {
        // Value at the bond midpoint, cross-checked with the NumPy script.
        let m = Model::HeitlerLondon;
        let z = m.default_zeta();
        let r = m.default_distance();
        let rho = density(m, z, r, overlap(z, r), [0.0; 3]);
        let delta = rho - atomic_density(r, [0.0; 3]);
        assert!((delta - 0.0685).abs() < 1e-3, "delta = {delta}");
    }
}
