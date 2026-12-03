//! Contracted Cartesian Gaussian basis functions and molecular integrals
//! (overlap, kinetic, nuclear attraction, electron repulsion) using the
//! McMurchie-Davidson scheme. Sufficient for s and p functions; all in f64.

#[cfg(not(feature = "std"))]
#[allow(unused_imports)]
use crate::math::FloatExt;
use alloc::vec::Vec;
use core::f64::consts::PI;

/// Point or vector in 3D, in bohr.
pub type P3 = [f64; 3];

/// Contracted Cartesian Gaussian x^lx y^ly z^lz sum_k c_k exp(-a_k r²).
#[derive(Clone, Debug)]
pub struct Basis {
    /// Centre in bohr
    pub center: P3,
    /// Cartesian powers (lx, ly, lz)
    pub l: [i32; 3],
    /// Primitive exponents a_k in bohr⁻²
    pub exps: Vec<f64>,
    /// Contraction coefficients including primitive normalisation
    pub coefs: Vec<f64>,
}

impl Basis {
    /// Build from coefficients that refer to normalised primitives, then
    /// renormalise the contraction.
    ///
    /// # Arguments
    /// * `center` – position in bohr.
    /// * `l` – Cartesian powers (lx, ly, lz); s = (0,0,0), p_x = (1,0,0) …
    /// * `exps` – primitive exponents in bohr⁻².
    /// * `coefs` – contraction coefficients for normalised primitives (as
    ///   tabulated for basis sets such as STO-3G), same length as `exps`.
    pub fn new(center: P3, l: [i32; 3], exps: &[f64], coefs: &[f64]) -> Self {
        let lsum = l[0] + l[1] + l[2];
        let coefs = exps
            .iter()
            .zip(coefs)
            .map(|(&a, &c)| c * (2.0 * a / PI).powf(0.75) * (4.0 * a).powf(lsum as f64 / 2.0))
            .collect();
        let mut b = Basis {
            center,
            l,
            exps: exps.to_vec(),
            coefs,
        };
        let n = overlap(&b, &b);
        for c in &mut b.coefs {
            *c /= n.sqrt();
        }
        b
    }

    /// Value of the function (f32 for grid evaluation speed).
    ///
    /// # Arguments
    /// * `p` – position in bohr.
    #[inline]
    pub fn eval(&self, p: [f32; 3]) -> f32 {
        let dx = p[0] - self.center[0] as f32;
        let dy = p[1] - self.center[1] as f32;
        let dz = p[2] - self.center[2] as f32;
        let r2 = dx * dx + dy * dy + dz * dz;
        let mut radial = 0.0f32;
        for (&a, &c) in self.exps.iter().zip(&self.coefs) {
            let x = a as f32 * r2;
            if x < 40.0 {
                radial += c as f32 * (-x).exp();
            }
        }
        let ang = match self.l {
            [1, 0, 0] => dx,
            [0, 1, 0] => dy,
            [0, 0, 1] => dz,
            _ => 1.0,
        };
        ang * radial
    }
}

/// Hermite expansion coefficient E_t^{ij} (one Cartesian direction).
fn hermite_e(i: i32, j: i32, t: i32, qx: f64, a: f64, b: f64) -> f64 {
    let p = a + b;
    let q = a * b / p;
    if t < 0 || t > i + j || i < 0 || j < 0 {
        0.0
    } else if i == 0 && j == 0 && t == 0 {
        (-q * qx * qx).exp()
    } else if j == 0 {
        hermite_e(i - 1, j, t - 1, qx, a, b) / (2.0 * p)
            - q * qx / a * hermite_e(i - 1, j, t, qx, a, b)
            + (t + 1) as f64 * hermite_e(i - 1, j, t + 1, qx, a, b)
    } else {
        hermite_e(i, j - 1, t - 1, qx, a, b) / (2.0 * p)
            + q * qx / b * hermite_e(i, j - 1, t, qx, a, b)
            + (t + 1) as f64 * hermite_e(i, j - 1, t + 1, qx, a, b)
    }
}

/// Boys function F_n(T) = ∫₀¹ t^(2n) exp(-T t²) dt.
///
/// # Arguments
/// * `n` – order (0..=4 are used for s and p functions).
/// * `t` – argument T ≥ 0.
pub fn boys(n: i32, t: f64) -> f64 {
    let nf = n as f64;
    if t < 1e-10 {
        return 1.0 / (2.0 * nf + 1.0) - t / (2.0 * nf + 3.0);
    }
    if t > 35.0 {
        // Asymptotic form: (2n-1)!! / 2^(n+1) * sqrt(pi / T^(2n+1))
        let mut df = 1.0;
        let mut k = 2 * n - 1;
        while k > 1 {
            df *= k as f64;
            k -= 2;
        }
        return df / 2f64.powi(n + 1) * (PI / t.powi(2 * n + 1)).sqrt();
    }
    // Series with only positive terms, then multiply by exp(-T)
    let mut term = 1.0 / (2.0 * nf + 1.0);
    let mut sum = term;
    let mut k = 1.0;
    while term > 1e-17 * sum {
        term *= 2.0 * t / (2.0 * nf + 2.0 * k + 1.0);
        sum += term;
        k += 1.0;
    }
    (-t).exp() * sum
}

/// Hermite Coulomb integral R_{tuv}^n.
#[allow(clippy::too_many_arguments)]
fn hermite_r(t: i32, u: i32, v: i32, n: i32, p: f64, pc: P3, rpc2: f64) -> f64 {
    if t < 0 || u < 0 || v < 0 {
        return 0.0;
    }
    if t == 0 && u == 0 && v == 0 {
        return (-2.0 * p).powi(n) * boys(n, p * rpc2);
    }
    if t == 0 && u == 0 {
        (v - 1) as f64 * hermite_r(t, u, v - 2, n + 1, p, pc, rpc2)
            + pc[2] * hermite_r(t, u, v - 1, n + 1, p, pc, rpc2)
    } else if t == 0 {
        (u - 1) as f64 * hermite_r(t, u - 2, v, n + 1, p, pc, rpc2)
            + pc[1] * hermite_r(t, u - 1, v, n + 1, p, pc, rpc2)
    } else {
        (t - 1) as f64 * hermite_r(t - 2, u, v, n + 1, p, pc, rpc2)
            + pc[0] * hermite_r(t - 1, u, v, n + 1, p, pc, rpc2)
    }
}

fn prim_overlap(a: f64, la: [i32; 3], ca: P3, b: f64, lb: [i32; 3], cb: P3) -> f64 {
    let p = a + b;
    (0..3)
        .map(|d| hermite_e(la[d], lb[d], 0, ca[d] - cb[d], a, b))
        .product::<f64>()
        * (PI / p).powf(1.5)
}

fn prim_kinetic(a: f64, la: [i32; 3], ca: P3, b: f64, lb: [i32; 3], cb: P3) -> f64 {
    let s = |lb2: [i32; 3]| prim_overlap(a, la, ca, b, lb2, cb);
    let lsum = (lb[0] + lb[1] + lb[2]) as f64;
    let mut t = b * (2.0 * lsum + 3.0) * s(lb);
    for d in 0..3 {
        let mut up = lb;
        up[d] += 2;
        let mut down = lb;
        down[d] -= 2;
        t -= 2.0 * b * b * s(up);
        if lb[d] >= 2 {
            t -= 0.5 * (lb[d] * (lb[d] - 1)) as f64 * s(down);
        }
    }
    t
}

fn gaussian_product(a: f64, ca: P3, b: f64, cb: P3) -> (f64, P3) {
    let p = a + b;
    (
        p,
        [
            (a * ca[0] + b * cb[0]) / p,
            (a * ca[1] + b * cb[1]) / p,
            (a * ca[2] + b * cb[2]) / p,
        ],
    )
}

fn prim_nuclear(a: f64, la: [i32; 3], ca: P3, b: f64, lb: [i32; 3], cb: P3, c: P3) -> f64 {
    let (p, pp) = gaussian_product(a, ca, b, cb);
    let pc = [pp[0] - c[0], pp[1] - c[1], pp[2] - c[2]];
    let rpc2 = pc[0] * pc[0] + pc[1] * pc[1] + pc[2] * pc[2];
    let mut sum = 0.0;
    for t in 0..=la[0] + lb[0] {
        let ex = hermite_e(la[0], lb[0], t, ca[0] - cb[0], a, b);
        for u in 0..=la[1] + lb[1] {
            let ey = hermite_e(la[1], lb[1], u, ca[1] - cb[1], a, b);
            for v in 0..=la[2] + lb[2] {
                let ez = hermite_e(la[2], lb[2], v, ca[2] - cb[2], a, b);
                sum += ex * ey * ez * hermite_r(t, u, v, 0, p, pc, rpc2);
            }
        }
    }
    2.0 * PI / p * sum
}

#[allow(clippy::too_many_arguments)]
fn prim_eri(
    a: f64,
    la: [i32; 3],
    ca: P3,
    b: f64,
    lb: [i32; 3],
    cb: P3,
    c: f64,
    lc: [i32; 3],
    cc: P3,
    d: f64,
    ld: [i32; 3],
    cd: P3,
) -> f64 {
    let (p, pp) = gaussian_product(a, ca, b, cb);
    let (q, qq) = gaussian_product(c, cc, d, cd);
    let alpha = p * q / (p + q);
    let pq = [pp[0] - qq[0], pp[1] - qq[1], pp[2] - qq[2]];
    let rpq2 = pq[0] * pq[0] + pq[1] * pq[1] + pq[2] * pq[2];

    // Pre-tabulate the Hermite coefficients of both charge distributions
    let tab = |l1: [i32; 3], l2: [i32; 3], c1: P3, c2: P3, e1: f64, e2: f64| {
        let mut v: Vec<Vec<f64>> = Vec::with_capacity(3);
        for dim in 0..3 {
            v.push(
                (0..=l1[dim] + l2[dim])
                    .map(|t| hermite_e(l1[dim], l2[dim], t, c1[dim] - c2[dim], e1, e2))
                    .collect(),
            );
        }
        v
    };
    let eab = tab(la, lb, ca, cb, a, b);
    let ecd = tab(lc, ld, cc, cd, c, d);

    let mut sum = 0.0;
    for (t, ex) in eab[0].iter().enumerate() {
        for (u, ey) in eab[1].iter().enumerate() {
            for (v, ez) in eab[2].iter().enumerate() {
                let e1 = ex * ey * ez;
                for (tau, fx) in ecd[0].iter().enumerate() {
                    for (nu, fy) in ecd[1].iter().enumerate() {
                        for (phi, fz) in ecd[2].iter().enumerate() {
                            let sign = if (tau + nu + phi) % 2 == 0 { 1.0 } else { -1.0 };
                            sum += e1
                                * sign
                                * fx
                                * fy
                                * fz
                                * hermite_r(
                                    (t + tau) as i32,
                                    (u + nu) as i32,
                                    (v + phi) as i32,
                                    0,
                                    alpha,
                                    pq,
                                    rpq2,
                                );
                        }
                    }
                }
            }
        }
    }
    2.0 * PI.powf(2.5) / (p * q * (p + q).sqrt()) * sum
}

fn contract2(a: &Basis, b: &Basis, f: impl Fn(f64, f64) -> f64) -> f64 {
    let mut s = 0.0;
    for (&ea, &ca) in a.exps.iter().zip(&a.coefs) {
        for (&eb, &cb) in b.exps.iter().zip(&b.coefs) {
            s += ca * cb * f(ea, eb);
        }
    }
    s
}

/// Overlap integral ⟨a|b⟩.
///
/// # Arguments
/// * `a`, `b` – the two basis functions.
pub fn overlap(a: &Basis, b: &Basis) -> f64 {
    contract2(a, b, |ea, eb| {
        prim_overlap(ea, a.l, a.center, eb, b.l, b.center)
    })
}

/// Kinetic energy integral ⟨a| -½∇² |b⟩ in hartree.
///
/// # Arguments
/// * `a`, `b` – the two basis functions.
pub fn kinetic(a: &Basis, b: &Basis) -> f64 {
    contract2(a, b, |ea, eb| {
        prim_kinetic(ea, a.l, a.center, eb, b.l, b.center)
    })
}

/// Nuclear attraction integral ⟨a| -z/|r-c| |b⟩ in hartree (negative).
///
/// # Arguments
/// * `a`, `b` – the two basis functions.
/// * `c` – position of the nucleus in bohr.
/// * `z` – nuclear charge.
pub fn nuclear(a: &Basis, b: &Basis, c: P3, z: f64) -> f64 {
    -z * contract2(a, b, |ea, eb| {
        prim_nuclear(ea, a.l, a.center, eb, b.l, b.center, c)
    })
}

/// Electron repulsion integral (ab|cd) in chemists' notation, in hartree.
/// Slow reference implementation; the program uses [`crate::eri`].
///
/// # Arguments
/// * `a`, `b` – basis functions of electron 1.
/// * `c`, `d` – basis functions of electron 2.
pub fn eri(a: &Basis, b: &Basis, c: &Basis, d: &Basis) -> f64 {
    let mut s = 0.0;
    for (&ea, &ka) in a.exps.iter().zip(&a.coefs) {
        for (&eb, &kb) in b.exps.iter().zip(&b.coefs) {
            for (&ec, &kc) in c.exps.iter().zip(&c.coefs) {
                for (&ed, &kd) in d.exps.iter().zip(&d.coefs) {
                    s += ka
                        * kb
                        * kc
                        * kd
                        * prim_eri(
                            ea, a.l, a.center, eb, b.l, b.center, ec, c.l, c.center, ed, d.l,
                            d.center,
                        );
                }
            }
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    // STO-3G data for the integral tests (the program uses molecule.rs)
    // ------------------------------------------------------------ STO-3G ----

    const STO3G_1S_COEFS: [f64; 3] = [0.15432897, 0.53532814, 0.44463454];
    const STO3G_2S_COEFS: [f64; 3] = [-0.09996723, 0.39951283, 0.70011547];
    const STO3G_2P_COEFS: [f64; 3] = [0.15591627, 0.60768372, 0.39195739];

    fn sto3g_hydrogen(c: P3) -> Vec<Basis> {
        vec![Basis::new(
            c,
            [0, 0, 0],
            &[3.42525091, 0.62391373, 0.16885540],
            &STO3G_1S_COEFS,
        )]
    }

    /// O: 1s, 2s, 2px, 2py, 2pz (in this order).
    fn sto3g_oxygen(c: P3) -> Vec<Basis> {
        let sp = [5.0331513, 1.1695961, 0.3803890];
        vec![
            Basis::new(
                c,
                [0, 0, 0],
                &[130.7093200, 23.8088610, 6.4436083],
                &STO3G_1S_COEFS,
            ),
            Basis::new(c, [0, 0, 0], &sp, &STO3G_2S_COEFS),
            Basis::new(c, [1, 0, 0], &sp, &STO3G_2P_COEFS),
            Basis::new(c, [0, 1, 0], &sp, &STO3G_2P_COEFS),
            Basis::new(c, [0, 0, 1], &sp, &STO3G_2P_COEFS),
        ]
    }

    #[test]
    fn boys_values() {
        assert!((boys(0, 0.0) - 1.0).abs() < 1e-12);
        // F0(1) = sqrt(pi)/2 * erf(1) = 0.746824132812427
        assert!((boys(0, 1.0) - 0.746824132812427).abs() < 1e-12);
        // Continuity across the switch to the asymptotic branch
        for n in 0..5 {
            let a = boys(n, 34.999);
            let b = boys(n, 35.001);
            assert!(((a - b) / a).abs() < 1e-3, "n={n}");
        }
    }

    #[test]
    fn normalised() {
        for b in sto3g_oxygen([0.1, 0.2, 0.3]) {
            assert!((overlap(&b, &b) - 1.0).abs() < 1e-10);
        }
    }

    #[test]
    fn szabo_ostlund_h2_integrals() {
        // Szabo & Ostlund, table 3.5 (STO-3G, R = 1.4 bohr)
        let a = &sto3g_hydrogen([0.0, 0.0, 0.0])[0];
        let b = &sto3g_hydrogen([1.4, 0.0, 0.0])[0];
        assert!((overlap(a, b) - 0.6593).abs() < 1e-4);
        assert!((kinetic(a, a) - 0.7600).abs() < 1e-4);
        assert!(
            (nuclear(a, a, a.center, 1.0) + nuclear(a, a, b.center, 1.0) + 1.8804).abs() < 1e-4
        );
        assert!((eri(a, a, a, a) - 0.7746).abs() < 1e-4);
        assert!((eri(a, a, b, b) - 0.5697).abs() < 1e-4);
        assert!((eri(a, b, a, b) - 0.2970).abs() < 1e-4);
    }
}
