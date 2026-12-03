//! Fast electron repulsion integrals over shells (s and p) with the
//! McMurchie-Davidson scheme: precomputed primitive-pair Hermite tables, one
//! R table per primitive quartet shared by all Cartesian components, primitive
//! and Schwarz screening, and a resumable job so a browser can show progress.

#[cfg(not(feature = "std"))]
#[allow(unused_imports)]
use crate::math::FloatExt;
use alloc::{vec, vec::Vec};
use core::f64::consts::PI;

use crate::gaussian::{Basis, P3};

/// A contracted shell: all Cartesian components share exponents and
/// (normalised) coefficients.
#[derive(Clone, Debug)]
pub struct Shell {
    /// Centre in bohr
    pub center: P3,
    /// 0 = s, 1 = p
    pub l: usize,
    /// Primitive exponents in bohr⁻²
    pub exps: Vec<f64>,
    /// Contraction coefficients including primitive normalisation
    pub coefs: Vec<f64>,
    /// Index of the first basis function of this shell
    pub first: usize,
}

const S_COMPS: [[usize; 3]; 1] = [[0, 0, 0]];
const P_COMPS: [[usize; 3]; 3] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

impl Shell {
    /// Cartesian powers of the components: one for s, three (x, y, z) for p.
    pub fn comps(&self) -> &'static [[usize; 3]] {
        if self.l == 0 {
            &S_COMPS
        } else {
            &P_COMPS
        }
    }

    /// Basis functions of this shell, in component order.
    pub fn basis_functions(&self) -> Vec<Basis> {
        self.comps()
            .iter()
            .map(|c| Basis {
                center: self.center,
                l: [c[0] as i32, c[1] as i32, c[2] as i32],
                exps: self.exps.clone(),
                coefs: self.coefs.clone(),
            })
            .collect()
    }

    /// Build from coefficients that refer to normalised primitives and
    /// renormalise the contraction. `first` is set to 0; the caller numbers
    /// the shells.
    ///
    /// # Arguments
    /// * `center` – position in bohr.
    /// * `l` – angular momentum, 0 = s or 1 = p.
    /// * `exps` – primitive exponents in bohr⁻².
    /// * `coefs` – contraction coefficients for normalised primitives.
    pub fn new(center: P3, l: usize, exps: &[f64], coefs: &[f64]) -> Self {
        let b = Basis::new(center, [l as i32, 0, 0], exps, coefs);
        Shell {
            center,
            l,
            exps: b.exps,
            coefs: b.coefs,
            first: 0,
        }
    }
}

/// Boys functions F_0..=F_m(T) by series for F_m and downward recursion.
fn boys_all(m: usize, t: f64, out: &mut [f64; 5]) {
    if t > 35.0 {
        // Asymptotic: F_0 = sqrt(pi/T)/2, F_n = (2n-1)/(2T) F_(n-1)
        out[0] = 0.5 * (PI / t).sqrt();
        for n in 1..=m {
            out[n] = out[n - 1] * (2 * n - 1) as f64 / (2.0 * t);
        }
        return;
    }
    let mf = m as f64;
    let mut term = 1.0 / (2.0 * mf + 1.0);
    let mut sum = term;
    let mut k = 1.0;
    while term > 1e-17 * sum {
        term *= 2.0 * t / (2.0 * mf + 2.0 * k + 1.0);
        sum += term;
        k += 1.0;
    }
    let et = (-t).exp();
    out[m] = et * sum;
    for n in (0..m).rev() {
        out[n] = (2.0 * t * out[n + 1] + et) / (2 * n + 1) as f64;
    }
}

const LMAX: usize = 4;
const D: usize = LMAX + 1;

/// R^0_{tuv} for t+u+v <= l, flat index (t*D + u)*D + v.
fn r_table(l: usize, alpha: f64, pq: P3, out: &mut [f64; D * D * D]) {
    let rpq2 = pq[0] * pq[0] + pq[1] * pq[1] + pq[2] * pq[2];
    let mut f = [0.0; 5];
    boys_all(l, alpha * rpq2, &mut f);
    // work[n][t][u][v]
    let mut work = [0.0f64; D * D * D * D];
    let ix = |n: usize, t: usize, u: usize, v: usize| ((n * D + t) * D + u) * D + v;
    let mut pw = 1.0;
    for (n, fv) in f.iter().enumerate().take(l + 1) {
        work[ix(n, 0, 0, 0)] = pw * fv;
        pw *= -2.0 * alpha;
    }
    for total in 1..=l {
        for n in 0..=(l - total) {
            for t in 0..=total {
                for u in 0..=(total - t) {
                    let v = total - t - u;
                    let val = if t > 0 {
                        let a = if t > 1 {
                            (t - 1) as f64 * work[ix(n + 1, t - 2, u, v)]
                        } else {
                            0.0
                        };
                        a + pq[0] * work[ix(n + 1, t - 1, u, v)]
                    } else if u > 0 {
                        let a = if u > 1 {
                            (u - 1) as f64 * work[ix(n + 1, t, u - 2, v)]
                        } else {
                            0.0
                        };
                        a + pq[1] * work[ix(n + 1, t, u - 1, v)]
                    } else {
                        let a = if v > 1 {
                            (v - 1) as f64 * work[ix(n + 1, t, u, v - 2)]
                        } else {
                            0.0
                        };
                        a + pq[2] * work[ix(n + 1, t, u, v - 1)]
                    };
                    work[ix(n, t, u, v)] = val;
                }
            }
        }
    }
    out.copy_from_slice(&work[..D * D * D]);
}

/// Hermite coefficients for one dimension: e[i][j][t], i, j <= 1, t <= 2.
fn hermite_1d(qx: f64, a: f64, b: f64) -> [[[f64; 3]; 2]; 2] {
    let p = a + b;
    let mu = a * b / p;
    let mut e = [[[0.0; 3]; 2]; 2];
    e[0][0][0] = (-mu * qx * qx).exp();
    // Raise i: E^{i+1,j}_t = 1/(2p) E^{ij}_{t-1} - (mu qx / a) E^{ij}_t + (t+1) E^{ij}_{t+1}
    e[1][0][0] = -mu * qx / a * e[0][0][0];
    e[1][0][1] = e[0][0][0] / (2.0 * p);
    // Raise j: E^{i,j+1}_t = 1/(2p) E^{ij}_{t-1} + (mu qx / b) E^{ij}_t + (t+1) E^{ij}_{t+1}
    e[0][1][0] = mu * qx / b * e[0][0][0];
    e[0][1][1] = e[0][0][0] / (2.0 * p);
    e[1][1][0] = mu * qx / b * e[1][0][0] + e[1][0][1];
    e[1][1][1] = e[1][0][0] / (2.0 * p) + mu * qx / b * e[1][0][1];
    e[1][1][2] = e[1][0][1] / (2.0 * p);
    e
}

struct PrimPair {
    p: f64,
    center: P3,
    coef: f64,
    e: [[[[f64; 3]; 2]; 2]; 3],
}

struct ShellPair {
    a: usize,
    b: usize,
    prims: Vec<PrimPair>,
}

fn make_pair(shells: &[Shell], a: usize, b: usize) -> ShellPair {
    let (sa, sb) = (&shells[a], &shells[b]);
    let mut prims = Vec::new();
    for (&ea, &ca) in sa.exps.iter().zip(&sa.coefs) {
        for (&eb, &cb) in sb.exps.iter().zip(&sb.coefs) {
            let p = ea + eb;
            let e = [
                hermite_1d(sa.center[0] - sb.center[0], ea, eb),
                hermite_1d(sa.center[1] - sb.center[1], ea, eb),
                hermite_1d(sa.center[2] - sb.center[2], ea, eb),
            ];
            // Primitive screening on the overlap prefactor
            if (ca * cb * e[0][0][0][0] * e[1][0][0][0] * e[2][0][0][0]).abs() < 1e-15 {
                continue;
            }
            let center = [
                (ea * sa.center[0] + eb * sb.center[0]) / p,
                (ea * sa.center[1] + eb * sb.center[1]) / p,
                (ea * sa.center[2] + eb * sb.center[2]) / p,
            ];
            prims.push(PrimPair {
                p,
                center,
                coef: ca * cb,
                e,
            });
        }
    }
    ShellPair { a, b, prims }
}

/// (AB|CD) for all components, out[((ia*nb + ib)*nc + ic)*nd + id].
fn quartet(shells: &[Shell], ab: &ShellPair, cd: &ShellPair, out: &mut [f64]) -> usize {
    let (sa, sb, sc, sd) = (&shells[ab.a], &shells[ab.b], &shells[cd.a], &shells[cd.b]);
    let (ca, cb, cc, cdc) = (sa.comps(), sb.comps(), sc.comps(), sd.comps());
    let (nb, nc, nd) = (cb.len(), cc.len(), cdc.len());
    out[..ca.len() * nb * nc * nd]
        .iter_mut()
        .for_each(|v| *v = 0.0);
    let l = sa.l + sb.l + sc.l + sd.l;
    let mut r = [0.0f64; D * D * D];
    let mut work = 0;
    for pp in &ab.prims {
        for qq in &cd.prims {
            work += 1;
            let (p, q) = (pp.p, qq.p);
            let alpha = p * q / (p + q);
            let pq = [
                pp.center[0] - qq.center[0],
                pp.center[1] - qq.center[1],
                pp.center[2] - qq.center[2],
            ];
            r_table(l, alpha, pq, &mut r);
            let pref = 2.0 * PI.powf(2.5) / (p * q * (p + q).sqrt()) * pp.coef * qq.coef;
            for (ia, la) in ca.iter().enumerate() {
                for (ib, lb) in cb.iter().enumerate() {
                    let ex = &pp.e[0][la[0]][lb[0]];
                    let ey = &pp.e[1][la[1]][lb[1]];
                    let ez = &pp.e[2][la[2]][lb[2]];
                    let (tx, ty, tz) = (la[0] + lb[0], la[1] + lb[1], la[2] + lb[2]);
                    for (ic, lc) in cc.iter().enumerate() {
                        for (id, ld) in cdc.iter().enumerate() {
                            let fx = &qq.e[0][lc[0]][ld[0]];
                            let fy = &qq.e[1][lc[1]][ld[1]];
                            let fz = &qq.e[2][lc[2]][ld[2]];
                            let (sx, sy, sz) = (lc[0] + ld[0], lc[1] + ld[1], lc[2] + ld[2]);
                            let mut sum = 0.0;
                            for t in 0..=tx {
                                for u in 0..=ty {
                                    for v in 0..=tz {
                                        let e1 = ex[t] * ey[u] * ez[v];
                                        let mut inner = 0.0;
                                        for tau in 0..=sx {
                                            for nu in 0..=sy {
                                                for phi in 0..=sz {
                                                    let f = fx[tau] * fy[nu] * fz[phi];
                                                    let rv =
                                                        r[((t + tau) * D + u + nu) * D + v + phi];
                                                    if (tau + nu + phi) % 2 == 0 {
                                                        inner += f * rv;
                                                    } else {
                                                        inner -= f * rv;
                                                    }
                                                }
                                            }
                                        }
                                        sum += e1 * inner;
                                    }
                                }
                            }
                            out[((ia * nb + ib) * nc + ic) * nd + id] += pref * sum;
                        }
                    }
                }
            }
        }
    }
    work
}

/// All two-electron integrals (ij|kl) as a dense n^4 array, computed in
/// resumable chunks.
pub struct EriJob {
    shells: Vec<Shell>,
    pairs: Vec<ShellPair>,
    schwarz: Vec<f64>,
    n: usize,
    next_ij: usize,
    next_kl: usize,
    total_work: f64,
    done_work: f64,
    /// Result: (ij|kl) at `((i * n + j) * n + k) * n + l`
    pub g: Vec<f64>,
}

impl EriJob {
    /// Prepare the job: primitive pairs, Schwarz bounds and the work estimate.
    ///
    /// # Arguments
    /// * `shells` – all shells of the molecule, with `first` set to the
    ///   index of their first basis function.
    pub fn new(shells: Vec<Shell>) -> Self {
        let n: usize = shells.iter().map(|s| s.comps().len()).sum();
        let mut pairs = Vec::new();
        for a in 0..shells.len() {
            for b in 0..=a {
                pairs.push(make_pair(&shells, a, b));
            }
        }
        // Schwarz bounds sqrt(max |(ab|ab)|)
        let mut buf = vec![0.0; 81];
        let schwarz = pairs
            .iter()
            .map(|pr| {
                quartet(&shells, pr, pr, &mut buf);
                buf.iter().fold(0.0f64, |m, v| m.max(v.abs())).sqrt()
            })
            .collect();
        let total_work: f64 = (0..pairs.len())
            .map(|i| {
                let pi = pairs[i].prims.len() as f64;
                (0..=i)
                    .map(|j| pi * pairs[j].prims.len() as f64)
                    .sum::<f64>()
            })
            .sum();
        EriJob {
            shells,
            pairs,
            schwarz,
            n,
            next_ij: 0,
            next_kl: 0,
            total_work: total_work.max(1.0),
            done_work: 0.0,
            g: vec![0.0; n * n * n * n],
        }
    }

    /// Number of basis functions.
    pub fn n(&self) -> usize {
        self.n
    }

    /// True once all integrals are computed.
    pub fn done(&self) -> bool {
        self.next_ij >= self.pairs.len()
    }

    /// Fraction of the work done, 0..1 (1 only when finished).
    pub fn progress(&self) -> f64 {
        if self.done() {
            1.0
        } else {
            (self.done_work / self.total_work).min(0.999)
        }
    }

    /// Continue computing; returns true when done.
    ///
    /// # Arguments
    /// * `budget` – about how many primitive quartets to process in this
    ///   call (screened-out quartets count as one).
    pub fn step(&mut self, budget: usize) -> bool {
        let mut buf = vec![0.0; 81];
        let mut spent = 0usize;
        let n = self.n;
        while !self.done() && spent < budget {
            let (ij, kl) = (self.next_ij, self.next_kl);
            let (p1, p2) = (&self.pairs[ij], &self.pairs[kl]);
            spent += 1;
            let w = p1.prims.len() * p2.prims.len();
            self.done_work += w as f64;
            if self.schwarz[ij] * self.schwarz[kl] >= 1e-11 {
                spent += quartet(&self.shells, p1, p2, &mut buf);
                let (sa, sb, sc, sd) = (
                    &self.shells[p1.a],
                    &self.shells[p1.b],
                    &self.shells[p2.a],
                    &self.shells[p2.b],
                );
                let (na, nb, nc, nd) = (
                    sa.comps().len(),
                    sb.comps().len(),
                    sc.comps().len(),
                    sd.comps().len(),
                );
                for ia in 0..na {
                    for ib in 0..nb {
                        for ic in 0..nc {
                            for id in 0..nd {
                                let v = buf[((ia * nb + ib) * nc + ic) * nd + id];
                                let (i, j, k, l) =
                                    (sa.first + ia, sb.first + ib, sc.first + ic, sd.first + id);
                                for (a, b, c, d) in [
                                    (i, j, k, l),
                                    (j, i, k, l),
                                    (i, j, l, k),
                                    (j, i, l, k),
                                    (k, l, i, j),
                                    (l, k, i, j),
                                    (k, l, j, i),
                                    (l, k, j, i),
                                ] {
                                    self.g[((a * n + b) * n + c) * n + d] = v;
                                }
                            }
                        }
                    }
                }
            }
            if kl == ij {
                self.next_ij += 1;
                self.next_kl = 0;
            } else {
                self.next_kl += 1;
            }
        }
        self.done()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gaussian::eri;

    fn water_shells() -> Vec<Shell> {
        let one_s = [0.15432897, 0.53532814, 0.44463454];
        let sp = [5.0331513, 1.1695961, 0.3803890];
        let mut shells = vec![
            Shell::new(
                [0.0, 0.0, 0.2],
                0,
                &[130.70932, 23.808861, 6.4436083],
                &one_s,
            ),
            Shell::new(
                [0.0, 0.0, 0.2],
                0,
                &sp,
                &[-0.09996723, 0.39951283, 0.70011547],
            ),
            Shell::new(
                [0.0, 0.0, 0.2],
                1,
                &sp,
                &[0.15591627, 0.60768372, 0.39195739],
            ),
            Shell::new(
                [1.43, 0.0, -0.9],
                0,
                &[3.42525091, 0.62391373, 0.16885540],
                &one_s,
            ),
            Shell::new(
                [-1.43, 0.1, -0.9],
                0,
                &[3.42525091, 0.62391373, 0.16885540],
                &one_s,
            ),
        ];
        let mut first = 0;
        for s in &mut shells {
            s.first = first;
            first += s.comps().len();
        }
        shells
    }

    #[test]
    fn boys_downward_matches_reference() {
        let mut f = [0.0; 5];
        for &t in &[0.0, 0.3, 2.0, 10.0, 34.0, 40.0] {
            boys_all(4, t, &mut f);
            for (n, fv) in f.iter().enumerate() {
                let r = crate::gaussian::boys(n as i32, t);
                assert!(((fv - r) / r).abs() < 1e-9, "n={n} t={t}: {fv} vs {r}");
            }
        }
    }

    #[test]
    fn matches_reference_implementation() {
        let shells = water_shells();
        let basis: Vec<Basis> = shells.iter().flat_map(|s| s.basis_functions()).collect();
        let mut job = EriJob::new(shells);
        while !job.step(50) {}
        let n = job.n();
        let mut max_err = 0.0f64;
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    for l in 0..n {
                        let r = eri(&basis[i], &basis[j], &basis[k], &basis[l]);
                        max_err = max_err.max((r - job.g[((i * n + j) * n + k) * n + l]).abs());
                    }
                }
            }
        }
        assert!(max_err < 1e-10, "max error {max_err}");
    }
}
