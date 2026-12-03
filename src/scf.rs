//! Closed-shell restricted Hartree-Fock (Roothaan-Hall) with a small dense
//! matrix toolkit. Sized for minimal basis sets (a handful of functions).

use crate::eri::{EriJob, Shell};
use crate::gaussian::{kinetic, nuclear, overlap, Basis, P3};
#[cfg(not(feature = "std"))]
#[allow(unused_imports)]
use crate::math::FloatExt;
use alloc::{vec, vec::Vec};

/// Square matrix, row-major.
#[derive(Clone, Debug)]
pub struct Mat {
    /// Number of rows and columns
    pub n: usize,
    /// Elements, row-major: element (i, j) at `i * n + j`
    pub a: Vec<f64>,
}

impl Mat {
    /// n × n zero matrix.
    ///
    /// # Arguments
    /// * `n` – number of rows and columns.
    pub fn zeros(n: usize) -> Self {
        Mat {
            n,
            a: vec![0.0; n * n],
        }
    }
    /// Element (i, j).
    ///
    /// # Arguments
    /// * `i` – row, `j` – column.
    #[inline]
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.a[i * self.n + j]
    }
    /// Set element (i, j).
    ///
    /// # Arguments
    /// * `i` – row, `j` – column.
    /// * `v` – new value.
    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        self.a[i * self.n + j] = v;
    }
    /// Matrix product `self · o`.
    ///
    /// # Arguments
    /// * `o` – right factor, same size.
    pub fn mul(&self, o: &Mat) -> Mat {
        let n = self.n;
        let mut r = Mat::zeros(n);
        for i in 0..n {
            for k in 0..n {
                let x = self.get(i, k);
                for j in 0..n {
                    r.a[i * n + j] += x * o.get(k, j);
                }
            }
        }
        r
    }
    /// Transposed matrix.
    pub fn transpose(&self) -> Mat {
        let mut r = Mat::zeros(self.n);
        for i in 0..self.n {
            for j in 0..self.n {
                r.set(j, i, self.get(i, j));
            }
        }
        r
    }
}

/// Cyclic Jacobi eigen decomposition of a symmetric matrix.
/// Returns eigenvalues ascending and eigenvectors as columns.
///
/// # Arguments
/// * `m` – symmetric matrix (only small sizes are intended).
pub fn eigh(m: &Mat) -> (Vec<f64>, Mat) {
    let n = m.n;
    let mut a = m.clone();
    let mut v = Mat::zeros(n);
    for i in 0..n {
        v.set(i, i, 1.0);
    }
    for _sweep in 0..100 {
        let off: f64 = (0..n)
            .flat_map(|i| (0..n).filter(move |&j| j != i).map(move |j| (i, j)))
            .map(|(i, j)| a.get(i, j).powi(2))
            .sum();
        if off < 1e-22 {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = a.get(p, q);
                if apq.abs() < 1e-300 {
                    continue;
                }
                let theta = (a.get(q, q) - a.get(p, p)) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a.get(k, p);
                    let akq = a.get(k, q);
                    a.set(k, p, c * akp - s * akq);
                    a.set(k, q, s * akp + c * akq);
                }
                for k in 0..n {
                    let apk = a.get(p, k);
                    let aqk = a.get(q, k);
                    a.set(p, k, c * apk - s * aqk);
                    a.set(q, k, s * apk + c * aqk);
                }
                for k in 0..n {
                    let vkp = v.get(k, p);
                    let vkq = v.get(k, q);
                    v.set(k, p, c * vkp - s * vkq);
                    v.set(k, q, s * vkp + c * vkq);
                }
            }
        }
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| a.get(i, i).partial_cmp(&a.get(j, j)).unwrap());
    let vals = idx.iter().map(|&i| a.get(i, i)).collect();
    let mut vecs = Mat::zeros(n);
    for (col, &i) in idx.iter().enumerate() {
        for k in 0..n {
            vecs.set(k, col, v.get(k, i));
        }
    }
    (vals, vecs)
}

/// A nucleus: position and charge.
pub struct Nucleus {
    /// Position in bohr
    pub pos: P3,
    /// Nuclear charge Z
    pub charge: f64,
}

/// Outcome of a closed-shell SCF calculation.
pub struct ScfResult {
    /// Total energy (electronic + nuclear repulsion) in hartree
    pub total_energy: f64,
    /// Orbital energies in hartree, ascending
    pub orbital_energies: Vec<f64>,
    /// MO coefficients, column i = orbital i
    pub coefs: Mat,
    /// Number of doubly occupied orbitals
    pub n_occupied: usize,
    /// SCF iterations used
    pub iterations: usize,
    /// True if energy and DIIS error met the thresholds
    pub converged: bool,
}

/// Overlap S and core Hamiltonian H = T + V.
///
/// # Arguments
/// * `basis` – all basis functions of the molecule.
/// * `nuclei` – all nuclei (for the attraction integrals).
pub fn one_electron(basis: &[Basis], nuclei: &[Nucleus]) -> (Mat, Mat) {
    let n = basis.len();
    let mut s = Mat::zeros(n);
    let mut h = Mat::zeros(n);
    for i in 0..n {
        for j in 0..=i {
            let sij = overlap(&basis[i], &basis[j]);
            let mut hij = kinetic(&basis[i], &basis[j]);
            for nuc in nuclei {
                hij += nuclear(&basis[i], &basis[j], nuc.pos, nuc.charge);
            }
            s.set(i, j, sij);
            s.set(j, i, sij);
            h.set(i, j, hij);
            h.set(j, i, hij);
        }
    }
    (s, h)
}

/// Repulsion energy between the nuclei in hartree.
///
/// # Arguments
/// * `nuclei` – all nuclei of the molecule.
pub fn nuclear_repulsion(nuclei: &[Nucleus]) -> f64 {
    let mut e = 0.0;
    for (a, na) in nuclei.iter().enumerate() {
        for nb in &nuclei[..a] {
            let r = ((0..3).map(|k| (na.pos[k] - nb.pos[k]).powi(2)).sum::<f64>()).sqrt();
            e += na.charge * nb.charge / r;
        }
    }
    e
}

/// Solve the small dense system a x = b by Gaussian elimination with
/// partial pivoting; None if singular.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let m = b.len();
    for c in 0..m {
        let piv = (c..m).max_by(|&i, &j| a[i][c].abs().partial_cmp(&a[j][c].abs()).unwrap())?;
        if a[piv][c].abs() < 1e-14 {
            return None;
        }
        a.swap(c, piv);
        b.swap(c, piv);
        for r in c + 1..m {
            let f = a[r][c] / a[c][c];
            for k in c..m {
                a[r][k] -= f * a[c][k];
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = vec![0.0; m];
    for r in (0..m).rev() {
        let s: f64 = (r + 1..m).map(|k| a[r][k] * x[k]).sum();
        x[r] = (b[r] - s) / a[r][r];
    }
    Some(x)
}

/// Roothaan-Hall SCF with DIIS acceleration.
///
/// # Arguments
/// * `s` – overlap matrix.
/// * `h` – core Hamiltonian T + V.
/// * `g` – dense two-electron integrals, `g[((i*n+j)*n+k)*n+l] = (ij|kl)`.
/// * `e_nuc` – nuclear repulsion energy, added to the total energy.
/// * `n_occ` – number of doubly occupied orbitals (electrons / 2).
/// * `guess` – starting density matrix, e.g. a superposition of free-atom
///   densities; `None` starts from the core Hamiltonian, which can end in a
///   wrong state for multiple bonds (N2).
pub fn scf(
    s: &Mat,
    h: &Mat,
    g: &[f64],
    e_nuc: f64,
    n_occ: usize,
    guess: Option<&Mat>,
) -> ScfResult {
    let n = s.n;
    let idx = |i: usize, j: usize, k: usize, l: usize| ((i * n + j) * n + k) * n + l;

    // Symmetric orthogonalisation X = S^(-1/2)
    let (sv, su) = eigh(s);
    let mut d = Mat::zeros(n);
    for i in 0..n {
        d.set(i, i, 1.0 / sv[i].sqrt());
    }
    let x = su.mul(&d).mul(&su.transpose());
    let xt = x.transpose();

    let diagonalise = |f: &Mat| {
        let (eps, cp) = eigh(&xt.mul(f).mul(&x));
        (eps, x.mul(&cp))
    };
    let density = |c: &Mat| {
        let mut p = Mat::zeros(n);
        for i in 0..n {
            for j in 0..n {
                let v: f64 = (0..n_occ).map(|o| 2.0 * c.get(i, o) * c.get(j, o)).sum();
                p.set(i, j, v);
            }
        }
        p
    };
    let fock = |p: &Mat| {
        let mut f = h.clone();
        for i in 0..n {
            for j in 0..=i {
                let mut gij = 0.0;
                for k in 0..n {
                    for l in 0..n {
                        gij += p.get(k, l) * (g[idx(i, j, k, l)] - 0.5 * g[idx(i, k, j, l)]);
                    }
                }
                f.a[i * n + j] += gij;
                if i != j {
                    f.a[j * n + i] += gij;
                }
            }
        }
        f
    };

    let (_, mut c) = diagonalise(h);
    let mut p = match guess {
        Some(p0) => p0.clone(),
        None => density(&c), // core Hamiltonian guess
    };
    let mut energy = 0.0;
    let mut converged = false;
    let mut iterations = 0;
    let mut hist_f: Vec<Mat> = Vec::new();
    let mut hist_e: Vec<Mat> = Vec::new();
    const DIIS_SIZE: usize = 8;

    for it in 1..=200 {
        iterations = it;
        let f = fock(&p);
        let e_el: f64 = (0..n * n).map(|k| 0.5 * p.a[k] * (h.a[k] + f.a[k])).sum();
        let e_new = e_el + e_nuc;

        // DIIS error FPS - SPF in the orthogonal basis
        let fps = f.mul(&p).mul(s);
        let mut err = fps.clone();
        let spf = fps.transpose();
        for k in 0..n * n {
            err.a[k] -= spf.a[k];
        }
        let err = xt.mul(&err).mul(&x);
        let err_max = err.a.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        if (e_new - energy).abs() < 1e-10 && err_max < 1e-7 {
            energy = e_new;
            converged = true;
            break;
        }
        energy = e_new;

        hist_f.push(f.clone());
        hist_e.push(err);
        if hist_f.len() > DIIS_SIZE {
            hist_f.remove(0);
            hist_e.remove(0);
        }
        let m = hist_f.len();
        let mut f_use = f;
        if m >= 2 {
            let mut b = vec![vec![0.0; m + 1]; m + 1];
            for i in 0..m {
                for j in 0..m {
                    b[i][j] = hist_e[i]
                        .a
                        .iter()
                        .zip(&hist_e[j].a)
                        .map(|(a, b)| a * b)
                        .sum();
                }
                b[i][m] = -1.0;
                b[m][i] = -1.0;
            }
            let mut rhs = vec![0.0; m + 1];
            rhs[m] = -1.0;
            if let Some(coef) = solve(b, rhs) {
                let mut fx = Mat::zeros(n);
                for (ci, fi) in coef.iter().zip(&hist_f) {
                    for k in 0..n * n {
                        fx.a[k] += ci * fi.a[k];
                    }
                }
                f_use = fx;
            }
        }
        (_, c) = diagonalise(&f_use);
        p = density(&c);
    }

    // Final orbitals from the converged Fock matrix
    let f = fock(&p);
    let (eps, c) = diagonalise(&f);

    ScfResult {
        total_energy: energy,
        orbital_energies: eps,
        coefs: c,
        n_occupied: n_occ,
        iterations,
        converged,
    }
}

/// Convenience: complete closed-shell RHF for a list of shells.
///
/// # Arguments
/// * `shells` – all shells, with `first` numbered consecutively.
/// * `nuclei` – all nuclei.
/// * `n_electrons` – number of electrons (even).
pub fn rhf(shells: &[Shell], nuclei: &[Nucleus], n_electrons: usize) -> ScfResult {
    let basis: Vec<Basis> = shells.iter().flat_map(|s| s.basis_functions()).collect();
    let (s, h) = one_electron(&basis, nuclei);
    let mut job = EriJob::new(shells.to_vec());
    while !job.step(usize::MAX) {}
    scf(
        &s,
        &h,
        &job.g,
        nuclear_repulsion(nuclei),
        n_electrons / 2,
        None,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eri::Shell;

    #[test]
    fn eigh_small() {
        let m = Mat {
            n: 2,
            a: vec![2.0, 1.0, 1.0, 2.0],
        };
        let (v, _) = eigh(&m);
        assert!((v[0] - 1.0).abs() < 1e-12 && (v[1] - 3.0).abs() < 1e-12);
    }

    #[test]
    fn h2_sto3g_energy() {
        // Szabo & Ostlund: E = -1.1167 hartree at R = 1.4 bohr
        let e = [3.42525091, 0.62391373, 0.16885540];
        let c = [0.15432897, 0.53532814, 0.44463454];
        let mut b = Shell::new([1.4, 0.0, 0.0], 0, &e, &c);
        b.first = 1;
        let basis = [Shell::new([0.0, 0.0, 0.0], 0, &e, &c), b];
        let nuclei = [
            Nucleus {
                pos: [0.0, 0.0, 0.0],
                charge: 1.0,
            },
            Nucleus {
                pos: [1.4, 0.0, 0.0],
                charge: 1.0,
            },
        ];
        let r = rhf(&basis, &nuclei, 2);
        assert!(r.converged);
        assert!((r.total_energy + 1.1167).abs() < 1e-4, "{}", r.total_energy);
    }
}
