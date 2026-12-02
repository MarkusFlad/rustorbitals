//! Molecules from H to Ne in the STO-3G basis: built-in geometries, a
//! resumable RHF calculation and the fields (density, difference density,
//! orbitals) sampled for display.

use crate::eri::{EriJob, Shell};
use crate::gaussian::{overlap, Basis, P3};
use crate::lanes::{gauss4, F4, LANES};
use crate::scf::{nuclear_repulsion, one_electron, scf, Mat, Nucleus, ScfResult};

/// Bohr per ångström (conversion factor for geometries given in Å).
pub const ANGSTROM: f64 = 1.0 / 0.529177;
/// Experimental O–H bond length of water in bohr (0.9572 Å).
pub const WATER_OH_BOHR: f32 = 1.8088;
/// Experimental H–O–H angle of water in degrees.
pub const WATER_ANGLE_DEG: f32 = 104.52;

// --------------------------------------------------------- geometries ----

/// Built-in molecules computed with Hartree-Fock (H2 uses Slater models).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Builtin {
    /// H2O with adjustable geometry
    Water {
        /// O–H bond length in bohr
        oh: f32,
        /// H–O–H angle in degrees
        angle_deg: f32,
    },
    /// NH3
    Ammonia,
    /// CH4
    Methane,
    /// C2H4
    Ethylene,
    /// H2CO
    Formaldehyde,
    /// C6H6
    Benzene,
}

/// One atom of a geometry.
pub struct AtomSpec {
    /// Nuclear charge (element number)
    pub z: u32,
    /// Position in bohr
    pub pos: P3,
}

fn atom(z: u32, x: f64, y: f64, zc: f64) -> AtomSpec {
    AtomSpec {
        z,
        pos: [x * ANGSTROM, y * ANGSTROM, zc * ANGSTROM],
    }
}

impl Builtin {
    /// Geometry in bohr, centred at the origin (the camera orbits it). Planar molecules lie in the
    /// xy plane (so pi orbitals point up), water in the xz plane.
    pub fn atoms(self) -> Vec<AtomSpec> {
        let mut atoms = match self {
            Builtin::Water { oh, angle_deg } => {
                let (r, half) = (oh as f64, (angle_deg as f64).to_radians() / 2.0);
                vec![
                    AtomSpec {
                        z: 8,
                        pos: [0.0, 0.0, 0.0],
                    },
                    AtomSpec {
                        z: 1,
                        pos: [r * half.sin(), 0.0, -r * half.cos()],
                    },
                    AtomSpec {
                        z: 1,
                        pos: [-r * half.sin(), 0.0, -r * half.cos()],
                    },
                ]
            }
            Builtin::Ammonia => {
                // N-H 1.012 Angstrom, H-N-H 106.7 degrees, C3 axis along z
                let (r, theta) = (1.012, 106.7f64.to_radians());
                let d = 2.0 * r * (theta / 2.0).sin() / 3f64.sqrt();
                let h = (r * r - d * d).sqrt();
                let mut v = vec![atom(7, 0.0, 0.0, 0.0)];
                for k in 0..3 {
                    let phi = (90.0 + 120.0 * k as f64).to_radians();
                    v.push(atom(1, d * phi.cos(), d * phi.sin(), -h));
                }
                v
            }
            Builtin::Methane => {
                let a = 1.087 / 3f64.sqrt();
                vec![
                    atom(6, 0.0, 0.0, 0.0),
                    atom(1, a, a, a),
                    atom(1, a, -a, -a),
                    atom(1, -a, a, -a),
                    atom(1, -a, -a, a),
                ]
            }
            Builtin::Ethylene => {
                // C=C 1.339, C-H 1.086 Angstrom, H-C-H 117.6 degrees
                let (c, ch, half) = (1.339 / 2.0, 1.086, 58.8f64.to_radians());
                let (hx, hy) = (c + ch * half.cos(), ch * half.sin());
                vec![
                    atom(6, c, 0.0, 0.0),
                    atom(6, -c, 0.0, 0.0),
                    atom(1, hx, hy, 0.0),
                    atom(1, hx, -hy, 0.0),
                    atom(1, -hx, hy, 0.0),
                    atom(1, -hx, -hy, 0.0),
                ]
            }
            Builtin::Formaldehyde => {
                // C=O 1.205, C-H 1.111 Angstrom, H-C-H 116.1 degrees
                let (ch, half) = (1.111, 58.05f64.to_radians());
                vec![
                    atom(8, 1.205, 0.0, 0.0),
                    atom(6, 0.0, 0.0, 0.0),
                    atom(1, -ch * half.cos(), ch * half.sin(), 0.0),
                    atom(1, -ch * half.cos(), -ch * half.sin(), 0.0),
                ]
            }
            Builtin::Benzene => {
                // C-C 1.397, C-H 1.084 Angstrom
                let mut v = Vec::new();
                for k in 0..6 {
                    let phi = (60.0 * k as f64).to_radians();
                    v.push(atom(6, 1.397 * phi.cos(), 1.397 * phi.sin(), 0.0));
                }
                for k in 0..6 {
                    let phi = (60.0 * k as f64).to_radians();
                    v.push(atom(1, 2.481 * phi.cos(), 2.481 * phi.sin(), 0.0));
                }
                v
            }
        };
        // Centre the bounding box at the origin (camera orbits the origin)
        for a in 0..3 {
            let lo = atoms.iter().map(|x| x.pos[a]).fold(f64::INFINITY, f64::min);
            let hi = atoms
                .iter()
                .map(|x| x.pos[a])
                .fold(f64::NEG_INFINITY, f64::max);
            let c = 0.5 * (lo + hi);
            for x in &mut atoms {
                x.pos[a] -= c;
            }
        }
        atoms
    }

    /// True for the planar molecules, which lie in the xy plane.
    pub fn planar_xy(self) -> bool {
        matches!(
            self,
            Builtin::Ethylene | Builtin::Formaldehyde | Builtin::Benzene
        )
    }
}

// ------------------------------------------------------------- STO-3G ----

const C_1S: [f64; 3] = [0.15432897, 0.53532814, 0.44463454];
const C_2S: [f64; 3] = [-0.09996723, 0.39951283, 0.70011547];
const C_2P: [f64; 3] = [0.15591627, 0.60768372, 0.39195739];

/// STO-3G exponents: (1s, 2sp) per element.
fn sto3g_exponents(z: u32) -> ([f64; 3], Option<[f64; 3]>) {
    match z {
        1 => ([3.42525091, 0.62391373, 0.16885540], None),
        6 => (
            [71.6168370, 13.0450960, 3.5305122],
            Some([2.9412494, 0.6834831, 0.2222899]),
        ),
        7 => (
            [99.1061690, 18.0523120, 4.8856602],
            Some([3.7804559, 0.8784966, 0.2857144]),
        ),
        8 => (
            [130.7093200, 23.8088610, 6.4436083],
            Some([5.0331513, 1.1695961, 0.3803890]),
        ),
        _ => panic!("no STO-3G data for Z = {z}"),
    }
}

fn sto3g_shells(z: u32, c: P3) -> Vec<Shell> {
    let (e1s, esp) = sto3g_exponents(z);
    let mut v = vec![Shell::new(c, 0, &e1s, &C_1S)];
    if let Some(sp) = esp {
        v.push(Shell::new(c, 0, &sp, &C_2S));
        v.push(Shell::new(c, 1, &sp, &C_2P));
    }
    v
}

// ------------------------------------------------------------- labels ----

/// Symmetry species used in orbital labels (codes shared with the UI).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Species {
    /// a1 (C2v, totally symmetric)
    A1 = 0,
    /// b1 (C2v, antisymmetric to the molecular plane of water)
    B1 = 1,
    /// b2 (C2v, antisymmetric to the perpendicular plane)
    B2 = 2,
    /// sigma_g (H2, bonding)
    SigmaG = 3,
    /// sigma_u (H2, antibonding)
    SigmaU = 4,
    /// sigma (planar molecules, symmetric to the molecular plane)
    Sigma = 5,
    /// pi (planar molecules, antisymmetric to the molecular plane)
    Pi = 6,
    /// No symmetry label: plain running number
    Plain = 7,
}

// ------------------------------------------------------- calculation ----

/// Geometry and basis of a molecule: everything that follows from the
/// choice of molecule alone, without integrals or SCF.
struct Setup {
    kind: Builtin,
    atoms: Vec<AtomSpec>,
    shells: Vec<Shell>,
}

impl Setup {
    fn new(kind: Builtin) -> Self {
        let atoms = kind.atoms();
        let mut shells: Vec<Shell> = atoms
            .iter()
            .flat_map(|a| sto3g_shells(a.z, a.pos))
            .collect();
        let mut first = 0;
        for s in &mut shells {
            s.first = first;
            first += s.comps().len();
        }
        Setup {
            kind,
            atoms,
            shells,
        }
    }

    fn basis(&self) -> Vec<Basis> {
        self.shells
            .iter()
            .flat_map(|s| s.basis_functions())
            .collect()
    }

    fn atom_positions(&self) -> Vec<([f32; 3], u32)> {
        self.atoms.iter().map(|a| (to_f32(a.pos), a.z)).collect()
    }
}

/// Resumable RHF: integrals in chunks, then SCF.
pub struct Job {
    setup: Setup,
    eri: EriJob,
}

impl Job {
    /// Prepare the calculation (geometry, basis, integral screening).
    ///
    /// # Arguments
    /// * `kind` – molecule to compute.
    pub fn new(kind: Builtin) -> Self {
        let setup = Setup::new(kind);
        let eri = EriJob::new(setup.shells.clone());
        Job { setup, eri }
    }

    /// Molecule this job computes.
    pub fn kind(&self) -> Builtin {
        self.setup.kind
    }

    /// Fraction of the two-electron integrals done, 0..1.
    pub fn progress(&self) -> f64 {
        self.eri.progress()
    }

    /// Advance the calculation; returns the finished system once the
    /// integrals are complete (the SCF itself runs in that call).
    ///
    /// # Arguments
    /// * `budget` – about how many primitive integral quartets to compute
    ///   in this call (see [`crate::STEP_BUDGET`]).
    pub fn step(&mut self, budget: usize) -> Option<System> {
        if !self.eri.step(budget) {
            return None;
        }
        Some(System::solve(self))
    }

    /// Run to completion.
    pub fn run(mut self) -> System {
        loop {
            if let Some(s) = self.step(usize::MAX) {
                return s;
            }
        }
    }

    /// Nuclei as (position in bohr, nuclear charge Z).
    pub fn atom_positions(&self) -> Vec<([f32; 3], u32)> {
        self.setup.atom_positions()
    }
}

fn to_f32(p: P3) -> [f32; 3] {
    [p[0] as f32, p[1] as f32, p[2] as f32]
}

/// Shell data in f32 for fast grid evaluation.
struct GridShell {
    center: [f32; 3],
    l: usize,
    exps: [f32; 3],
    coefs: [f32; 3],
    first: usize,
    min_exp: f32,
    /// Same centre and exponents as the previous shell (reuse exponentials)
    shares_prev: bool,
}

/// Free-atom reference: 2 x projector on the s functions (1 x for H) plus the
/// p shell averaged over the three directions.
struct AtomRef {
    s_idx: Vec<usize>,
    s_inv: Vec<Vec<f32>>,
    s_factor: f32,
    p_idx: Vec<usize>,
    p_occ: f32,
}

/// Largest supported number of basis functions.
pub const MAX_BASIS: usize = 64;

/// A solved molecule: SCF result plus everything needed to evaluate its
/// fields on a grid.
pub struct System {
    /// The molecule
    pub kind: Builtin,
    /// Nuclei as (position in bohr, nuclear charge Z)
    pub atoms: Vec<([f32; 3], u32)>,
    /// Energies and MO coefficients
    pub scf: ScfResult,
    /// Symmetry label and running number per orbital
    pub labels: Vec<(Species, u32)>,
    n: usize,
    grid_shells: Vec<GridShell>,
    /// MO coefficients as f32, orbital-major: c[i * n + mu]
    coefs: Vec<f32>,
    refs: Vec<AtomRef>,
}

impl System {
    fn solve(job: &mut Job) -> Self {
        let setup = &job.setup;
        let basis = setup.basis();
        let nuclei: Vec<Nucleus> = setup
            .atoms
            .iter()
            .map(|a| Nucleus {
                pos: a.pos,
                charge: a.z as f64,
            })
            .collect();
        let (s, h) = one_electron(&basis, &nuclei);
        let n_el: u32 = setup.atoms.iter().map(|a| a.z).sum();
        let result = scf(
            &s,
            &h,
            &job.eri.g,
            nuclear_repulsion(&nuclei),
            n_el as usize / 2,
        );
        System::assemble(setup, result)
    }

    /// Build the evaluation data (labels, f32 shells, references) around
    /// an SCF result.
    fn assemble(setup: &Setup, result: ScfResult) -> Self {
        let basis = setup.basis();
        let n = basis.len();
        assert!(n <= MAX_BASIS);
        let labels = match setup.kind {
            Builtin::Water { .. } => classify_c2v(&result.coefs),
            k if k.planar_xy() => classify_sigma_pi(&setup.shells, &result.coefs),
            _ => (0..n).map(|i| (Species::Plain, i as u32 + 1)).collect(),
        };

        let mut grid_shells: Vec<GridShell> = Vec::new();
        for sh in &setup.shells {
            let exps = [sh.exps[0] as f32, sh.exps[1] as f32, sh.exps[2] as f32];
            let center = to_f32(sh.center);
            let shares_prev = grid_shells
                .last()
                .is_some_and(|p| p.center == center && p.exps == exps);
            grid_shells.push(GridShell {
                center,
                l: sh.l,
                exps,
                coefs: [sh.coefs[0] as f32, sh.coefs[1] as f32, sh.coefs[2] as f32],
                first: sh.first,
                min_exp: exps.iter().cloned().fold(f32::INFINITY, f32::min),
                shares_prev,
            });
        }

        let mut coefs = vec![0.0f32; n * n];
        for i in 0..n {
            for mu in 0..n {
                coefs[i * n + mu] = result.coefs.get(mu, i) as f32;
            }
        }

        // Free-atom references, grouped by atom centre
        let mut refs = Vec::new();
        let mut k = 0;
        for a in &setup.atoms {
            let mut s_idx = Vec::new();
            let mut p_idx = Vec::new();
            while k < setup.shells.len() && setup.shells[k].center == a.pos {
                let sh = &setup.shells[k];
                if sh.l == 0 {
                    s_idx.push(sh.first);
                } else {
                    p_idx.extend(sh.first..sh.first + 3);
                }
                k += 1;
            }
            let m = s_idx.len();
            let mut sm = Mat::zeros(m);
            for (i, &bi) in s_idx.iter().enumerate() {
                for (j, &bj) in s_idx.iter().enumerate() {
                    sm.set(i, j, overlap(&basis[bi], &basis[bj]));
                }
            }
            let s_inv = invert_small(&sm);
            let heavy = a.z > 2;
            refs.push(AtomRef {
                s_idx,
                s_inv,
                s_factor: if heavy { 2.0 } else { a.z as f32 },
                p_idx,
                p_occ: if heavy { (a.z as f32 - 4.0) / 3.0 } else { 0.0 },
            });
        }

        System {
            kind: setup.kind,
            atoms: setup.atom_positions(),
            scf: result,
            labels,
            n,
            grid_shells,
            coefs,
            refs,
        }
    }

    /// Number of molecular orbitals (= basis functions).
    pub fn orbital_count(&self) -> usize {
        self.n
    }

    /// Serialise the SCF result so another instance (a Web Worker) can use
    /// it without repeating the calculation: `[n, n_occupied, energy,
    /// iterations, converged, orbital energies (n), coefficients (n * n,
    /// row-major as in [`Mat`])]`.
    pub fn export(&self) -> Vec<f64> {
        let r = &self.scf;
        let mut v = vec![
            self.n as f64,
            r.n_occupied as f64,
            r.total_energy,
            r.iterations as f64,
            r.converged as u8 as f64,
        ];
        v.extend_from_slice(&r.orbital_energies);
        v.extend_from_slice(&r.coefs.a);
        v
    }

    /// Rebuild a system from [`System::export`] data; `None` if the data
    /// does not fit the molecule.
    ///
    /// # Arguments
    /// * `kind` – molecule the data belongs to.
    /// * `data` – output of [`System::export`] for the same molecule.
    pub fn import(kind: Builtin, data: &[f64]) -> Option<Self> {
        let setup = Setup::new(kind);
        let n = setup.basis().len();
        if data.len() != 5 + n + n * n || data[0] as usize != n {
            return None;
        }
        let result = ScfResult {
            n_occupied: data[1] as usize,
            total_energy: data[2],
            iterations: data[3] as usize,
            converged: data[4] != 0.0,
            orbital_energies: data[5..5 + n].to_vec(),
            coefs: Mat {
                n,
                a: data[5 + n..].to_vec(),
            },
        };
        Some(System::assemble(&setup, result))
    }

    /// Basis function values at `p` into `phi[..n]`.
    #[inline]
    fn basis_values(&self, p: [f32; 3], phi: &mut [f32; MAX_BASIS]) {
        let mut ek = [0.0f32; 3];
        let mut skip = false;
        for sh in &self.grid_shells {
            let d = [
                p[0] - sh.center[0],
                p[1] - sh.center[1],
                p[2] - sh.center[2],
            ];
            if !sh.shares_prev {
                let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
                skip = sh.min_exp * r2 > 40.0;
                if !skip {
                    for k in 0..3 {
                        let x = sh.exps[k] * r2;
                        ek[k] = if x < 40.0 { (-x).exp() } else { 0.0 };
                    }
                }
            }
            let radial = if skip {
                0.0
            } else {
                sh.coefs[0] * ek[0] + sh.coefs[1] * ek[1] + sh.coefs[2] * ek[2]
            };
            if sh.l == 0 {
                phi[sh.first] = radial;
            } else {
                phi[sh.first] = d[0] * radial;
                phi[sh.first + 1] = d[1] * radial;
                phi[sh.first + 2] = d[2] * radial;
            }
        }
    }

    #[inline]
    fn mo(&self, i: usize, phi: &[f32; MAX_BASIS]) -> f32 {
        let c = &self.coefs[i * self.n..(i + 1) * self.n];
        c.iter().zip(phi.iter()).map(|(a, b)| a * b).sum()
    }

    fn density_from(&self, phi: &[f32; MAX_BASIS]) -> f32 {
        (0..self.scf.n_occupied)
            .map(|i| {
                let psi = self.mo(i, phi);
                2.0 * psi * psi
            })
            .sum()
    }

    fn reference_from(&self, phi: &[f32; MAX_BASIS]) -> f32 {
        let mut rho = 0.0;
        for r in &self.refs {
            let mut s = 0.0;
            for (i, &bi) in r.s_idx.iter().enumerate() {
                for (j, &bj) in r.s_idx.iter().enumerate() {
                    s += phi[bi] * r.s_inv[i][j] * phi[bj];
                }
            }
            rho += r.s_factor * s;
            rho += r.p_occ * r.p_idx.iter().map(|&b| phi[b] * phi[b]).sum::<f32>();
        }
        rho
    }

    /// Basis function values at four points `(xs[l], y, z)` into
    /// `phi[..n]`, one lane per point.
    #[inline]
    fn basis_values4(&self, xs: F4, y: f32, z: f32, phi: &mut [F4; MAX_BASIS]) {
        let mut ek = [[0.0f32; LANES]; 3];
        let mut skip = false;
        for sh in &self.grid_shells {
            let mut dx = [0.0; LANES];
            for l in 0..LANES {
                dx[l] = xs[l] - sh.center[0];
            }
            let dy = y - sh.center[1];
            let dz = z - sh.center[2];
            if !sh.shares_prev {
                let mut r2 = [0.0; LANES];
                for l in 0..LANES {
                    r2[l] = dx[l] * dx[l] + dy * dy + dz * dz;
                }
                // Skip the exponentials when all four points are far away
                skip = r2.iter().all(|&v| sh.min_exp * v > 40.0);
                if !skip {
                    for k in 0..3 {
                        ek[k] = gauss4(sh.exps[k], r2);
                    }
                }
            }
            let mut radial = [0.0; LANES];
            if !skip {
                for l in 0..LANES {
                    radial[l] =
                        sh.coefs[0] * ek[0][l] + sh.coefs[1] * ek[1][l] + sh.coefs[2] * ek[2][l];
                }
            }
            if sh.l == 0 {
                phi[sh.first] = radial;
            } else {
                for l in 0..LANES {
                    phi[sh.first][l] = dx[l] * radial[l];
                    phi[sh.first + 1][l] = dy * radial[l];
                    phi[sh.first + 2][l] = dz * radial[l];
                }
            }
        }
    }

    #[inline]
    fn mo4(&self, i: usize, phi: &[F4; MAX_BASIS]) -> F4 {
        let c = &self.coefs[i * self.n..(i + 1) * self.n];
        let mut psi = [0.0; LANES];
        for (cm, p) in c.iter().zip(phi.iter()) {
            for l in 0..LANES {
                psi[l] += cm * p[l];
            }
        }
        psi
    }

    fn density4_from(&self, phi: &[F4; MAX_BASIS]) -> F4 {
        let mut rho = [0.0; LANES];
        for i in 0..self.scf.n_occupied {
            let psi = self.mo4(i, phi);
            for l in 0..LANES {
                rho[l] += 2.0 * psi[l] * psi[l];
            }
        }
        rho
    }

    fn reference4_from(&self, phi: &[F4; MAX_BASIS]) -> F4 {
        let mut rho = [0.0; LANES];
        for r in &self.refs {
            for (i, &bi) in r.s_idx.iter().enumerate() {
                for (j, &bj) in r.s_idx.iter().enumerate() {
                    let f = r.s_factor * r.s_inv[i][j];
                    for l in 0..LANES {
                        rho[l] += f * phi[bi][l] * phi[bj][l];
                    }
                }
            }
            for &b in &r.p_idx {
                for l in 0..LANES {
                    rho[l] += r.p_occ * phi[b][l] * phi[b][l];
                }
            }
        }
        rho
    }

    /// [`System::orbital`] at four points `(xs[l], y, z)`.
    ///
    /// # Arguments
    /// * `i` – orbital index, 0 = lowest energy.
    /// * `xs` – x coordinates in bohr.
    /// * `y`, `z` – shared y and z coordinates in bohr.
    pub fn orbital4(&self, i: usize, xs: F4, y: f32, z: f32) -> F4 {
        let mut phi = [[0.0f32; LANES]; MAX_BASIS];
        self.basis_values4(xs, y, z, &mut phi);
        self.mo4(i, &phi)
    }

    /// [`System::density`] at four points `(xs[l], y, z)`.
    ///
    /// # Arguments
    /// * `xs` – x coordinates in bohr.
    /// * `y`, `z` – shared y and z coordinates in bohr.
    pub fn density4(&self, xs: F4, y: f32, z: f32) -> F4 {
        let mut phi = [[0.0f32; LANES]; MAX_BASIS];
        self.basis_values4(xs, y, z, &mut phi);
        self.density4_from(&phi)
    }

    /// [`System::difference`] at four points `(xs[l], y, z)`.
    ///
    /// # Arguments
    /// * `xs` – x coordinates in bohr.
    /// * `y`, `z` – shared y and z coordinates in bohr.
    pub fn difference4(&self, xs: F4, y: f32, z: f32) -> F4 {
        let mut phi = [[0.0f32; LANES]; MAX_BASIS];
        self.basis_values4(xs, y, z, &mut phi);
        let (d, r) = (self.density4_from(&phi), self.reference4_from(&phi));
        let mut out = [0.0; LANES];
        for l in 0..LANES {
            out[l] = d[l] - r[l];
        }
        out
    }

    /// Value of molecular orbital `i`.
    ///
    /// # Arguments
    /// * `i` – orbital index, 0 = lowest energy.
    /// * `p` – position in bohr.
    pub fn orbital(&self, i: usize, p: [f32; 3]) -> f32 {
        let mut phi = [0.0f32; MAX_BASIS];
        self.basis_values(p, &mut phi);
        self.mo(i, &phi)
    }

    /// RHF density, normalised to the number of electrons.
    ///
    /// # Arguments
    /// * `p` – position in bohr.
    pub fn density(&self, p: [f32; 3]) -> f32 {
        let mut phi = [0.0f32; MAX_BASIS];
        self.basis_values(p, &mut phi);
        self.density_from(&phi)
    }

    /// Density minus spherical free atoms in the same basis.
    ///
    /// # Arguments
    /// * `p` – position in bohr.
    pub fn difference(&self, p: [f32; 3]) -> f32 {
        let mut phi = [0.0f32; MAX_BASIS];
        self.basis_values(p, &mut phi);
        self.density_from(&phi) - self.reference_from(&phi)
    }
}

fn invert_small(m: &Mat) -> Vec<Vec<f32>> {
    // Gauss-Jordan on a tiny matrix (1x1 or 2x2 here)
    let n = m.n;
    let mut a: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| m.get(i, j)).collect())
        .collect();
    let mut inv: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| (i == j) as u8 as f64).collect())
        .collect();
    for c in 0..n {
        let d = a[c][c];
        for k in 0..n {
            a[c][k] /= d;
            inv[c][k] /= d;
        }
        for r in 0..n {
            if r != c {
                let f = a[r][c];
                for k in 0..n {
                    a[r][k] -= f * a[c][k];
                    inv[r][k] -= f * inv[c][k];
                }
            }
        }
    }
    inv.into_iter()
        .map(|r| r.into_iter().map(|v| v as f32).collect())
        .collect()
}

/// C2v labels for water (basis: O 1s, 2s, 2px, 2py, 2pz, H1, H2).
fn classify_c2v(c: &Mat) -> Vec<(Species, u32)> {
    let mut counts = [0u32; 3];
    (0..c.n)
        .map(|i| {
            let g = |m| c.get(m, i);
            let h_plus = (g(5) + g(6)).powi(2) / 2.0;
            let h_minus = (g(5) - g(6)).powi(2) / 2.0;
            let a1 = g(0).powi(2) + g(1).powi(2) + g(4).powi(2) + h_plus;
            let b1 = g(3).powi(2);
            let b2 = g(2).powi(2) + h_minus;
            let sp = if b1 >= a1 && b1 >= b2 {
                Species::B1
            } else if b2 >= a1 {
                Species::B2
            } else {
                Species::A1
            };
            counts[sp as usize] += 1;
            (sp, counts[sp as usize])
        })
        .collect()
}

/// sigma / pi for molecules in the xy plane: pi orbitals are built only
/// from p_z functions (antisymmetric under the molecular plane).
fn classify_sigma_pi(shells: &[Shell], c: &Mat) -> Vec<(Species, u32)> {
    let pz: Vec<usize> = shells
        .iter()
        .filter(|s| s.l == 1)
        .map(|s| s.first + 2)
        .collect();
    let (mut ns, mut np) = (0, 0);
    (0..c.n)
        .map(|i| {
            let total: f64 = (0..c.n).map(|m| c.get(m, i).powi(2)).sum();
            let on_pz: f64 = pz.iter().map(|&m| c.get(m, i).powi(2)).sum();
            if on_pz > 0.5 * total {
                np += 1;
                (Species::Pi, np)
            } else {
                ns += 1;
                (Species::Sigma, ns)
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn energy(kind: Builtin) -> f64 {
        let s = Job::new(kind).run();
        assert!(s.scf.converged, "{kind:?} did not converge");
        s.scf.total_energy
    }

    #[test]
    fn water_matches_szabo_ostlund() {
        let e = energy(Builtin::Water {
            oh: 1.809,
            angle_deg: 104.52,
        });
        assert!((e + 74.963).abs() < 1e-3, "{e}");
    }

    #[test]
    fn literature_sto3g_energies() {
        // STO-3G reference energies near these geometries (hartree)
        for (kind, reference, tol) in [
            (Builtin::Methane, -39.727, 0.005),
            (Builtin::Ammonia, -55.455, 0.005),
            (Builtin::Ethylene, -77.074, 0.005),
            (Builtin::Formaldehyde, -112.354, 0.005),
        ] {
            let e = energy(kind);
            assert!((e - reference).abs() < tol, "{kind:?}: {e}");
        }
    }

    #[test]
    fn water_labels() {
        let s = Job::new(Builtin::Water {
            oh: WATER_OH_BOHR,
            angle_deg: WATER_ANGLE_DEG,
        })
        .run();
        let want = [
            (Species::A1, 1),
            (Species::A1, 2),
            (Species::B2, 1),
            (Species::A1, 3),
            (Species::B1, 1),
        ];
        assert_eq!(&s.labels[..5], &want);
    }

    #[test]
    fn four_lanes_match_scalar() {
        let s = Job::new(Builtin::Formaldehyde).run();
        let xs = [-2.1, -0.3, 0.05, 1.7];
        let (y, z) = (0.6, -0.25);
        let d4 = s.density4(xs, y, z);
        let f4 = s.difference4(xs, y, z);
        let o4 = s.orbital4(s.scf.n_occupied - 1, xs, y, z);
        for l in 0..4 {
            let p = [xs[l], y, z];
            let close = |a: f32, b: f32, scale: f32| (a - b).abs() <= 2e-5 * scale;
            let d = s.density(p);
            assert!(close(d4[l], d, d.max(1.0)), "density {} vs {d}", d4[l]);
            assert!(close(f4[l], s.difference(p), d.max(1.0)));
            let o = s.orbital(s.scf.n_occupied - 1, p);
            assert!(close(o4[l], o, 1.0), "orbital {} vs {o}", o4[l]);
        }
    }

    #[test]
    fn ethylene_has_one_occupied_pi() {
        let s = Job::new(Builtin::Ethylene).run();
        let occ = &s.labels[..s.scf.n_occupied];
        assert_eq!(occ.iter().filter(|l| l.0 == Species::Pi).count(), 1);
        assert_eq!(occ.last().unwrap().0, Species::Pi, "HOMO should be pi");
    }
}
