//! Molecules from H to Ne in the STO-3G basis: built-in geometries, a
//! resumable RHF calculation and the fields (density, difference density,
//! orbitals) sampled for display.

use crate::eri::{EriJob, Shell};
use crate::gaussian::{overlap, Basis, P3};
use crate::lanes::{gauss4, F4, LANES};
#[cfg(not(feature = "std"))]
#[allow(unused_imports)]
use crate::math::FloatExt;
use crate::scf::{nuclear_repulsion, one_electron, scf, Mat, Nucleus, ScfResult};
use alloc::{vec, vec::Vec};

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
    /// H2SO4
    SulfuricAcid,
    /// N2
    Nitrogen,
    /// CO2
    CarbonDioxide,
    /// C3H6
    Cyclopropane,
    /// B2H6
    Diborane,
    /// (H2O)2, hydrogen-bonded
    WaterDimer,
    /// C8H8
    Cubane,
    /// C4H4S
    Thiophene,
    /// NH2CH2COOH (conformer I)
    Glycine,
}

// Small vector helpers for building geometries (Å)
fn v_add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn v_sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn v_scale(a: P3, s: f64) -> P3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn v_unit(a: P3) -> P3 {
    v_scale(a, 1.0 / (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt())
}
/// Point at `dist` from `from` along the direction `dir` (any length).
fn v_along(from: P3, dir: P3, dist: f64) -> P3 {
    v_add(from, v_scale(v_unit(dir), dist))
}
/// In-plane (xy) unit vector at `deg` degrees.
fn v_polar(deg: f64) -> P3 {
    let r = deg.to_radians();
    [r.cos(), r.sin(), 0.0]
}
fn atom_at(z: u32, p: P3) -> AtomSpec {
    atom(z, p[0], p[1], p[2])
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
            Builtin::SulfuricAcid => {
                // Gas-phase structure (microwave, Kuczkowski et al. 1981), C2
                // symmetry about z: S=O 1.422, S-O(H) 1.574, O-H 0.97 Å,
                // O=S=O 123.3°, HO-S-OH 101.3°, S-O-H 108.5°. The S=O pair
                // lies in the xz plane, the S-OH pair in the yz plane.
                let (so, soh, oh) = (1.422, 1.574, 0.97);
                let (half_a, half_b) = (123.3f64.to_radians() / 2.0, 101.3f64.to_radians() / 2.0);
                let sin_soh = 108.5f64.to_radians().sin();
                let cos_soh = 108.5f64.to_radians().cos();
                let mut v = vec![
                    atom(16, 0.0, 0.0, 0.0),
                    atom(8, so * half_a.sin(), 0.0, so * half_a.cos()),
                    atom(8, -so * half_a.sin(), 0.0, so * half_a.cos()),
                ];
                for sign in [1.0, -1.0] {
                    // u: unit vector S -> O(H); the H leans towards +x (or -x
                    // for the C2 partner), i.e. towards one of the S=O oxygens
                    let u = [0.0, sign * half_b.sin(), -half_b.cos()];
                    let o = [soh * u[0], soh * u[1], soh * u[2]];
                    let w = [sign, 0.0, 0.0];
                    // direction O -> H at 108.5° to O -> S (= -u): w is
                    // perpendicular to u, so d = cos θ (-u) + sin θ w
                    let d = [
                        -cos_soh * u[0] + sin_soh * w[0],
                        -cos_soh * u[1] + sin_soh * w[1],
                        -cos_soh * u[2] + sin_soh * w[2],
                    ];
                    v.push(atom(8, o[0], o[1], o[2]));
                    v.push(atom(
                        1,
                        o[0] + oh * d[0],
                        o[1] + oh * d[1],
                        o[2] + oh * d[2],
                    ));
                }
                v
            }
            Builtin::Nitrogen => vec![atom(7, -0.549, 0.0, 0.0), atom(7, 0.549, 0.0, 0.0)],
            Builtin::CarbonDioxide => vec![
                atom(8, -1.160, 0.0, 0.0),
                atom(6, 0.0, 0.0, 0.0),
                atom(8, 1.160, 0.0, 0.0),
            ],
            Builtin::Cyclopropane => {
                // C-C 1.510, C-H 1.089 Å, H-C-H 115.1°; ring in the xy plane
                let (rc, ch, half) = (1.510 / 3f64.sqrt(), 1.089, 57.55f64.to_radians());
                let mut v = Vec::new();
                for k in 0..3 {
                    let e = v_polar(90.0 + 120.0 * k as f64);
                    let c = v_scale(e, rc);
                    v.push(atom_at(6, c));
                    for sz in [1.0, -1.0] {
                        let d = v_add(v_scale(e, half.cos()), [0.0, 0.0, sz * half.sin()]);
                        v.push(atom_at(1, v_along(c, d, ch)));
                    }
                }
                v
            }
            Builtin::Diborane => {
                // B-B 1.762, B-H(terminal) 1.184, B-H(bridge) 1.314 Å,
                // Ht-B-Ht 121.0°; bridging H on the z axis
                let (b, bt, bb, half): (f64, f64, f64, f64) =
                    (1.762 / 2.0, 1.184, 1.314, 60.5f64.to_radians());
                let zb = (bb * bb - b * b).sqrt();
                let mut v = vec![atom(5, b, 0.0, 0.0), atom(5, -b, 0.0, 0.0)];
                v.push(atom(1, 0.0, 0.0, zb));
                v.push(atom(1, 0.0, 0.0, -zb));
                for sx in [1.0, -1.0] {
                    for sy in [1.0, -1.0] {
                        v.push(atom(
                            1,
                            sx * (b + bt * half.cos()),
                            sy * bt * half.sin(),
                            0.0,
                        ));
                    }
                }
                v
            }
            Builtin::WaterDimer => {
                // O...O 2.976 Å, nearly linear hydrogen bond; donor in the
                // xz plane, acceptor tilted by 57° (mirror plane xz)
                let (r, half) = (0.9572, 52.26f64.to_radians());
                let o1 = [0.0, 0.0, 0.0];
                let o2 = [2.976, 0.0, 0.0];
                let hb = v_along(o1, [1.0, 0.0, 0.0], r);
                let hf = v_along(
                    o1,
                    [
                        104.52f64.to_radians().cos(),
                        0.0,
                        104.52f64.to_radians().sin(),
                    ],
                    r,
                );
                let tilt = 57f64.to_radians();
                let bis = [tilt.cos(), 0.0, -tilt.sin()];
                let mut v = vec![
                    atom_at(8, o1),
                    atom_at(1, hb),
                    atom_at(1, hf),
                    atom_at(8, o2),
                ];
                for sy in [1.0, -1.0] {
                    let d = v_add(v_scale(bis, half.cos()), [0.0, sy * half.sin(), 0.0]);
                    v.push(atom_at(1, v_along(o2, d, r)));
                }
                v
            }
            Builtin::Cubane => {
                // C-C 1.571, C-H 1.097 Å
                let (a, ch) = (1.571 / 2.0, 1.097);
                let mut v = Vec::new();
                for sx in [1.0, -1.0] {
                    for sy in [1.0, -1.0] {
                        for sz in [1.0, -1.0] {
                            let c = [sx * a, sy * a, sz * a];
                            v.push(atom_at(6, c));
                            v.push(atom_at(1, v_along(c, c, ch)));
                        }
                    }
                }
                v
            }
            Builtin::Thiophene => {
                // Microwave structure: S-C 1.714, C2=C3 1.370, C3-C4 1.423,
                // C2-H 1.078, C3-H 1.081 Å; C-S-C 92.2°, S-C=C 111.5°;
                // C2 axis along y, ring in the xy plane
                let s0 = [0.0, 0.0, 0.0];
                let c2 = v_scale(v_polar(-90.0 + 46.1), 1.714);
                // C3: turn the direction C2 -> S by 111.5° towards the ring
                let to_s = v_unit(v_sub(s0, c2));
                let ang = 111.5f64.to_radians();
                let d3 = [
                    to_s[0] * ang.cos() - to_s[1] * ang.sin(),
                    to_s[0] * ang.sin() + to_s[1] * ang.cos(),
                    0.0,
                ];
                let c3 = v_along(c2, d3, 1.370);
                let mirror = |p: P3| [-p[0], p[1], p[2]];
                // Hydrogens on the outer bisector of the ring angle
                let h_on = |c: P3, n1: P3, n2: P3, d: f64| {
                    let out = v_add(v_unit(v_sub(c, n1)), v_unit(v_sub(c, n2)));
                    v_along(c, out, d)
                };
                let h2 = h_on(c2, s0, c3, 1.078);
                let h3 = h_on(c3, c2, mirror(c3), 1.081);
                vec![
                    atom_at(16, s0),
                    atom_at(6, c2),
                    atom_at(6, mirror(c2)),
                    atom_at(6, c3),
                    atom_at(6, mirror(c3)),
                    atom_at(1, h2),
                    atom_at(1, mirror(h2)),
                    atom_at(1, h3),
                    atom_at(1, mirror(h3)),
                ]
            }
            Builtin::Glycine => {
                // Conformer I (Cs), from typical gas-phase bond lengths and
                // angles: N-Ca 1.467, Ca-C 1.526, C=O 1.205, C-O 1.355,
                // O-H 0.966, Ca-H 1.081, N-H 1.001 Å; N-Ca-C 112.1°,
                // Ca-C=O 125.1°, Ca-C-O 111.6°, C-O-H 107.0°. Heavy atoms
                // and the hydroxyl H in the xy plane; the amino H point
                // towards the carbonyl O.
                let ca = [0.0, 0.0, 0.0];
                let c = [1.526, 0.0, 0.0];
                let n = v_scale(v_polar(112.1), 1.467);
                let o1 = v_along(c, v_polar(54.9), 1.205);
                let o2 = v_along(c, v_polar(-68.4), 1.355);
                // hydroxyl H: C-O-H 107°, syn to the C=O (dihedral 0°)
                let ho = v_along(o2, v_polar(-68.4 + 180.0 - 107.0), 0.966);
                // CH2: on the outer bisector of N-Ca-C, tilted ±z
                let bis = v_unit(v_add(v_unit(v_sub(ca, n)), v_unit(v_sub(ca, c))));
                let t = 54.5f64.to_radians();
                // NH2: pyramidal (H-N-H 107°, Ca-N-H 107°), leaning towards
                // +x (the carbonyl side)
                let u = v_unit(v_sub(n, ca));
                let w = [u[1], -u[0], 0.0]; // in-plane, perpendicular to u
                let p_in = v_unit(v_add(v_scale(u, 0.34), v_scale(w, 0.60)));
                let tn = 53.5f64.to_radians();
                let mut v = vec![
                    atom_at(7, n),
                    atom_at(6, ca),
                    atom_at(6, c),
                    atom_at(8, o1),
                    atom_at(8, o2),
                    atom_at(1, ho),
                ];
                for sz in [1.0, -1.0] {
                    let d = v_add(v_scale(bis, t.cos()), [0.0, 0.0, sz * t.sin()]);
                    v.push(atom_at(1, v_along(ca, d, 1.081)));
                    let dn = v_add(v_scale(p_in, tn.cos()), [0.0, 0.0, sz * tn.sin()]);
                    v.push(atom_at(1, v_along(n, dn, 1.001)));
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
            Builtin::Ethylene | Builtin::Formaldehyde | Builtin::Benzene | Builtin::Thiophene
        )
    }

    /// True for linear molecules, which lie along the x axis.
    pub fn linear_x(self) -> bool {
        matches!(self, Builtin::Nitrogen | Builtin::CarbonDioxide)
    }

    /// Default camera elevation in radians: from above for rings and
    /// skeletons in the xy plane, almost straight down for cyclopropane so
    /// the bent bonds outside the C-C lines are visible.
    pub fn default_pitch(self) -> Option<f32> {
        match self {
            Builtin::Cyclopropane => Some(1.3),
            Builtin::Glycine => Some(0.8),
            k if k.planar_xy() => Some(0.8),
            _ => None,
        }
    }
}

// ------------------------------------------------------------- STO-3G ----

// STO-3G contraction coefficients (Basis Set Exchange, data from Gaussian09)
const C_1S: [f64; 3] = [0.1543289673, 0.5353281423, 0.4446345422];
const C_2S: [f64; 3] = [-0.09996722919, 0.3995128261, 0.7001154689];
const C_2P: [f64; 3] = [0.1559162750, 0.6076837186, 0.3919573931];
const C_3S: [f64; 3] = [-0.2196203690, 0.2255954336, 0.9003984260];
const C_3P: [f64; 3] = [0.01058760429, 0.5951670053, 0.4620010120];

/// STO-3G exponents per element: 1s, then the shared exponents of each sp
/// shell (2sp, 3sp).
fn sto3g_exponents(z: u32) -> ([f64; 3], &'static [[f64; 3]]) {
    match z {
        1 => ([3.425250914, 0.6239137298, 0.1688554040], &[]),
        6 => (
            [71.61683735, 13.04509632, 3.530512160],
            &[[2.941249355, 0.6834830964, 0.2222899159]],
        ),
        7 => (
            [99.10616896, 18.05231239, 4.885660238],
            &[[3.780455879, 0.8784966449, 0.2857143744]],
        ),
        5 => (
            [48.79111318, 8.887362172, 2.405267040],
            &[[2.236956142, 0.5198204999, 0.1690617600]],
        ),
        8 => (
            [130.7093214, 23.80886605, 6.443608313],
            &[[5.033151319, 1.169596125, 0.3803889600]],
        ),
        16 => (
            [533.1257359, 97.10951830, 26.28162542],
            &[
                [33.32975173, 7.745117521, 2.518952599],
                [2.029194274, 0.5661400518, 0.2215833792],
            ],
        ),
        _ => panic!("no STO-3G data for Z = {z}"),
    }
}

/// Shells of an atom in aufbau order: 1s, 2s, 2p, 3s, 3p.
fn sto3g_shells(z: u32, c: P3) -> Vec<Shell> {
    let (e1s, sp_shells) = sto3g_exponents(z);
    let mut v = vec![Shell::new(c, 0, &e1s, &C_1S)];
    for (k, sp) in sp_shells.iter().enumerate() {
        let (cs, cp) = if k == 0 {
            (&C_2S, &C_2P)
        } else {
            (&C_3S, &C_3P)
        };
        v.push(Shell::new(c, 0, sp, cs));
        v.push(Shell::new(c, 1, sp, cp));
    }
    v
}

/// Ground-state occupations of the shells from [`sto3g_shells`] (aufbau:
/// 2 electrons per s shell, 6 per p shell, the last shell partly filled).
fn shell_occupations(z: u32, shells: &[Shell]) -> Vec<f32> {
    let mut left = z as f32;
    shells
        .iter()
        .map(|sh| {
            let occ = left.min(if sh.l == 0 { 2.0 } else { 6.0 });
            left -= occ;
            occ
        })
        .collect()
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

/// Free-atom reference for the shells of one angular momentum on one atom.
/// The shells are orthogonalised in aufbau order (1s, 2s, 3s …) and each
/// carries its ground-state occupation, spread evenly over its Cartesian
/// components (spherical average). The result is a small density matrix:
/// rho = sum over components c and shells i, j of m[i][j] phi(i, c) phi(j, c).
struct RefBlock {
    /// First basis function of each shell
    firsts: Vec<usize>,
    /// Cartesian components per shell: 1 for s, 3 for p
    ncomp: usize,
    /// Density matrix between the shells
    m: Vec<Vec<f32>>,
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
    refs: Vec<RefBlock>,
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
        // Start from the superposition of free-atom densities
        let guess = atomic_density_matrix(&reference_blocks(setup, &basis), basis.len());
        let result = scf(
            &s,
            &h,
            &job.eri.g,
            nuclear_repulsion(&nuclei),
            n_el as usize / 2,
            Some(&guess),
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
            k if k.planar_xy() => classify_sigma_pi(&setup.shells, &result.coefs, &[2]),
            // Linear along x: pi orbitals use the p functions across the axis
            k if k.linear_x() => classify_sigma_pi(&setup.shells, &result.coefs, &[1, 2]),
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

        let refs = reference_blocks(setup, &basis);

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
            for c in 0..r.ncomp {
                for (i, &fi) in r.firsts.iter().enumerate() {
                    for (j, &fj) in r.firsts.iter().enumerate() {
                        rho += r.m[i][j] * phi[fi + c] * phi[fj + c];
                    }
                }
            }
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
            for c in 0..r.ncomp {
                for (i, &fi) in r.firsts.iter().enumerate() {
                    for (j, &fj) in r.firsts.iter().enumerate() {
                        let m = r.m[i][j];
                        for l in 0..LANES {
                            rho[l] += m * phi[fi + c][l] * phi[fj + c][l];
                        }
                    }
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

/// Free-atom reference blocks for all atoms of a molecule (see [`RefBlock`]).
fn reference_blocks(setup: &Setup, basis: &[Basis]) -> Vec<RefBlock> {
    // Per atom and angular momentum
    let mut refs = Vec::new();
    let mut k = 0;
    for a in &setup.atoms {
        let start = k;
        while k < setup.shells.len() && setup.shells[k].center == a.pos {
            k += 1;
        }
        let shells = &setup.shells[start..k];
        let occ = shell_occupations(a.z, shells);
        for l in 0..=1 {
            let idx: Vec<usize> = (0..shells.len()).filter(|&i| shells[i].l == l).collect();
            if idx.is_empty() {
                continue;
            }
            let firsts: Vec<usize> = idx.iter().map(|&i| shells[i].first).collect();
            let ncomp = if l == 0 { 1 } else { 3 };
            let mut sm = Mat::zeros(idx.len());
            for (i, &fi) in firsts.iter().enumerate() {
                for (j, &fj) in firsts.iter().enumerate() {
                    sm.set(i, j, overlap(&basis[fi], &basis[fj]));
                }
            }
            // Orthonormal shells: chi~ = L^-1 chi with S = L L^T
            let t = inverse_cholesky(&sm);
            let m = (0..idx.len())
                .map(|i| {
                    (0..idx.len())
                        .map(|j| {
                            idx.iter()
                                .enumerate()
                                .map(|(kk, &sh)| {
                                    occ[sh] as f64 / ncomp as f64 * t[kk][i] * t[kk][j]
                                })
                                .sum::<f64>() as f32
                        })
                        .collect()
                })
                .collect();
            refs.push(RefBlock { firsts, ncomp, m });
        }
    }

    refs
}

/// The free-atom references as an AO density matrix (superposition of
/// atomic densities): the starting point for the SCF.
fn atomic_density_matrix(refs: &[RefBlock], n: usize) -> Mat {
    let mut p = Mat::zeros(n);
    for r in refs {
        for c in 0..r.ncomp {
            for (i, &fi) in r.firsts.iter().enumerate() {
                for (j, &fj) in r.firsts.iter().enumerate() {
                    p.set(fi + c, fj + c, r.m[i][j] as f64);
                }
            }
        }
    }
    p
}

/// L^-1 for the Cholesky factor of a small symmetric positive definite
/// matrix (S = L L^T); its rows give orthonormal combinations in order.
fn inverse_cholesky(s: &Mat) -> Vec<Vec<f64>> {
    let n = s.n;
    let mut l = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let sum: f64 = (0..j).map(|k| l[i][k] * l[j][k]).sum();
            if i == j {
                l[i][i] = (s.get(i, i) - sum).sqrt();
            } else {
                l[i][j] = (s.get(i, j) - sum) / l[j][j];
            }
        }
    }
    // Forward substitution for the inverse of the lower triangle
    let mut inv = vec![vec![0.0f64; n]; n];
    for c in 0..n {
        for i in c..n {
            let rhs = if i == c { 1.0 } else { 0.0 };
            let sum: f64 = (c..i).map(|k| l[i][k] * inv[k][c]).sum();
            inv[i][c] = (rhs - sum) / l[i][i];
        }
    }
    inv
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

/// sigma / pi: pi orbitals are built only from the p components listed in
/// `pi_comps` (0 = x, 1 = y, 2 = z). Planar molecules in the xy plane use
/// p_z; linear molecules along x use p_y and p_z.
fn classify_sigma_pi(shells: &[Shell], c: &Mat, pi_comps: &[usize]) -> Vec<(Species, u32)> {
    let pz: Vec<usize> = shells
        .iter()
        .filter(|s| s.l == 1)
        .flat_map(|s| pi_comps.iter().map(move |&k| s.first + k))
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

    /// The sulfur basis (with its 3sp shell) on H2S at the experimental
    /// geometry (S-H 1.336 Å, 92.1°).
    #[test]
    fn hydrogen_sulfide() {
        let (r, half) = (1.336 * ANGSTROM, 92.1f64.to_radians() / 2.0);
        let mut shells = sto3g_shells(16, [0.0; 3]);
        shells.extend(sto3g_shells(1, [r * half.sin(), 0.0, -r * half.cos()]));
        shells.extend(sto3g_shells(1, [-r * half.sin(), 0.0, -r * half.cos()]));
        let mut first = 0;
        for sh in &mut shells {
            sh.first = first;
            first += sh.comps().len();
        }
        let nuclei = [
            Nucleus {
                pos: [0.0; 3],
                charge: 16.0,
            },
            Nucleus {
                pos: shells[5].center,
                charge: 1.0,
            },
            Nucleus {
                pos: shells[6].center,
                charge: 1.0,
            },
        ];
        let res = crate::scf::rhf(&shells, &nuclei, 18);
        println!("H2S STO-3G: E = {:.6}", res.total_energy);
        assert!(res.converged);
        assert!(
            (res.total_energy + 394.31).abs() < 0.01,
            "{}",
            res.total_energy
        );
    }

    #[test]
    fn sulfuric_acid_converges() {
        let s = Job::new(Builtin::SulfuricAcid).run();
        println!(
            "H2SO4 STO-3G: E = {:.6}, {} iterations, {} basis functions",
            s.scf.total_energy,
            s.scf.iterations,
            s.orbital_count()
        );
        assert!(s.scf.converged);
        assert_eq!(s.scf.n_occupied, 25);
        assert_eq!(s.orbital_count(), 31);
    }

    #[test]
    fn new_molecules_converge_with_expected_pi_counts() {
        // (molecule, electrons, occupied pi orbitals or None if unlabelled)
        for (kind, electrons, pi) in [
            (Builtin::Nitrogen, 14, Some(2)),
            (Builtin::CarbonDioxide, 22, Some(4)),
            (Builtin::Cyclopropane, 24, None),
            (Builtin::Diborane, 16, None),
            (Builtin::WaterDimer, 20, None),
            (Builtin::Cubane, 56, None),
            // 3 valence pi (aromatic sextet) plus the S 2p_z core orbital
            (Builtin::Thiophene, 44, Some(4)),
            (Builtin::Glycine, 40, None),
        ] {
            let s = Job::new(kind).run();
            println!(
                "{kind:?}: E = {:.6} Eh, {} basis functions, {} iterations",
                s.scf.total_energy,
                s.orbital_count(),
                s.scf.iterations
            );
            assert!(s.scf.converged, "{kind:?}");
            assert_eq!(s.scf.n_occupied * 2, electrons, "{kind:?}");
            if let Some(n_pi) = pi {
                let occ = &s.labels[..s.scf.n_occupied];
                assert_eq!(
                    occ.iter().filter(|l| l.0 == Species::Pi).count(),
                    n_pi,
                    "{kind:?}"
                );
            }
        }
    }

    /// STO-3G overbinds hydrogen bonds, but the dimer must be bound.
    #[test]
    fn water_dimer_is_bound() {
        let dimer = Job::new(Builtin::WaterDimer).run().scf.total_energy;
        let mono = Job::new(Builtin::Water {
            oh: 0.9572 * ANGSTROM as f32,
            angle_deg: 104.52,
        })
        .run()
        .scf
        .total_energy;
        let kcal = (dimer - 2.0 * mono) * 627.5095;
        println!("water dimer binding energy: {kcal:.2} kcal/mol");
        assert!(kcal < -2.0 && kcal > -12.0, "{kcal}");
    }

    #[test]
    fn ethylene_has_one_occupied_pi() {
        let s = Job::new(Builtin::Ethylene).run();
        let occ = &s.labels[..s.scf.n_occupied];
        assert_eq!(occ.iter().filter(|l| l.0 == Species::Pi).count(), 1);
        assert_eq!(occ.last().unwrap().0, Species::Pi, "HOMO should be pi");
    }
}
