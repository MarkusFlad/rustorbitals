//! Electron density viewer for small molecules.
//!
//! All computation happens in Rust: Slater-type model wave functions for H2,
//! RHF/STO-3G calculations for everything else, grid sampling and ray
//! marching into an RGBA framebuffer. The browser side only copies the
//! framebuffer to a canvas and forwards input. No wasm-bindgen; the API below
//! is plain `extern "C"` so the module works with `WebAssembly.instantiate`.

// Index loops mirror the formulas (matrix and Cartesian components) more
// clearly than iterator chains in this numerical code.
#![allow(clippy::needless_range_loop)]

pub mod eri;
pub mod gaussian;
pub mod molecule;
pub mod physics;
pub mod render;
pub mod scf;
pub mod volume;

use std::sync::Mutex;

use molecule::{Builtin, Job, Species, System, WATER_ANGLE_DEG, WATER_OH_BOHR};
use physics::{atomic_density, density, overlap, sigma_orbital, Model};
use render::{Atom, Camera};
use volume::{Mode, Volume};

/// Molecule ids used by the UI.
pub const MOLECULES: [&str; 7] = ["H2", "H2O", "NH3", "CH4", "C2H4", "H2CO", "C6H6"];

/// Primitive quartets per compute step (keeps the browser responsive).
pub const STEP_BUDGET: usize = 120_000;

/// Reference magnitude (e/bohr³) for difference-density shells of the
/// Hartree-Fock molecules. Fixed, because the strong 2p reshaping right at
/// heavy nuclei would otherwise hide the bonding features.
pub const HF_DIFF_SCALE: f32 = 0.05;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Params {
    /// Index into MOLECULES
    pub molecule: usize,
    pub mode: Mode,
    /// Index of the orbital shown in orbital mode
    pub orbital: usize,
    // H2
    pub model: Model,
    pub distance: f32,
    pub zeta: f32,
    // H2O
    pub oh: f32,
    pub angle_deg: f32,
}

impl Default for Params {
    fn default() -> Self {
        let model = Model::HeitlerLondon;
        Params {
            molecule: 0,
            mode: Mode::Density,
            orbital: 0,
            model,
            distance: model.default_distance(),
            zeta: model.default_zeta(),
            oh: WATER_OH_BOHR,
            angle_deg: WATER_ANGLE_DEG,
        }
    }
}

impl Params {
    /// Hartree-Fock molecule for the current selection (None for H2).
    pub fn builtin(&self) -> Option<Builtin> {
        Some(match self.molecule {
            1 => Builtin::Water {
                oh: self.oh,
                angle_deg: self.angle_deg,
            },
            2 => Builtin::Ammonia,
            3 => Builtin::Methane,
            4 => Builtin::Ethylene,
            5 => Builtin::Formaldehyde,
            6 => Builtin::Benzene,
            _ => return None,
        })
    }
}

pub struct Viewer {
    pub params: Params,
    pub camera: Camera,
    /// Coarse grid for quick feedback while a slider is being dragged
    pub draft: bool,
    job: Option<Job>,
    system: Option<System>,
    system_gen: u64,
    volume: Option<(Params, bool, u64, Volume)>,
    width: usize,
    height: usize,
    fb: Vec<u8>,
}

impl Viewer {
    pub fn new(width: usize, height: usize) -> Self {
        Viewer {
            params: Params::default(),
            camera: Camera::default(),
            draft: false,
            job: None,
            system: None,
            system_gen: 0,
            volume: None,
            width,
            height,
            fb: vec![0; width * height * 4],
        }
    }

    /// Change the framebuffer size (e.g. when the browser window changes).
    pub fn resize(&mut self, width: usize, height: usize) {
        self.width = width.max(1);
        self.height = height.max(1);
        self.fb = vec![0; self.width * self.height * 4];
    }

    /// Switch H2 model and reset distance and zeta to its optimised values.
    pub fn set_model(&mut self, model: Model) {
        self.params.model = model;
        self.params.distance = model.default_distance();
        self.params.zeta = model.default_zeta();
    }

    /// Switch molecule; the orbital index is set to the HOMO once known.
    pub fn set_molecule(&mut self, index: usize) {
        self.params.molecule = index.min(MOLECULES.len() - 1);
        self.params.orbital = usize::MAX; // resolved to HOMO when ready
        self.reset_view();
    }

    pub fn reset_view(&mut self) {
        let r = self
            .atom_positions()
            .iter()
            .map(|(p, _)| (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt())
            .fold(0.0f32, f32::max);
        // Planar molecules (xy plane) are viewed more from above
        let planar = self.params.builtin().is_some_and(|b| b.planar_xy());
        let pitch = if planar { 0.8 } else { Camera::default().pitch };
        self.camera = Camera {
            distance: 8.5 + 2.6 * r,
            pitch,
            ..Camera::default()
        };
    }

    /// Start a calculation if the current selection has no result yet.
    fn ensure_job(&mut self) {
        let Some(kind) = self.params.builtin() else {
            return;
        };
        if self.system.as_ref().is_some_and(|s| s.kind == kind) {
            return;
        }
        if self.job.as_ref().is_some_and(|j| j.kind() == kind) {
            return;
        }
        self.system = None;
        self.job = Some(Job::new(kind));
    }

    /// Advance the pending calculation; returns progress in [0, 1].
    pub fn compute_step(&mut self, budget: usize) -> f32 {
        if self.params.builtin().is_none() {
            return 1.0;
        }
        self.ensure_job();
        if let Some(job) = self.job.as_mut() {
            match job.step(budget) {
                Some(sys) => {
                    self.system = Some(sys);
                    self.system_gen += 1;
                    self.job = None;
                }
                None => return job.progress() as f32,
            }
        }
        self.resolve_orbital();
        1.0
    }

    /// Finish any pending calculation synchronously.
    pub fn compute_all(&mut self) {
        while self.compute_step(usize::MAX) < 1.0 {}
    }

    pub fn ready(&mut self) -> bool {
        if self.params.builtin().is_none() {
            return true;
        }
        self.ensure_job();
        self.job.is_none() && self.system.is_some()
    }

    fn resolve_orbital(&mut self) {
        let homo = self.occupied_count().saturating_sub(1);
        let n = self.orbital_count().max(1);
        if self.params.orbital == usize::MAX {
            self.params.orbital = homo;
        }
        self.params.orbital = self.params.orbital.min(n - 1);
    }

    pub fn system(&self) -> Option<&System> {
        self.system
            .as_ref()
            .filter(|s| Some(s.kind) == self.params.builtin())
    }

    pub fn orbital_count(&self) -> usize {
        match self.params.molecule {
            0 => 2,
            _ => self.system().map_or(0, |s| s.orbital_count()),
        }
    }

    pub fn occupied_count(&self) -> usize {
        match self.params.molecule {
            0 => 1,
            _ => self.system().map_or(0, |s| s.scf.n_occupied),
        }
    }

    pub fn orbital_label(&self, i: usize) -> (Species, u32) {
        match self.params.molecule {
            0 => (
                if i == 0 {
                    Species::SigmaG
                } else {
                    Species::SigmaU
                },
                1,
            ),
            _ => self
                .system()
                .map_or((Species::Plain, i as u32 + 1), |s| s.labels[i]),
        }
    }

    fn atom_positions(&mut self) -> Vec<([f32; 3], u32)> {
        if self.params.builtin().is_none() {
            let h = 0.5 * self.params.distance;
            return vec![([-h, 0.0, 0.0], 1), ([h, 0.0, 0.0], 1)];
        }
        self.ensure_job();
        if let Some(s) = self.system() {
            return s.atoms.clone();
        }
        self.job
            .as_ref()
            .map(|j| j.atom_positions())
            .unwrap_or_default()
    }

    pub fn atoms(&mut self) -> Vec<Atom> {
        self.atom_positions()
            .into_iter()
            .map(|(pos, z)| match z {
                1 => Atom {
                    pos,
                    radius: 0.12,
                    color: [0.92, 0.92, 0.96],
                },
                6 => Atom {
                    pos,
                    radius: 0.2,
                    color: [0.35, 0.35, 0.38],
                },
                7 => Atom {
                    pos,
                    radius: 0.2,
                    color: [0.4, 0.5, 0.95],
                },
                8 => Atom {
                    pos,
                    radius: 0.2,
                    color: [0.95, 0.45, 0.4],
                },
                _ => Atom {
                    pos,
                    radius: 0.2,
                    color: [0.8, 0.8, 0.5],
                },
            })
            .collect()
    }

    fn diff_scale(&self, vol: &Volume) -> (f32, f32) {
        match self.params.molecule {
            0 => (vol.max_pos, vol.max_neg),
            _ => (HF_DIFF_SCALE, HF_DIFF_SCALE),
        }
    }

    /// Sampled field for the current parameters (empty while computing).
    pub fn volume(&mut self) -> &Volume {
        if !self.ready() {
            self.volume = Some((self.params, self.draft, u64::MAX, Volume::empty()));
            return &self.volume.as_ref().unwrap().3;
        }
        let (p, draft, gen) = (self.params, self.draft, self.system_gen);
        let stale = self
            .volume
            .as_ref()
            .is_none_or(|(vp, vd, vg, _)| *vp != p || *vd != draft || *vg != gen);
        if stale {
            let atoms = self.atom_positions();
            let mut lo = [f32::INFINITY; 3];
            let mut hi = [f32::NEG_INFINITY; 3];
            for (pos, _) in &atoms {
                for k in 0..3 {
                    lo[k] = lo[k].min(pos[k]);
                    hi[k] = hi[k].max(pos[k]);
                }
            }
            let mut vol = match self.system() {
                None => {
                    let s = overlap(p.zeta, p.distance);
                    let (model, zeta, r) = (p.model, p.zeta, p.distance);
                    let field: Box<dyn Fn([f32; 3]) -> f32> = match p.mode {
                        Mode::Density => Box::new(move |x| density(model, zeta, r, s, x)),
                        Mode::Difference => {
                            Box::new(move |x| density(model, zeta, r, s, x) - atomic_density(r, x))
                        }
                        Mode::Orbital => {
                            let g = p.orbital == 0;
                            Box::new(move |x| sigma_orbital(g, zeta, r, s, x))
                        }
                    };
                    Volume::build(field.as_ref(), lo, hi, draft)
                }
                Some(sys) => {
                    let orb = p.orbital.min(sys.orbital_count() - 1);
                    match p.mode {
                        Mode::Density => Volume::build(&|x| sys.density(x), lo, hi, draft),
                        Mode::Difference => Volume::build(&|x| sys.difference(x), lo, hi, draft),
                        Mode::Orbital => Volume::build(&|x| sys.orbital(orb, x), lo, hi, draft),
                    }
                }
            };
            let lvls = render::levels(p.mode, self.diff_scale(&vol));
            let pos = lvls
                .iter()
                .map(|l| l.value)
                .filter(|v| *v > 0.0)
                .fold(f32::INFINITY, f32::min);
            let neg = lvls
                .iter()
                .map(|l| -l.value)
                .filter(|v| *v > 0.0)
                .fold(f32::INFINITY, f32::min);
            vol.shrink_active_box(pos, neg);
            self.volume = Some((p, draft, gen, vol));
        }
        &self.volume.as_ref().unwrap().3
    }

    pub fn render(&mut self, block: usize) -> &[u8] {
        let atoms = self.atoms();
        let mode = self.params.mode;
        self.volume();
        let vol = &self.volume.as_ref().unwrap().3;
        let lvls = render::levels(mode, self.diff_scale(vol));
        render::render(
            vol,
            &lvls,
            &atoms,
            &self.camera,
            &mut self.fb,
            self.width,
            self.height,
            block,
        );
        &self.fb
    }
}

static VIEWER: Mutex<Option<Viewer>> = Mutex::new(None);

fn with<R>(f: impl FnOnce(&mut Viewer) -> R) -> R {
    let mut guard = VIEWER.lock().unwrap();
    f(guard.get_or_insert_with(|| Viewer::new(480, 480)))
}

// ---------------------------------------------------------------- FFI ----

#[no_mangle]
pub extern "C" fn mol_init(width: u32, height: u32) {
    *VIEWER.lock().unwrap() = Some(Viewer::new(width as usize, height as usize));
}

/// Resize the framebuffer; the next `mol_render` uses the new size.
#[no_mangle]
pub extern "C" fn mol_resize(width: u32, height: u32) {
    with(|v| v.resize(width as usize, height as usize));
}

/// Index into MOLECULES: 0 H2, 1 H2O, 2 NH3, 3 CH4, 4 C2H4, 5 H2CO, 6 C6H6
#[no_mangle]
pub extern "C" fn mol_set_molecule(index: u32) {
    with(|v| v.set_molecule(index as usize));
}

/// Advance a pending Hartree-Fock calculation; returns progress 0..1.
/// Call repeatedly (e.g. from setTimeout) until it returns 1.
#[no_mangle]
pub extern "C" fn mol_compute_step() -> f32 {
    with(|v| v.compute_step(STEP_BUDGET))
}

#[no_mangle]
pub extern "C" fn mol_ready() -> u32 {
    with(|v| v.ready() as u32)
}

/// H2 only: 0 = Heitler-London, 1 = molecular orbital
#[no_mangle]
pub extern "C" fn mol_set_model(model: u32) {
    with(|v| v.set_model(Model::from_u32(model)));
}

/// 0 = density, 1 = difference density, 2 = orbital
#[no_mangle]
pub extern "C" fn mol_set_mode(mode: u32) {
    with(|v| v.params.mode = Mode::from_u32(mode));
}

#[no_mangle]
pub extern "C" fn mol_set_orbital(index: u32) {
    with(|v| {
        let n = v.orbital_count().max(1);
        v.params.orbital = (index as usize).min(n - 1);
    });
}

#[no_mangle]
pub extern "C" fn mol_set_distance(bohr: f32) {
    with(|v| v.params.distance = bohr.clamp(0.4, 8.0));
}

#[no_mangle]
pub extern "C" fn mol_set_zeta(zeta: f32) {
    with(|v| v.params.zeta = zeta.clamp(0.5, 2.0));
}

/// H2O: O-H bond length in bohr
#[no_mangle]
pub extern "C" fn mol_set_oh(bohr: f32) {
    with(|v| v.params.oh = bohr.clamp(1.2, 3.5));
}

/// H2O: H-O-H angle in degrees
#[no_mangle]
pub extern "C" fn mol_set_angle(deg: f32) {
    with(|v| v.params.angle_deg = deg.clamp(60.0, 180.0));
}

/// 1 = use a coarse grid (while a slider moves), 0 = full resolution.
#[no_mangle]
pub extern "C" fn mol_set_draft(on: u32) {
    with(|v| v.draft = on != 0);
}

#[no_mangle]
pub extern "C" fn mol_distance() -> f32 {
    with(|v| v.params.distance)
}

#[no_mangle]
pub extern "C" fn mol_zeta() -> f32 {
    with(|v| v.params.zeta)
}

#[no_mangle]
pub extern "C" fn mol_oh() -> f32 {
    with(|v| v.params.oh)
}

#[no_mangle]
pub extern "C" fn mol_angle() -> f32 {
    with(|v| v.params.angle_deg)
}

#[no_mangle]
pub extern "C" fn mol_orbital() -> u32 {
    with(|v| v.params.orbital as u32)
}

/// H2 overlap integral S of the two 1s orbitals.
#[no_mangle]
pub extern "C" fn mol_overlap() -> f32 {
    with(|v| overlap(v.params.zeta, v.params.distance))
}

/// Check value: integral of the displayed field over the grid (electron
/// count for the density, ~0 for the difference) or of psi² in orbital mode.
#[no_mangle]
pub extern "C" fn mol_integral() -> f32 {
    with(|v| {
        if !v.ready() {
            return f32::NAN;
        }
        let orbital = v.params.mode == Mode::Orbital;
        let vol = v.volume();
        if orbital {
            vol.integral_sq
        } else {
            vol.integral
        }
    })
}

/// Number of orbitals (0 while a calculation is running).
#[no_mangle]
pub extern "C" fn mol_orbital_count() -> u32 {
    with(|v| v.orbital_count() as u32)
}

/// Label code: species * 256 + running number (species 0 a1, 1 b1, 2 b2,
/// 3 sigma_g, 4 sigma_u, 5 sigma, 6 pi, 7 none).
#[no_mangle]
pub extern "C" fn mol_orbital_label(i: u32) -> u32 {
    with(|v| {
        let (s, n) = v.orbital_label(i as usize);
        s as u32 * 256 + n
    })
}

/// Number of doubly occupied orbitals.
#[no_mangle]
pub extern "C" fn mol_occupied_count() -> u32 {
    with(|v| v.occupied_count() as u32)
}

/// Orbital energy in hartree (Hartree-Fock molecules only, else NaN).
#[no_mangle]
pub extern "C" fn mol_orbital_energy(i: u32) -> f64 {
    with(|v| {
        v.system()
            .map_or(f64::NAN, |s| s.scf.orbital_energies[i as usize])
    })
}

/// Total RHF energy in hartree (Hartree-Fock molecules only, else NaN).
#[no_mangle]
pub extern "C" fn mol_total_energy() -> f64 {
    with(|v| v.system().map_or(f64::NAN, |s| s.scf.total_energy))
}

/// Number of basis functions of the current Hartree-Fock molecule.
#[no_mangle]
pub extern "C" fn mol_basis_size() -> u32 {
    with(|v| v.system().map_or(0, |s| s.orbital_count() as u32))
}

/// Rotate by pointer movement in pixels.
#[no_mangle]
pub extern "C" fn mol_rotate(dx: f32, dy: f32) {
    with(|v| v.camera.rotate(-dx * 0.01, dy * 0.01));
}

#[no_mangle]
pub extern "C" fn mol_zoom(factor: f32) {
    with(|v| v.camera.zoom(factor));
}

#[no_mangle]
pub extern "C" fn mol_reset_view() {
    with(|v| v.reset_view());
}

/// Render a frame and return a pointer to the RGBA framebuffer in linear
/// memory. `block` = 1 for full quality, 2-4 for a fast preview.
#[no_mangle]
pub extern "C" fn mol_render(block: u32) -> *const u8 {
    with(|v| v.render(block as usize).as_ptr())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn electron_counts_and_norms() {
        let mut v = Viewer::new(8, 8);
        for model in [Model::HeitlerLondon, Model::MolecularOrbital] {
            v.set_model(model);
            assert!((v.volume().integral - 2.0).abs() < 0.02);
        }
        for (mol, electrons) in [(1, 10.0), (2, 10.0), (4, 16.0)] {
            v.set_molecule(mol);
            v.params.mode = Mode::Density;
            v.compute_all();
            let n = v.volume().integral;
            assert!((n - electrons).abs() < 0.1, "{}: {n}", MOLECULES[mol]);
            v.params.mode = Mode::Difference;
            assert!(v.volume().integral.abs() < 0.1);
            v.params.mode = Mode::Orbital;
            assert!((v.volume().integral_sq - 1.0).abs() < 0.03);
        }
    }

    #[test]
    fn benzene_labels_fit_the_code() {
        let mut v = Viewer::new(8, 8);
        v.set_molecule(6);
        v.compute_all();
        let n_pi = (0..v.orbital_count())
            .filter(|&i| v.orbital_label(i).0 == Species::Pi)
            .count();
        assert_eq!(n_pi, 6, "benzene has six pi orbitals in a minimal basis");
        let homo = v.orbital_label(v.occupied_count() - 1);
        assert_eq!(homo.0, Species::Pi);
        assert!(v.orbital_count() > 16);
    }

    #[test]
    fn resize_and_non_square_frames() {
        let mut v = Viewer::new(64, 64);
        for (w, h) in [(120, 40), (40, 120), (1, 1)] {
            v.resize(w, h);
            let fb = v.render(2);
            assert_eq!(fb.len(), w * h * 4);
            assert!(fb.chunks(4).all(|p| p[3] == 255));
        }
        // The molecule stays in view in portrait and landscape
        for (w, h) in [(160, 60), (60, 160)] {
            v.resize(w, h);
            let lit = v
                .render(1)
                .chunks(4)
                .filter(|p| p[0] as u32 + p[1] as u32 + p[2] as u32 > 150)
                .count();
            assert!(lit > w * h / 20, "{w}x{h}: {lit}");
        }
    }

    #[test]
    fn ffi_round_trip() {
        mol_init(64, 48);
        mol_set_model(1);
        assert!((mol_distance() - 1.385).abs() < 1e-6);
        mol_set_mode(1);
        mol_set_distance(2.0);
        mol_rotate(10.0, -5.0);
        mol_zoom(0.9);
        assert!(mol_integral().abs() < 0.05);
        mol_set_molecule(1);
        assert_eq!(mol_ready(), 0);
        while mol_compute_step() < 1.0 {}
        assert_eq!(mol_ready(), 1);
        assert_eq!(mol_orbital(), 4); // HOMO 1b1
        assert_eq!(mol_orbital_label(4), 256 + 1);
        assert!((mol_total_energy() + 74.96).abs() < 0.01);
        mol_set_mode(2);
        let ptr = mol_render(3);
        assert!(!ptr.is_null());
        let fb = unsafe { std::slice::from_raw_parts(ptr, 64 * 48 * 4) };
        assert!(fb.chunks(4).all(|p| p[3] == 255));
    }
}
