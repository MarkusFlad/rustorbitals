//! Electron density viewer for small molecules.
//!
//! All computation happens in Rust: Slater-type model wave functions for H2,
//! RHF/STO-3G calculations for everything else, grid sampling and ray
//! marching into an RGBA framebuffer. The browser side only copies the
//! framebuffer to a canvas and forwards input. No wasm-bindgen; the API below
//! is plain `extern "C"` so the module works with `WebAssembly.instantiate`.

#![cfg_attr(not(feature = "std"), no_std)]
// Index loops mirror the formulas (matrix and Cartesian components) more
// clearly than iterator chains in this numerical code.
#![allow(clippy::needless_range_loop)]
#![warn(missing_docs)]

extern crate alloc;

pub mod eri;
pub mod gaussian;
pub mod lanes;
pub mod math;
pub mod molecule;
pub mod physics;
pub mod render;
pub mod scf;
pub mod volume;

use alloc::{vec, vec::Vec};
#[cfg(not(feature = "std"))]
#[allow(unused_imports)]
use math::FloatExt;

use molecule::{Builtin, Job, Species, System, WATER_ANGLE_DEG, WATER_OH_BOHR};
use physics::{atomic_density4, density4, overlap, sigma_orbital4, Model};
use render::{Atom, Camera};
use volume::{Grid, GridLimits, Mode, Volume};

/// Molecule ids used by the UI.
pub const MOLECULES: [&str; 16] = [
    "H2", "H2O", "NH3", "CH4", "C2H4", "H2CO", "C6H6", "H2SO4", "N2", "CO2", "C3H6", "B2H6",
    "(H2O)2", "C8H8", "C4H4S", "Glycine",
];

/// Primitive quartets per compute step (keeps the browser responsive).
pub const STEP_BUDGET: usize = 120_000;

/// Reference magnitude (e/bohr³) for difference-density shells of the
/// Hartree-Fock molecules. Fixed, because the strong 2p reshaping right at
/// heavy nuclei would otherwise hide the bonding features.
pub const HF_DIFF_SCALE: f32 = 0.05;

/// What is shown: molecule, field and the adjustable parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Params {
    /// Index into [`MOLECULES`]
    pub molecule: usize,
    /// Field shown (density, difference density, orbital)
    pub mode: Mode,
    /// Index of the orbital shown in orbital mode (`usize::MAX` = HOMO once known)
    pub orbital: usize,
    /// H2: model wave function
    pub model: Model,
    /// H2: internuclear distance in bohr
    pub distance: f32,
    /// H2: orbital exponent
    pub zeta: f32,
    /// H2O: O–H bond length in bohr
    pub oh: f32,
    /// H2O: H–O–H angle in degrees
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
            7 => Builtin::SulfuricAcid,
            8 => Builtin::Nitrogen,
            9 => Builtin::CarbonDioxide,
            10 => Builtin::Cyclopropane,
            11 => Builtin::Diborane,
            12 => Builtin::WaterDimer,
            13 => Builtin::Cubane,
            14 => Builtin::Thiophene,
            15 => Builtin::Glycine,
            _ => return None,
        })
    }
}

/// Drawing style of a nucleus: sphere radius in bohr and RGB colour (0..1),
/// loosely following the usual CPK colours (carbon grey, nitrogen blue,
/// oxygen red, sulfur yellow).
///
/// # Arguments
/// * `z` – nuclear charge (element number).
pub fn element_style(z: u32) -> (f32, [f32; 3]) {
    match z {
        1 => (0.12, [0.92, 0.92, 0.96]),
        5 => (0.2, [1.0, 0.65, 0.6]),
        6 => (0.2, [0.35, 0.35, 0.38]),
        7 => (0.2, [0.4, 0.5, 0.95]),
        8 => (0.2, [0.95, 0.45, 0.4]),
        16 => (0.24, [0.95, 0.85, 0.3]),
        _ => (0.2, [0.8, 0.8, 0.5]),
    }
}

/// Number of values in [`Viewer::export_state`].
pub const STATE_LEN: usize = 14;

/// Complete viewer: parameters, camera, pending or finished calculation,
/// cached volume and framebuffer.
pub struct Viewer {
    /// Molecule, field and model parameters
    pub params: Params,
    /// Camera around the molecule
    pub camera: Camera,
    /// Coarse grid for quick feedback while a slider is being dragged
    pub draft: bool,
    /// Grid resolution normally and in draft mode (lower on slow machines)
    pub grid_limits: (GridLimits, GridLimits),
    /// Height of a pixel divided by its width on the screen (1.2 for VGA
    /// mode 13h, which shows 320 x 200 pixels on a 4:3 monitor)
    pub pixel_aspect: f32,
    job: Option<Job>,
    system: Option<System>,
    system_gen: u64,
    volume: Option<(Params, GridLimits, u64, Volume)>,
    width: usize,
    height: usize,
    fb: Vec<u8>,
    /// Exchange buffers for the FFI (state, SCF result, volume layers)
    #[cfg_attr(not(feature = "std"), allow(dead_code))]
    f64_buf: Vec<f64>,
    #[cfg_attr(not(feature = "std"), allow(dead_code))]
    f32_buf: Vec<f32>,
}

impl Viewer {
    /// New viewer showing H2 (Heitler-London) at its equilibrium geometry.
    ///
    /// # Arguments
    /// * `width`, `height` – framebuffer size in pixels.
    pub fn new(width: usize, height: usize) -> Self {
        Viewer {
            params: Params::default(),
            camera: Camera::default(),
            draft: false,
            grid_limits: (GridLimits::FULL, GridLimits::DRAFT),
            pixel_aspect: 1.0,
            job: None,
            system: None,
            system_gen: 0,
            volume: None,
            width,
            height,
            fb: vec![0; width * height * 4],
            f64_buf: Vec::new(),
            f32_buf: Vec::new(),
        }
    }

    /// Change the framebuffer size (e.g. when the browser window changes).
    ///
    /// # Arguments
    /// * `width`, `height` – new size in pixels (at least 1).
    pub fn resize(&mut self, width: usize, height: usize) {
        self.width = width.max(1);
        self.height = height.max(1);
        self.fb = vec![0; self.width * self.height * 4];
    }

    /// Switch H2 model and reset distance and zeta to its optimised values.
    ///
    /// # Arguments
    /// * `model` – Heitler-London or molecular orbital.
    pub fn set_model(&mut self, model: Model) {
        self.params.model = model;
        self.params.distance = model.default_distance();
        self.params.zeta = model.default_zeta();
    }

    /// Switch molecule; the orbital index is set to the HOMO once known and
    /// the camera is reset to fit the molecule.
    ///
    /// # Arguments
    /// * `index` – index into [`MOLECULES`].
    pub fn set_molecule(&mut self, index: usize) {
        self.params.molecule = index.min(MOLECULES.len() - 1);
        self.params.orbital = usize::MAX; // resolved to HOMO when ready
        self.reset_view();
    }

    /// Camera distance and angle that fit the current molecule.
    pub fn reset_view(&mut self) {
        let r = self
            .atom_positions()
            .iter()
            .map(|(p, _)| (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt())
            .fold(0.0f32, f32::max);
        // Planar molecules and rings in the xy plane are viewed more from above
        let pitch = self
            .params
            .builtin()
            .and_then(|b| b.default_pitch())
            .unwrap_or(Camera::default().pitch);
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
    ///
    /// # Arguments
    /// * `budget` – about how many primitive integral quartets to compute
    ///   (see [`STEP_BUDGET`]).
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

    /// True if everything needed for drawing is available (always for H2,
    /// after the SCF for the other molecules).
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

    /// Solved Hartree-Fock system of the current molecule, if available.
    pub fn system(&self) -> Option<&System> {
        self.system
            .as_ref()
            .filter(|s| Some(s.kind) == self.params.builtin())
    }

    /// Number of orbitals that can be shown (0 while computing).
    pub fn orbital_count(&self) -> usize {
        match self.params.molecule {
            0 => 2,
            _ => self.system().map_or(0, |s| s.orbital_count()),
        }
    }

    /// Number of doubly occupied orbitals (0 while computing).
    pub fn occupied_count(&self) -> usize {
        match self.params.molecule {
            0 => 1,
            _ => self.system().map_or(0, |s| s.scf.n_occupied),
        }
    }

    /// Symmetry species and running number of an orbital.
    ///
    /// # Arguments
    /// * `i` – orbital index, 0 = lowest energy.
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

    /// Nuclei of the current molecule as (position in bohr, nuclear charge
    /// Z); available while the calculation is still running.
    pub fn atom_positions(&mut self) -> Vec<([f32; 3], u32)> {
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

    /// Nuclei with radius and colour for drawing.
    pub fn atoms(&mut self) -> Vec<Atom> {
        self.atom_positions()
            .into_iter()
            .map(|(pos, z)| {
                let (radius, color) = element_style(z);
                Atom { pos, radius, color }
            })
            .collect()
    }

    fn diff_scale(&self, vol: &Volume) -> (f32, f32) {
        match self.params.molecule {
            0 => (vol.max_pos, vol.max_neg),
            _ => (HF_DIFF_SCALE, HF_DIFF_SCALE),
        }
    }

    /// Bounding box of the nuclei (lower and upper corner in bohr).
    fn bounds(&mut self) -> ([f32; 3], [f32; 3]) {
        let mut lo = [f32::INFINITY; 3];
        let mut hi = [f32::NEG_INFINITY; 3];
        for (pos, _) in self.atom_positions() {
            for k in 0..3 {
                lo[k] = lo[k].min(pos[k]);
                hi[k] = hi[k].max(pos[k]);
            }
        }
        (lo, hi)
    }

    /// Run `f` with the (four-lane) scalar field for the current parameters.
    fn with_field<R>(&self, f: impl FnOnce(volume::Field4) -> R) -> R {
        let p = self.params;
        match self.system() {
            None => {
                let s = overlap(p.zeta, p.distance);
                let (model, zeta, r) = (p.model, p.zeta, p.distance);
                match p.mode {
                    Mode::Density => f(&|xs, y, z| density4(model, zeta, r, s, xs, y, z)),
                    Mode::Difference => f(&|xs, y, z| {
                        let d = density4(model, zeta, r, s, xs, y, z);
                        let a = atomic_density4(r, xs, y, z);
                        [d[0] - a[0], d[1] - a[1], d[2] - a[2], d[3] - a[3]]
                    }),
                    Mode::Orbital => {
                        let g = p.orbital == 0;
                        f(&|xs, y, z| sigma_orbital4(g, zeta, r, s, xs, y, z))
                    }
                }
            }
            Some(sys) => {
                let orb = p.orbital.min(sys.orbital_count() - 1);
                match p.mode {
                    Mode::Density => f(&|xs, y, z| sys.density4(xs, y, z)),
                    Mode::Difference => f(&|xs, y, z| sys.difference4(xs, y, z)),
                    Mode::Orbital => f(&|xs, y, z| sys.orbital4(orb, xs, y, z)),
                }
            }
        }
    }

    /// Sampling grid for the current parameters; `None` while a
    /// calculation is still running.
    pub fn volume_grid(&mut self) -> Option<Grid> {
        if !self.ready() {
            return None;
        }
        let (lo, hi) = self.bounds();
        Some(Grid::new(lo, hi, self.active_limits()))
    }

    /// Sample the z layers `k0..k1` of the current field (a share of the
    /// volume for one worker). Empty while a calculation is running.
    ///
    /// # Arguments
    /// * `k0`, `k1` – half-open range of z layers of [`Viewer::volume_grid`].
    pub fn compute_layers(&mut self, k0: usize, k1: usize) -> Vec<f32> {
        let Some(grid) = self.volume_grid() else {
            return Vec::new();
        };
        let mut out = Vec::with_capacity(grid.layer_len() * k1.saturating_sub(k0));
        self.with_field(|field| grid.fill_layers(field, k0, k1, &mut out));
        out
    }

    /// Grid limits in effect (draft or full).
    fn active_limits(&self) -> GridLimits {
        if self.draft {
            self.grid_limits.1
        } else {
            self.grid_limits.0
        }
    }

    /// True if the cached volume belongs to the current parameters.
    pub fn volume_current(&self) -> bool {
        let (p, lim, gen) = (self.params, self.active_limits(), self.system_gen);
        self.volume
            .as_ref()
            .is_some_and(|(vp, vl, vg, _)| *vp == p && *vl == lim && *vg == gen)
    }

    /// Install a volume assembled from layers (e.g. computed by workers)
    /// for the current parameters. Returns false if the size does not match
    /// the grid or a calculation is still running.
    ///
    /// # Arguments
    /// * `data` – all values of [`Viewer::volume_grid`] in layer order.
    pub fn set_volume_data(&mut self, data: Vec<f32>) -> bool {
        let Some(grid) = self.volume_grid() else {
            return false;
        };
        if data.len() != grid.len() {
            return false;
        }
        let mut vol = Volume::from_data(&grid, data);
        let lvls = render::levels(self.params.mode, self.diff_scale(&vol));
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
        self.volume = Some((self.params, self.active_limits(), self.system_gen, vol));
        true
    }

    /// Sampled field for the current parameters, built on demand (empty
    /// while a calculation is running).
    pub fn volume(&mut self) -> &Volume {
        if !self.ready() {
            self.volume = Some((self.params, self.active_limits(), u64::MAX, Volume::empty()));
        } else if !self.volume_current() {
            let grid = self.volume_grid().expect("ready");
            let data = self.compute_layers(0, grid.n[2]);
            self.set_volume_data(data);
        }
        &self.volume.as_ref().unwrap().3
    }

    /// Render the whole frame; returns the RGBA framebuffer.
    ///
    /// # Arguments
    /// * `block` – one ray per `block × block` pixels (1 = full quality).
    pub fn render(&mut self, block: usize) -> &[u8] {
        self.render_rows(block, 0, self.height)
    }

    /// Render only the rows `y0..y1` into the framebuffer (one band of a
    /// frame shared between workers); returns the whole framebuffer.
    ///
    /// # Arguments
    /// * `block` – one ray per `block × block` pixels (1 = full quality).
    /// * `y0`, `y1` – half-open range of rows; `y0` should be a multiple of
    ///   `block` so bands fit together.
    pub fn render_rows(&mut self, block: usize, y0: usize, y1: usize) -> &[u8] {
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
            (y0, y1),
            self.pixel_aspect,
        );
        &self.fb
    }

    /// Everything a second instance needs to draw the same picture apart
    /// from the SCF result: parameters, camera and frame size
    /// ([`STATE_LEN`] numbers).
    pub fn export_state(&self) -> [f64; STATE_LEN] {
        let p = &self.params;
        let orbital = if p.orbital == usize::MAX {
            -1.0
        } else {
            p.orbital as f64
        };
        [
            p.molecule as f64,
            p.mode.to_u32() as f64,
            orbital,
            p.model.to_u32() as f64,
            p.distance as f64,
            p.zeta as f64,
            p.oh as f64,
            p.angle_deg as f64,
            self.draft as u8 as f64,
            self.camera.yaw as f64,
            self.camera.pitch as f64,
            self.camera.distance as f64,
            self.width as f64,
            self.height as f64,
        ]
    }

    /// Take over the state of another instance (see [`Viewer::export_state`]).
    ///
    /// # Arguments
    /// * `s` – output of [`Viewer::export_state`].
    pub fn import_state(&mut self, s: &[f64; STATE_LEN]) {
        self.params = Params {
            molecule: (s[0] as usize).min(MOLECULES.len() - 1),
            mode: Mode::from_u32(s[1] as u32),
            orbital: if s[2] < 0.0 {
                usize::MAX
            } else {
                s[2] as usize
            },
            model: Model::from_u32(s[3] as u32),
            distance: s[4] as f32,
            zeta: s[5] as f32,
            oh: s[6] as f32,
            angle_deg: s[7] as f32,
        };
        self.draft = s[8] != 0.0;
        self.camera = Camera {
            yaw: s[9] as f32,
            pitch: s[10] as f32,
            distance: s[11] as f32,
        };
        let (w, h) = (s[12] as usize, s[13] as usize);
        if (w, h) != (self.width, self.height) {
            self.resize(w, h);
        }
    }

    /// SCF result of the current molecule for another instance (see
    /// [`System::export`]); `None` for H2 or while computing.
    pub fn export_system(&self) -> Option<Vec<f64>> {
        self.system().map(|s| s.export())
    }

    /// Use an SCF result computed by another instance for the current
    /// molecule instead of computing it here. Returns false if it does not
    /// fit.
    ///
    /// # Arguments
    /// * `data` – output of [`Viewer::export_system`] for the same molecule.
    pub fn import_system(&mut self, data: &[f64]) -> bool {
        let Some(kind) = self.params.builtin() else {
            return false;
        };
        match System::import(kind, data) {
            Some(sys) => {
                self.system = Some(sys);
                self.job = None;
                self.system_gen += 1;
                self.resolve_orbital();
                true
            }
            None => false,
        }
    }
}

// The FFI for the browser keeps one viewer in a global; it needs `std`
// (Mutex). Without `std` (DOS) the program uses `Viewer` directly.
#[cfg(feature = "std")]
pub use ffi::*;

#[cfg(feature = "std")]
mod ffi {
    use super::*;
    use std::sync::Mutex;

    static VIEWER: Mutex<Option<Viewer>> = Mutex::new(None);

    fn with<R>(f: impl FnOnce(&mut Viewer) -> R) -> R {
        let mut guard = VIEWER.lock().unwrap();
        f(guard.get_or_insert_with(|| Viewer::new(480, 480)))
    }

    // ---------------------------------------------------------------- FFI ----

    /// Create (or recreate) the viewer.
    ///
    /// # Arguments
    /// * `width`, `height` – framebuffer size in pixels.
    #[no_mangle]
    pub extern "C" fn mol_init(width: u32, height: u32) {
        *VIEWER.lock().unwrap() = Some(Viewer::new(width as usize, height as usize));
    }

    /// Resize the framebuffer; the next `mol_render` uses the new size.
    ///
    /// # Arguments
    /// * `width`, `height` – new size in pixels.
    #[no_mangle]
    pub extern "C" fn mol_resize(width: u32, height: u32) {
        with(|v| v.resize(width as usize, height as usize));
    }

    /// Select the molecule; for all but H2 a Hartree-Fock calculation starts
    /// (advance it with `mol_compute_step`).
    ///
    /// # Arguments
    /// * `index` – into [`MOLECULES`]: 0 H2, 1 H2O, 2 NH3, 3 CH4, 4 C2H4,
    ///   5 H2CO, 6 C6H6, 7 H2SO4, 8 N2, 9 CO2, 10 C3H6, 11 B2H6, 12 (H2O)2,
    ///   13 C8H8, 14 C4H4S, 15 glycine.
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

    /// 1 if the current molecule can be drawn, 0 while a calculation runs.
    #[no_mangle]
    pub extern "C" fn mol_ready() -> u32 {
        with(|v| v.ready() as u32)
    }

    /// Choose the H2 model; resets distance and exponent to its optimum.
    ///
    /// # Arguments
    /// * `model` – 0 = Heitler-London, 1 = molecular orbital.
    #[no_mangle]
    pub extern "C" fn mol_set_model(model: u32) {
        with(|v| v.set_model(Model::from_u32(model)));
    }

    /// Choose the field shown.
    ///
    /// # Arguments
    /// * `mode` – 0 = density, 1 = difference density, 2 = orbital.
    #[no_mangle]
    pub extern "C" fn mol_set_mode(mode: u32) {
        with(|v| v.params.mode = Mode::from_u32(mode));
    }

    /// Choose the orbital shown in orbital mode.
    ///
    /// # Arguments
    /// * `index` – orbital index, 0 = lowest energy; clamped to the count.
    #[no_mangle]
    pub extern "C" fn mol_set_orbital(index: u32) {
        with(|v| {
            let n = v.orbital_count().max(1);
            v.params.orbital = (index as usize).min(n - 1);
        });
    }

    /// H2: set the internuclear distance.
    ///
    /// # Arguments
    /// * `bohr` – distance in bohr, clamped to 0.4..8.
    #[no_mangle]
    pub extern "C" fn mol_set_distance(bohr: f32) {
        with(|v| v.params.distance = bohr.clamp(0.4, 8.0));
    }

    /// H2: set the orbital exponent.
    ///
    /// # Arguments
    /// * `zeta` – exponent ζ, clamped to 0.5..2.
    #[no_mangle]
    pub extern "C" fn mol_set_zeta(zeta: f32) {
        with(|v| v.params.zeta = zeta.clamp(0.5, 2.0));
    }

    /// H2O: set the O–H bond length (starts a new, fast calculation).
    ///
    /// # Arguments
    /// * `bohr` – bond length in bohr, clamped to 1.2..3.5.
    #[no_mangle]
    pub extern "C" fn mol_set_oh(bohr: f32) {
        with(|v| v.params.oh = bohr.clamp(1.2, 3.5));
    }

    /// H2O: set the H–O–H angle (starts a new, fast calculation).
    ///
    /// # Arguments
    /// * `deg` – angle in degrees, clamped to 60..180.
    #[no_mangle]
    pub extern "C" fn mol_set_angle(deg: f32) {
        with(|v| v.params.angle_deg = deg.clamp(60.0, 180.0));
    }

    /// Switch between the coarse draft grid and the full grid.
    ///
    /// # Arguments
    /// * `on` – 1 = coarse grid (while a slider moves), 0 = full resolution.
    #[no_mangle]
    pub extern "C" fn mol_set_draft(on: u32) {
        with(|v| v.draft = on != 0);
    }

    /// H2: internuclear distance in bohr.
    #[no_mangle]
    pub extern "C" fn mol_distance() -> f32 {
        with(|v| v.params.distance)
    }

    /// H2: orbital exponent.
    #[no_mangle]
    pub extern "C" fn mol_zeta() -> f32 {
        with(|v| v.params.zeta)
    }

    /// H2O: O–H bond length in bohr.
    #[no_mangle]
    pub extern "C" fn mol_oh() -> f32 {
        with(|v| v.params.oh)
    }

    /// H2O: H–O–H angle in degrees.
    #[no_mangle]
    pub extern "C" fn mol_angle() -> f32 {
        with(|v| v.params.angle_deg)
    }

    /// Index of the orbital shown in orbital mode.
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
    /// Builds the volume if it is not current (see `mol_volume_current`).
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
    ///
    /// # Arguments
    /// * `i` – orbital index, 0 = lowest energy.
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
    ///
    /// # Arguments
    /// * `i` – orbital index, 0 = lowest energy.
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

    /// Number of nuclei of the current molecule (also while computing).
    #[no_mangle]
    pub extern "C" fn mol_atom_count() -> u32 {
        with(|v| v.atom_positions().len() as u32)
    }

    /// Nuclear charge (element number) of a nucleus of the current molecule.
    ///
    /// # Arguments
    /// * `i` – index of the nucleus, below `mol_atom_count()`.
    #[no_mangle]
    pub extern "C" fn mol_atom_z(i: u32) -> u32 {
        with(|v| v.atom_positions().get(i as usize).map_or(0, |a| a.1))
    }

    /// Colour in which nuclei of an element are drawn, as 0xRRGGBB.
    ///
    /// # Arguments
    /// * `z` – nuclear charge (element number).
    #[no_mangle]
    pub extern "C" fn mol_element_color(z: u32) -> u32 {
        let c = element_style(z).1;
        c.iter().fold(0u32, |acc, &v| {
            (acc << 8) | (v.clamp(0.0, 1.0) * 255.0).round() as u32
        })
    }

    /// Rotate the camera by a pointer movement.
    ///
    /// # Arguments
    /// * `dx`, `dy` – pointer movement in pixels (0.01 rad per pixel).
    #[no_mangle]
    pub extern "C" fn mol_rotate(dx: f32, dy: f32) {
        with(|v| v.camera.rotate(-dx * 0.01, dy * 0.01));
    }

    /// Zoom the camera.
    ///
    /// # Arguments
    /// * `factor` – multiplies the camera distance (< 1 zooms in).
    #[no_mangle]
    pub extern "C" fn mol_zoom(factor: f32) {
        with(|v| v.camera.zoom(factor));
    }

    /// Reset the camera to fit the molecule.
    #[no_mangle]
    pub extern "C" fn mol_reset_view() {
        with(|v| v.reset_view());
    }

    /// Render a frame and return a pointer to the RGBA framebuffer in linear
    /// memory (`width * height * 4` bytes).
    ///
    /// # Arguments
    /// * `block` – one ray per `block × block` pixels: 1 = full quality, 2–3
    ///   for fast previews while dragging.
    #[no_mangle]
    pub extern "C" fn mol_render(block: u32) -> *const u8 {
        with(|v| v.render(block as usize).as_ptr())
    }

    // ------------------------------------------------ sharing between workers ----
    //
    // The browser can split a frame between several instances of this module
    // (Web Workers). Each instance stays single-threaded; the page copies the
    // state, the SCF result and the volume between them. Pointers returned below
    // stay valid until the next call that touches the same buffer.

    /// Render the rows `y0..y1` and return a pointer to the whole RGBA
    /// framebuffer; only those rows are updated.
    ///
    /// # Arguments
    /// * `block` – one ray per `block × block` pixels (1 = full quality).
    /// * `y0`, `y1` – half-open range of rows; `y0` a multiple of `block`.
    #[no_mangle]
    pub extern "C" fn mol_render_rows(block: u32, y0: u32, y1: u32) -> *const u8 {
        with(|v| {
            v.render_rows(block as usize, y0 as usize, y1 as usize)
                .as_ptr()
        })
    }

    /// Number of values in the state vector (see `mol_state_export`).
    #[no_mangle]
    pub extern "C" fn mol_state_len() -> u32 {
        STATE_LEN as u32
    }

    /// Write the state (parameters, camera, frame size) to the f64 exchange
    /// buffer; read it via `mol_f64_buffer`. Returns the number of values.
    #[no_mangle]
    pub extern "C" fn mol_state_export() -> u32 {
        with(|v| {
            v.f64_buf = v.export_state().to_vec();
            STATE_LEN as u32
        })
    }

    /// Apply a state written to the f64 exchange buffer (`mol_f64_reserve`
    /// with `mol_state_len()` values). Returns 1 on success.
    #[no_mangle]
    pub extern "C" fn mol_state_import() -> u32 {
        with(|v| match <[f64; STATE_LEN]>::try_from(&v.f64_buf[..]) {
            Ok(state) => {
                v.import_state(&state);
                1
            }
            Err(_) => 0,
        })
    }

    /// Write the SCF result of the current molecule to the f64 exchange buffer.
    /// Returns the number of values, 0 for H2 or while computing.
    #[no_mangle]
    pub extern "C" fn mol_system_export() -> u32 {
        with(|v| {
            v.f64_buf = v.export_system().unwrap_or_default();
            v.f64_buf.len() as u32
        })
    }

    /// Use the SCF result written to the f64 exchange buffer for the current
    /// molecule. Returns 1 on success, 0 if it does not fit.
    #[no_mangle]
    pub extern "C" fn mol_system_import() -> u32 {
        with(|v| {
            let data = core::mem::take(&mut v.f64_buf);
            v.import_system(&data) as u32
        })
    }

    /// Resize the f64 exchange buffer and return a pointer for writing into it.
    ///
    /// # Arguments
    /// * `len` – number of f64 values the caller will write.
    #[no_mangle]
    pub extern "C" fn mol_f64_reserve(len: u32) -> *mut f64 {
        with(|v| {
            v.f64_buf = vec![0.0; len as usize];
            v.f64_buf.as_mut_ptr()
        })
    }

    /// Pointer to the f64 exchange buffer (after `mol_state_export` or
    /// `mol_system_export`).
    #[no_mangle]
    pub extern "C" fn mol_f64_buffer() -> *const f64 {
        with(|v| v.f64_buf.as_ptr())
    }

    /// Number of z layers of the volume for the current parameters
    /// (0 while a calculation is running).
    #[no_mangle]
    pub extern "C" fn mol_volume_layers() -> u32 {
        with(|v| v.volume_grid().map_or(0, |g| g.n[2] as u32))
    }

    /// Number of values per z layer (`nx * ny`).
    #[no_mangle]
    pub extern "C" fn mol_volume_layer_len() -> u32 {
        with(|v| v.volume_grid().map_or(0, |g| g.layer_len() as u32))
    }

    /// Sample the z layers `k0..k1` into the f32 exchange buffer and return a
    /// pointer to it (`(k1 - k0) * mol_volume_layer_len()` values).
    ///
    /// # Arguments
    /// * `k0`, `k1` – half-open range of z layers.
    #[no_mangle]
    pub extern "C" fn mol_volume_compute(k0: u32, k1: u32) -> *const f32 {
        with(|v| {
            v.f32_buf = v.compute_layers(k0 as usize, k1 as usize);
            v.f32_buf.as_ptr()
        })
    }

    /// Resize the f32 exchange buffer to the whole volume and return a pointer
    /// for writing the assembled layers into it (then call `mol_volume_commit`).
    #[no_mangle]
    pub extern "C" fn mol_volume_reserve() -> *mut f32 {
        with(|v| {
            let len = v.volume_grid().map_or(0, |g| g.len());
            v.f32_buf = vec![0.0; len];
            v.f32_buf.as_mut_ptr()
        })
    }

    /// Install the volume written via `mol_volume_reserve` for the current
    /// parameters. Returns 1 on success.
    #[no_mangle]
    pub extern "C" fn mol_volume_commit() -> u32 {
        with(|v| {
            let data = core::mem::take(&mut v.f32_buf);
            v.set_volume_data(data) as u32
        })
    }

    /// 1 if the cached volume belongs to the current parameters (no rebuild
    /// needed before rendering), else 0.
    #[no_mangle]
    pub extern "C" fn mol_volume_current() -> u32 {
        with(|v| v.volume_current() as u32)
    }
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
        for (mol, electrons) in [
            (1, 10.0),
            (2, 10.0),
            (4, 16.0),
            (7, 50.0),
            (8, 14.0),
            (10, 24.0),
            (11, 16.0),
            (12, 20.0),
            (14, 44.0),
        ] {
            v.set_molecule(mol);
            v.params.mode = Mode::Density;
            v.compute_all();
            let n = v.volume().integral;
            // The grid cannot resolve very compact cores (S 1s): allow 1 %
            assert!(
                (n - electrons).abs() < 0.01 * electrons,
                "{}: {n}",
                MOLECULES[mol]
            );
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

    /// Split work the way the browser does, but with threads and separate
    /// viewers here: the result must equal the serial picture exactly.
    #[test]
    fn shared_work_equals_serial() {
        for (mol, mode) in [
            (0, Mode::Difference),
            (1, Mode::Orbital),
            (4, Mode::Density),
        ] {
            let mut main = Viewer::new(90, 70);
            main.set_molecule(mol);
            main.params.mode = mode;
            main.camera.rotate(0.4, 0.2);
            main.compute_all();
            let serial = main.render(1).to_vec();
            let integral = main.volume().integral;

            let state = main.export_state();
            let system = main.export_system();
            let grid = main.volume_grid().unwrap();
            let nz = grid.n[2];
            let make_worker = || {
                let mut w = Viewer::new(1, 1);
                w.import_state(&state);
                if let Some(sys) = &system {
                    assert!(w.import_system(sys));
                }
                w
            };
            // Volume layers in uneven chunks on three threads
            let chunks = [(0, nz / 3), (nz / 3, nz / 3 + 1), (nz / 3 + 1, nz)];
            let parts: Vec<Vec<f32>> = std::thread::scope(|sc| {
                let hs: Vec<_> = chunks
                    .iter()
                    .map(|&(k0, k1)| sc.spawn(move || make_worker().compute_layers(k0, k1)))
                    .collect();
                hs.into_iter().map(|h| h.join().unwrap()).collect()
            });
            let data: Vec<f32> = parts.concat();

            // Rows in bands on separate viewers that received the volume
            let mut frame = vec![0u8; 90 * 70 * 4];
            for (y0, y1) in [(0, 18), (18, 19), (19, 70)] {
                let mut w = make_worker();
                assert!(w.set_volume_data(data.clone()));
                let fb = w.render_rows(1, y0, y1);
                frame[y0 * 90 * 4..y1 * 90 * 4].copy_from_slice(&fb[y0 * 90 * 4..y1 * 90 * 4]);
            }
            assert!(frame == serial, "{}: frames differ", MOLECULES[mol]);

            // The main viewer accepts the assembled volume without rebuilding
            assert!(main.set_volume_data(data));
            assert_eq!(main.volume().integral, integral);
        }
    }

    #[test]
    fn block_bands_fit_together() {
        let mut v = Viewer::new(64, 50);
        let serial = v.render(3).to_vec();
        let mut frame = vec![0u8; 64 * 50 * 4];
        for (y0, y1) in [(0, 12), (12, 13), (13, 50)] {
            let fb = v.render_rows(3, y0, y1);
            let a = y0 / 3 * 3;
            frame[a * 64 * 4..y1 * 64 * 4].copy_from_slice(&fb[a * 64 * 4..y1 * 64 * 4]);
        }
        assert!(frame == serial);
    }

    #[test]
    fn element_legend_data() {
        // (A viewer of its own: the FFI test shares the global one)
        let mut v = Viewer::new(8, 8);
        v.set_molecule(7); // H2SO4: S, O, H
        let zs: Vec<u32> = v.atom_positions().iter().map(|a| a.1).collect();
        assert_eq!(zs.iter().filter(|&&z| z == 16).count(), 1);
        assert_eq!(zs.iter().filter(|&&z| z == 8).count(), 4);
        assert_eq!(zs.iter().filter(|&&z| z == 1).count(), 2);
        assert_eq!(mol_element_color(8), 0xF27366);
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
