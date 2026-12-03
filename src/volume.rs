//! Scalar field sampled on a regular 3D grid with trilinear interpolation.
//!
//! Building a volume is split into three steps so the work can be shared
//! between several instances (Web Workers in the browser) without threads in
//! this crate: [`Grid::new`] fixes the geometry, [`Grid::fill_layers`] samples
//! any range of z layers, and [`Volume::from_data`] assembles the layers and
//! computes the statistics. [`Volume::build`] does all three in one go.
//!
//! Fields are evaluated four points at a time along x (see [`crate::lanes`]),
//! which the compiler turns into SIMD instructions where available.

use crate::lanes::{F4, LANES};
#[cfg(not(feature = "std"))]
#[allow(unused_imports)]
use crate::math::FloatExt;
use alloc::{vec, vec::Vec};

/// A scalar field evaluated at four points `(xs[i], y, z)` at once,
/// positions in bohr.
pub type Field4<'a> = &'a dyn Fn(F4, f32, f32) -> F4;

/// Which scalar field is shown.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// Electron density rho(r)
    Density,
    /// rho(molecule) - sum of free-atom densities: charge shifted by bonding
    Difference,
    /// A single molecular orbital psi_i(r) with its sign
    Orbital,
}

impl Mode {
    /// Decode the mode number used by the FFI.
    ///
    /// # Arguments
    /// * `v` – 0 = density, 1 = difference density, 2 = orbital; other
    ///   values fall back to the density.
    pub fn from_u32(v: u32) -> Self {
        match v {
            1 => Mode::Difference,
            2 => Mode::Orbital,
            _ => Mode::Density,
        }
    }

    /// Mode number used by the FFI (inverse of [`Mode::from_u32`]).
    pub fn to_u32(self) -> u32 {
        match self {
            Mode::Density => 0,
            Mode::Difference => 1,
            Mode::Orbital => 2,
        }
    }
}

/// Margin around the nuclei in bohr.
pub const MARGIN: f32 = 4.0;
/// Grid points across 2 * MARGIN at full quality.
pub const GRID_N: usize = 96;
/// Grid points across 2 * MARGIN in draft mode (while a slider is dragged).
pub const GRID_N_DRAFT: usize = 56;
/// Upper limit for the total number of grid points at full quality.
pub const MAX_POINTS: f32 = 1.6e6;
/// Upper limit for the total number of grid points in draft mode.
pub const MAX_POINTS_DRAFT: f32 = 0.3e6;

/// Resolution limits of a sampling grid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GridLimits {
    /// Grid points across 2 * [`MARGIN`] (sets the finest spacing)
    pub points_across: usize,
    /// Upper limit for the total number of points (coarser for large molecules)
    pub max_points: f32,
}

impl GridLimits {
    /// Full quality in the browser and natively.
    pub const FULL: GridLimits = GridLimits {
        points_across: GRID_N,
        max_points: MAX_POINTS,
    };
    /// Coarse grid while a slider is dragged.
    pub const DRAFT: GridLimits = GridLimits {
        points_across: GRID_N_DRAFT,
        max_points: MAX_POINTS_DRAFT,
    };
}

/// Geometry of a sampling grid: point counts, origin and spacing.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    /// Number of points along x, y and z
    pub n: [usize; 3],
    /// Position of the first grid point in bohr
    pub min: [f32; 3],
    /// Position of the last grid point in bohr
    pub max: [f32; 3],
    /// Distance between neighbouring points in bohr
    pub spacing: f32,
}

impl Grid {
    /// Grid covering the nuclei plus [`MARGIN`] on every side.
    ///
    /// # Arguments
    /// * `lo`, `hi` – lower and upper corner of the bounding box of all
    ///   nuclei in bohr.
    /// * `limits` – resolution, e.g. [`GridLimits::FULL`] or [`GridLimits::DRAFT`].
    pub fn new(lo: [f32; 3], hi: [f32; 3], limits: GridLimits) -> Self {
        let (grid_n, max_points) = (limits.points_across.max(2), limits.max_points);
        let box_volume: f32 = (0..3).map(|a| hi[a] - lo[a] + 2.0 * MARGIN).product();
        let h = (2.0 * MARGIN / (grid_n - 1) as f32).max((box_volume / max_points).cbrt());
        let mut n = [0usize; 3];
        let mut min = [0.0f32; 3];
        let mut max = [0.0f32; 3];
        for a in 0..3 {
            let centre = 0.5 * (lo[a] + hi[a]);
            let half = 0.5 * (hi[a] - lo[a]) + MARGIN;
            n[a] = (2.0 * half / h).ceil() as usize + 1;
            min[a] = centre - 0.5 * (n[a] - 1) as f32 * h;
            max[a] = centre + 0.5 * (n[a] - 1) as f32 * h;
        }
        Grid {
            n,
            min,
            max,
            spacing: h,
        }
    }

    /// Number of values in one z layer (`nx * ny`).
    pub fn layer_len(&self) -> usize {
        self.n[0] * self.n[1]
    }

    /// Total number of grid points.
    pub fn len(&self) -> usize {
        self.layer_len() * self.n[2]
    }

    /// True if the grid has no points.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Sample `field` on the z layers `k0..k1` and append the values to `out`
    /// (x fastest, then y, then z). Points are evaluated four at a time
    /// along x; the last group of a row may extend past the grid and its
    /// extra values are dropped.
    ///
    /// # Arguments
    /// * `field` – four-lane scalar field to sample.
    /// * `k0`, `k1` – half-open range of z layers; clamped to the grid.
    /// * `out` – receives `layer_len() * (k1 - k0)` values.
    pub fn fill_layers(&self, field: Field4, k0: usize, k1: usize, out: &mut Vec<f32>) {
        let [nx, ny, nz] = self.n;
        let h = self.spacing;
        for k in k0.min(nz)..k1.min(nz) {
            let z = self.min[2] + k as f32 * h;
            for j in 0..ny {
                let y = self.min[1] + j as f32 * h;
                for i in (0..nx).step_by(LANES) {
                    let mut xs = [0.0; LANES];
                    for (l, x) in xs.iter_mut().enumerate() {
                        *x = self.min[0] + (i + l) as f32 * h;
                    }
                    let v = field(xs, y, z);
                    out.extend_from_slice(&v[..LANES.min(nx - i)]);
                }
            }
        }
    }
}

/// A sampled scalar field with its statistics and the box worth ray marching.
pub struct Volume {
    /// Number of points along x
    pub nx: usize,
    /// Number of points along y
    pub ny: usize,
    /// Number of points along z
    pub nz: usize,
    /// Position of the first grid point in bohr
    pub min: [f32; 3],
    /// Position of the last grid point in bohr
    pub max: [f32; 3],
    /// Distance between neighbouring points in bohr
    pub spacing: f32,
    data: Vec<f32>,
    /// Largest positive value on the grid
    pub max_pos: f32,
    /// Largest magnitude of negative values on the grid
    pub max_neg: f32,
    /// Integral of the field over the box
    pub integral: f32,
    /// Integral of the squared field (norm check for orbitals)
    pub integral_sq: f32,
    /// Lower corner of the box containing all voxels that can carry an isosurface
    pub active_min: [f32; 3],
    /// Upper corner of that box
    pub active_max: [f32; 3],
}

impl Volume {
    /// Sample `field` on a grid covering the nuclei in `[lo, hi]` plus
    /// [`MARGIN`] (all three steps of the module description at once).
    ///
    /// # Arguments
    /// * `field` – four-lane scalar field to sample.
    /// * `lo`, `hi` – bounding box of the nuclei in bohr.
    /// * `limits` – resolution of the grid.
    pub fn build(field: Field4, lo: [f32; 3], hi: [f32; 3], limits: GridLimits) -> Self {
        let grid = Grid::new(lo, hi, limits);
        let mut data = Vec::with_capacity(grid.len());
        grid.fill_layers(field, 0, grid.n[2], &mut data);
        Volume::from_data(&grid, data)
    }

    /// Assemble a volume from sampled values and compute its statistics.
    /// The active box still spans the whole grid; see
    /// [`Volume::shrink_active_box`].
    ///
    /// # Arguments
    /// * `grid` – geometry the values were sampled on.
    /// * `data` – `grid.len()` values in the order of [`Grid::fill_layers`].
    ///
    /// # Panics
    /// If `data` does not have `grid.len()` values.
    pub fn from_data(grid: &Grid, data: Vec<f32>) -> Self {
        assert_eq!(
            data.len(),
            grid.len(),
            "volume data does not match the grid"
        );
        let (mut max_pos, mut max_neg, mut sum, mut sum_sq) = (0.0f32, 0.0f32, 0.0f64, 0.0f64);
        for &v in &data {
            max_pos = max_pos.max(v);
            max_neg = max_neg.max(-v);
            sum += v as f64;
            sum_sq += (v * v) as f64;
        }
        let dv = (grid.spacing as f64).powi(3);
        Volume {
            nx: grid.n[0],
            ny: grid.n[1],
            nz: grid.n[2],
            min: grid.min,
            max: grid.max,
            spacing: grid.spacing,
            data,
            max_pos,
            max_neg,
            integral: (sum * dv) as f32,
            integral_sq: (sum_sq * dv) as f32,
            active_min: grid.min,
            active_max: grid.max,
        }
    }

    /// A volume with nothing to draw (while a calculation is running).
    pub fn empty() -> Self {
        Volume {
            nx: 2,
            ny: 2,
            nz: 2,
            min: [0.0; 3],
            max: [1.0; 3],
            spacing: 1.0,
            data: vec![0.0; 8],
            max_pos: 0.0,
            max_neg: 0.0,
            integral: 0.0,
            integral_sq: 0.0,
            active_min: [0.0; 3],
            active_max: [0.0; 3],
        }
    }

    /// Restrict ray marching to the voxels that can carry an isosurface.
    ///
    /// # Arguments
    /// * `pos` – smallest positive isovalue; voxels with `v >= pos` count.
    /// * `neg` – smallest magnitude of a negative isovalue; voxels with
    ///   `-v >= neg` count. Pass `f32::INFINITY` if there is none.
    pub fn shrink_active_box(&mut self, pos: f32, neg: f32) {
        let mut lo = [usize::MAX; 3];
        let mut hi = [0usize; 3];
        for k in 0..self.nz {
            for j in 0..self.ny {
                for i in 0..self.nx {
                    let v = self.at(i, j, k);
                    if v >= pos || -v >= neg {
                        for (a, idx) in [i, j, k].into_iter().enumerate() {
                            lo[a] = lo[a].min(idx);
                            hi[a] = hi[a].max(idx);
                        }
                    }
                }
            }
        }
        if lo[0] == usize::MAX {
            // Nothing to draw: empty box
            self.active_min = [0.0; 3];
            self.active_max = [0.0; 3];
            return;
        }
        for a in 0..3 {
            // One voxel of padding so crossings at the border are found
            let l = lo[a].saturating_sub(1) as f32;
            let u = (hi[a] + 1) as f32;
            self.active_min[a] = self.min[a] + l * self.spacing;
            self.active_max[a] = (self.min[a] + u * self.spacing).min(self.max[a]);
        }
    }

    #[inline]
    fn at(&self, i: usize, j: usize, k: usize) -> f32 {
        self.data[(k * self.ny + j) * self.nx + i]
    }

    /// Trilinear interpolation of the field; 0 outside the grid.
    ///
    /// # Arguments
    /// * `p` – position in bohr.
    #[inline]
    pub fn sample(&self, p: [f32; 3]) -> f32 {
        let inv = 1.0 / self.spacing;
        let fx = (p[0] - self.min[0]) * inv;
        let fy = (p[1] - self.min[1]) * inv;
        let fz = (p[2] - self.min[2]) * inv;
        if fx < 0.0 || fy < 0.0 || fz < 0.0 {
            return 0.0;
        }
        let (i, j, k) = (fx as usize, fy as usize, fz as usize);
        if i + 1 >= self.nx || j + 1 >= self.ny || k + 1 >= self.nz {
            return 0.0;
        }
        let (tx, ty, tz) = (fx - i as f32, fy - j as f32, fz - k as f32);
        let lerp = |a: f32, b: f32, t: f32| a + (b - a) * t;
        let c00 = lerp(self.at(i, j, k), self.at(i + 1, j, k), tx);
        let c10 = lerp(self.at(i, j + 1, k), self.at(i + 1, j + 1, k), tx);
        let c01 = lerp(self.at(i, j, k + 1), self.at(i + 1, j, k + 1), tx);
        let c11 = lerp(self.at(i, j + 1, k + 1), self.at(i + 1, j + 1, k + 1), tx);
        lerp(lerp(c00, c10, ty), lerp(c01, c11, ty), tz)
    }

    /// Gradient of the field by central differences (one grid spacing).
    ///
    /// # Arguments
    /// * `p` – position in bohr.
    pub fn gradient(&self, p: [f32; 3]) -> [f32; 3] {
        let e = self.spacing;
        let d = |axis: usize| {
            let mut a = p;
            let mut b = p;
            a[axis] += e;
            b[axis] -= e;
            (self.sample(a) - self.sample(b)) / (2.0 * e)
        };
        [d(0), d(1), d(2)]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layers_in_pieces_equal_one_pass() {
        let field = crate::lanes::per_lane(|p: [f32; 3]| {
            (-(p[0] * p[0] + 2.0 * p[1] * p[1] + 0.5 * p[2] * p[2])).exp() - 0.1 * p[0]
        });
        let grid = Grid::new([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], GridLimits::DRAFT);
        let whole = Volume::build(&field, [-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], GridLimits::DRAFT);
        let mut pieces = Vec::new();
        let nz = grid.n[2];
        for (k0, k1) in [(0, 7), (7, 8), (8, nz / 2), (nz / 2, nz + 5)] {
            grid.fill_layers(&field, k0, k1, &mut pieces);
        }
        let assembled = Volume::from_data(&grid, pieces);
        assert_eq!(assembled.data, whole.data);
        assert_eq!(assembled.integral, whole.integral);
        assert_eq!(assembled.max_neg, whole.max_neg);
    }
}
