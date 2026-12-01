//! Scalar field sampled on a regular 3D grid with trilinear interpolation.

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
    pub fn from_u32(v: u32) -> Self {
        match v {
            1 => Mode::Difference,
            2 => Mode::Orbital,
            _ => Mode::Density,
        }
    }
}

/// Margin around the nuclei in bohr.
pub const MARGIN: f32 = 4.0;
/// Grid points across 2 * MARGIN (full quality and draft while dragging),
/// and the cap on the total number of points for large molecules.
pub const GRID_N: usize = 96;
pub const GRID_N_DRAFT: usize = 56;
pub const MAX_POINTS: f32 = 1.6e6;
pub const MAX_POINTS_DRAFT: f32 = 0.3e6;

pub struct Volume {
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
    pub min: [f32; 3],
    pub max: [f32; 3],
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
    /// Bounding box of all voxels that can carry an isosurface
    pub active_min: [f32; 3],
    pub active_max: [f32; 3],
}

impl Volume {
    /// Sample `field` on a grid covering the nuclei in `[lo, hi]` plus MARGIN.
    pub fn build(field: &dyn Fn([f32; 3]) -> f32, lo: [f32; 3], hi: [f32; 3], draft: bool) -> Self {
        let (grid_n, max_points) = if draft {
            (GRID_N_DRAFT, MAX_POINTS_DRAFT)
        } else {
            (GRID_N, MAX_POINTS)
        };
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
        let [nx, ny, nz] = n;
        let mut data = Vec::with_capacity(nx * ny * nz);
        let (mut max_pos, mut max_neg, mut sum, mut sum_sq) = (0.0f32, 0.0f32, 0.0f64, 0.0f64);
        for k in 0..nz {
            let z = min[2] + k as f32 * h;
            for j in 0..ny {
                let y = min[1] + j as f32 * h;
                for i in 0..nx {
                    let v = field([min[0] + i as f32 * h, y, z]);
                    max_pos = max_pos.max(v);
                    max_neg = max_neg.max(-v);
                    sum += v as f64;
                    sum_sq += (v * v) as f64;
                    data.push(v);
                }
            }
        }
        let dv = (h as f64).powi(3);
        let integral = (sum * dv) as f32;
        let integral_sq = (sum_sq * dv) as f32;
        Volume {
            nx,
            ny,
            nz,
            min,
            max,
            spacing: h,
            data,
            max_pos,
            max_neg,
            integral,
            integral_sq,
            active_min: min,
            active_max: max,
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

    /// Restrict ray marching to voxels with `v >= pos` or `-v >= neg`.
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

    /// Trilinear sample; 0 outside the grid.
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

    /// Gradient by central differences.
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
