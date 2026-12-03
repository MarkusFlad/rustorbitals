//! Software ray marcher: draws nested, lit, translucent isosurfaces of the
//! volume plus the nuclei into an RGBA framebuffer.
//!
//! The algorithm is described in `docs/RAYMARCHING.md`. Each pixel is
//! independent, so [`render`] can draw any band of rows; several instances
//! (Web Workers in the browser) can share a frame without threads here.

#[cfg(not(feature = "std"))]
#[allow(unused_imports)]
use crate::math::FloatExt;
use crate::volume::{Mode, Volume};
use alloc::{vec, vec::Vec};

type V3 = [f32; 3];

#[inline]
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
fn mul(a: V3, s: f32) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline]
fn dot(a: V3, b: V3) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
#[inline]
fn norm(a: V3) -> V3 {
    let l = dot(a, a).sqrt();
    if l > 0.0 {
        mul(a, 1.0 / l)
    } else {
        a
    }
}

/// Orbit camera around the origin, z axis up.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Camera {
    /// Angle around the z axis in radians
    pub yaw: f32,
    /// Elevation above the xy plane in radians (clamped to ±1.5)
    pub pitch: f32,
    /// Distance from the origin in bohr (clamped to 5..40)
    pub distance: f32,
}

impl Default for Camera {
    fn default() -> Self {
        // Look roughly along +y so the molecular (x) axis is horizontal.
        Camera {
            yaw: -1.35,
            pitch: 0.35,
            distance: 10.5,
        }
    }
}

impl Camera {
    /// Turn the camera around the molecule.
    ///
    /// # Arguments
    /// * `dyaw` – change of the angle around the z axis in radians.
    /// * `dpitch` – change of the elevation in radians.
    pub fn rotate(&mut self, dyaw: f32, dpitch: f32) {
        self.yaw += dyaw;
        self.pitch = (self.pitch + dpitch).clamp(-1.5, 1.5);
    }

    /// Move the camera closer or further away.
    ///
    /// # Arguments
    /// * `factor` – multiplies the distance (< 1 zooms in).
    pub fn zoom(&mut self, factor: f32) {
        self.distance = (self.distance * factor).clamp(5.0, 40.0);
    }

    fn basis(&self) -> (V3, V3, V3, V3) {
        let (sy, cy) = self.yaw.sin_cos();
        let (sp, cp) = self.pitch.sin_cos();
        let eye = [
            self.distance * cp * cy,
            self.distance * cp * sy,
            self.distance * sp,
        ];
        let fwd = norm(mul(eye, -1.0));
        let right = norm(cross(fwd, [0.0, 0.0, 1.0]));
        let up = cross(right, fwd);
        (eye, fwd, right, up)
    }
}

/// One isosurface: field value, colour and opacity.
pub struct Level {
    /// Field value of the surface (negative for depletion or negative phase)
    pub value: f32,
    color: V3,
    alpha: f32,
}

/// Absolute density isovalues in electrons per bohr³ (inner to outer).
pub const DENSITY_LEVELS: [f32; 4] = [0.25, 0.1, 0.025, 0.005];
/// Orbital isovalues |psi| in bohr^(-3/2).
pub const ORBITAL_LEVELS: [f32; 2] = [0.15, 0.06];
/// Difference density shells as fractions of the positive/negative maximum.
pub const DIFFERENCE_FRACTIONS: [f32; 2] = [0.5, 0.15];

/// Isosurfaces drawn for a display mode.
///
/// # Arguments
/// * `mode` – field shown (density, difference density, orbital).
/// * `diff_scale` – (positive, negative) reference magnitude for the
///   difference density shells; the shells sit at [`DIFFERENCE_FRACTIONS`]
///   of it. Ignored for the other modes.
pub fn levels(mode: Mode, diff_scale: (f32, f32)) -> Vec<Level> {
    let lv = |value, c: [u8; 3], alpha| Level {
        value,
        color: [
            c[0] as f32 / 255.0,
            c[1] as f32 / 255.0,
            c[2] as f32 / 255.0,
        ],
        alpha,
    };
    let [d0, d1, d2, d3] = DENSITY_LEVELS;
    let [o0, o1] = ORBITAL_LEVELS;
    let [f0, f1] = DIFFERENCE_FRACTIONS;
    match mode {
        // Viridis-like colours from the inner to the outer shell
        Mode::Density => vec![
            lv(d0, [253, 231, 37], 0.55),
            lv(d1, [53, 183, 121], 0.40),
            lv(d2, [49, 104, 142], 0.30),
            lv(d3, [120, 70, 170], 0.20),
        ],
        // Gain is red, loss is blue; each sign is scaled separately because
        // the depletion is usually much weaker than the accumulation.
        Mode::Difference => {
            let (p, n) = diff_scale;
            vec![
                lv(f0 * p, [215, 40, 40], 0.60),
                lv(f1 * p, [250, 140, 110], 0.32),
                lv(-f0 * n, [40, 80, 215], 0.60),
                lv(-f1 * n, [120, 160, 250], 0.32),
            ]
        }
        // Orbital phase: positive orange, negative teal
        Mode::Orbital => vec![
            lv(o0, [240, 130, 40], 0.70),
            lv(o1, [250, 190, 120], 0.35),
            lv(-o0, [30, 160, 170], 0.70),
            lv(-o1, [120, 215, 215], 0.35),
        ],
    }
}

/// A nucleus drawn as a small shaded sphere.
pub struct Atom {
    /// Position in bohr
    pub pos: V3,
    /// Radius of the drawn sphere in bohr
    pub radius: f32,
    /// RGB colour, 0..1
    pub color: V3,
}

/// Slab test; returns the entry and exit distance along the ray.
fn ray_box(o: V3, d: V3, min: V3, max: V3) -> Option<(f32, f32)> {
    let (mut t0, mut t1) = (0.0f32, f32::INFINITY);
    for a in 0..3 {
        let inv = 1.0 / d[a];
        let mut ta = (min[a] - o[a]) * inv;
        let mut tb = (max[a] - o[a]) * inv;
        if ta > tb {
            core::mem::swap(&mut ta, &mut tb);
        }
        t0 = t0.max(ta);
        t1 = t1.min(tb);
    }
    (t0 < t1).then_some((t0, t1))
}

fn ray_sphere(o: V3, d: V3, c: V3, r: f32) -> Option<f32> {
    let oc = sub(o, c);
    let b = dot(oc, d);
    let disc = b * b - (dot(oc, oc) - r * r);
    (disc >= 0.0).then(|| -b - disc.sqrt()).filter(|t| *t > 0.0)
}

/// Ray march the rows `rows.0..rows.1` of a frame into `fb`.
///
/// # Arguments
/// * `vol` – sampled field with its active box.
/// * `lvls` – isosurfaces to draw (see [`levels`]).
/// * `atoms` – nuclei drawn as spheres.
/// * `cam` – camera position and orientation.
/// * `fb` – RGBA framebuffer of the whole frame, `width * height * 4` bytes;
///   only the requested rows are written.
/// * `width`, `height` – frame size in pixels.
/// * `block` – one ray per `block × block` pixels (1 = full quality, 2–3
///   for fast previews while dragging; also uses coarser ray steps).
/// * `rows` – half-open range of rows to draw; the start is rounded down to
///   a multiple of `block` so bands from several calls fit together.
/// * `pixel_aspect` – height of a pixel divided by its width on the screen
///   (1 for square pixels; 1.2 for VGA mode 13h on a 4:3 monitor).
#[allow(clippy::too_many_arguments)]
pub fn render(
    vol: &Volume,
    lvls: &[Level],
    atoms: &[Atom],
    cam: &Camera,
    fb: &mut [u8],
    width: usize,
    height: usize,
    block: usize,
    rows: (usize, usize),
    pixel_aspect: f32,
) {
    let block = block.max(1);
    let y0 = rows.0 / block * block;
    let y1 = rows.1.min(height);
    let (eye, fwd, right, up) = cam.basis();
    let to_light = norm(add(add(mul(fwd, -1.0), mul(up, 0.8)), mul(right, -0.5)));
    let half_vec = norm(add(to_light, mul(fwd, -1.0)));
    // ~40 degree field of view on the shorter side, so the molecule fits in
    // portrait (phone) and landscape windows alike
    let tan_half = (0.35f32).tan();
    let aspect = width as f32 / (height as f32 * pixel_aspect);
    let (fov_x, fov_y) = if aspect >= 1.0 {
        (tan_half * aspect, tan_half)
    } else {
        (tan_half, tan_half / aspect)
    };
    // Coarser steps for previews; the linear refinement keeps shells smooth
    let step = vol.spacing * if block > 1 { 2.0 } else { 1.25 };

    for py in (y0..y1).step_by(block) {
        for px in (0..width).step_by(block) {
            let cx = (px as f32 + 0.5 * block as f32) / width as f32 * 2.0 - 1.0;
            let cy = 1.0 - (py as f32 + 0.5 * block as f32) / height as f32 * 2.0;
            let dir = norm(add(fwd, add(mul(right, cx * fov_x), mul(up, cy * fov_y))));

            // Background: dark vertical gradient
            let g = 0.5 + 0.5 * cy;
            let bg = [0.024 + 0.05 * g, 0.03 + 0.06 * g, 0.06 + 0.09 * g];

            // Nearest nucleus
            let mut t_hit = f32::INFINITY;
            let mut hit: Option<&Atom> = None;
            for atom in atoms {
                if let Some(t) = ray_sphere(eye, dir, atom.pos, atom.radius) {
                    if t < t_hit {
                        t_hit = t;
                        hit = Some(atom);
                    }
                }
            }

            let mut col = [0.0f32; 3];
            let mut acc = 0.0f32;
            if let Some((t0, t1)) = ray_box(eye, dir, vol.active_min, vol.active_max) {
                let t_end = t1.min(t_hit);
                let mut t = t0;
                let mut prev = vol.sample(add(eye, mul(dir, t)));
                while t < t_end && acc < 0.98 {
                    let tn = (t + step).min(t_end);
                    let cur = vol.sample(add(eye, mul(dir, tn)));
                    for l in lvls {
                        let (a, b) = (prev - l.value, cur - l.value);
                        if a * b < 0.0 {
                            // Linear refinement of the crossing point
                            let f = a / (a - b);
                            let p = add(eye, mul(dir, t + f * (tn - t)));
                            let n = norm(vol.gradient(p));
                            let lambert = dot(n, to_light).abs();
                            let spec = dot(n, half_vec).abs().powi(40) * 0.45;
                            let rim = 1.0 - dot(n, dir).abs();
                            let alpha = (l.alpha * (0.6 + 0.9 * rim)).min(0.95);
                            let w = (1.0 - acc) * alpha;
                            for c in 0..3 {
                                col[c] += w * (l.color[c] * (0.3 + 0.7 * lambert) + spec);
                            }
                            acc += w;
                        }
                    }
                    prev = cur;
                    t = tn;
                }
            }

            // Nucleus behind the translucent shells
            let behind = if let Some(atom) = hit {
                let p = add(eye, mul(dir, t_hit));
                let n = norm(sub(p, atom.pos));
                let lambert = dot(n, to_light).max(0.0);
                let spec = dot(n, half_vec).max(0.0).powi(30) * 0.6;
                let v = 0.25 + 0.75 * lambert;
                [
                    atom.color[0] * v + spec,
                    atom.color[1] * v + spec,
                    atom.color[2] * v + spec,
                ]
            } else {
                bg
            };
            for c in 0..3 {
                col[c] += (1.0 - acc) * behind[c];
            }

            let rgba = [
                (col[0].clamp(0.0, 1.0) * 255.0) as u8,
                (col[1].clamp(0.0, 1.0) * 255.0) as u8,
                (col[2].clamp(0.0, 1.0) * 255.0) as u8,
                255,
            ];
            for by in py..(py + block).min(y1) {
                for bx in px..(px + block).min(width) {
                    let i = (by * width + bx) * 4;
                    fb[i..i + 4].copy_from_slice(&rgba);
                }
            }
        }
    }
}
