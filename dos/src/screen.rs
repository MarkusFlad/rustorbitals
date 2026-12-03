//! The VGA picture in mode 13h: 320 x 200 pixels, one byte per pixel, 256
//! colours from a palette.
//!
//! The palette is a fixed colour cube of 6 levels of red, 7 of green and 6 of
//! blue (252 colours; green gets one level more because the eye is most
//! sensitive to it). The rendered RGBA frame is mapped onto it with ordered
//! dithering (4 x 4 Bayer matrix): each channel is rounded up or down
//! depending on the pixel position, so smooth shading turns into a fine,
//! even pattern instead of visible bands. Text uses the 5 x 7 font.

use crate::font;

/// Screen width in pixels.
pub const W: usize = 320;
/// Screen height in pixels.
pub const H: usize = 200;

const NR: usize = 6;
const NG: usize = 7;
const NB: usize = 6;

/// Palette index of the cube colour with the given levels.
const fn cube(r: usize, g: usize, b: usize) -> u8 {
    (r * NG * NB + g * NB + b) as u8
}

/// Black.
pub const BLACK: u8 = cube(0, 0, 0);
/// White, for text.
pub const WHITE: u8 = cube(NR - 1, NG - 1, NB - 1);
/// Grey, for less important text.
pub const GREY: u8 = cube(3, 4, 3);
/// Blue-grey of the status bands.
pub const BAND: u8 = cube(0, 1, 1);
/// Colour of the progress bar.
pub const ACCENT: u8 = cube(2, 3, 5);

/// 4 x 4 Bayer matrix (thresholds 0..15).
const BAYER: [[u8; 4]; 4] = [[0, 8, 2, 10], [12, 4, 14, 6], [3, 11, 1, 9], [15, 7, 13, 5]];

/// The palette as 6-bit DAC values (R, G, B for each index).
pub fn palette() -> [u8; 768] {
    let mut p = [0u8; 768];
    for r in 0..NR {
        for g in 0..NG {
            for b in 0..NB {
                let i = cube(r, g, b) as usize * 3;
                p[i] = (r * 63 / (NR - 1)) as u8;
                p[i + 1] = (g * 63 / (NG - 1)) as u8;
                p[i + 2] = (b * 63 / (NB - 1)) as u8;
            }
        }
    }
    p
}

/// Tables that map a channel value (0..255) and a dither threshold to a
/// level, already multiplied into the palette index.
pub struct Dither {
    r: [[u8; 256]; 16],
    g: [[u8; 256]; 16],
    b: [[u8; 256]; 16],
}

impl Dither {
    /// Precompute the tables.
    pub fn new() -> Self {
        let level = |v: usize, n: usize, t: usize| -> usize {
            // v scaled to 0..n-1, rounded up with probability = fraction
            let x = v * (n - 1) * 16 + t * 255 + 128;
            (x / (255 * 16)).min(n - 1)
        };
        let mut d = Dither {
            r: [[0; 256]; 16],
            g: [[0; 256]; 16],
            b: [[0; 256]; 16],
        };
        for t in 0..16 {
            for v in 0..256 {
                d.r[t][v] = (level(v, NR, t) * NG * NB) as u8;
                d.g[t][v] = (level(v, NG, t) * NB) as u8;
                d.b[t][v] = level(v, NB, t) as u8;
            }
        }
        d
    }

    /// Convert rows `y0..y1` of an RGBA frame into palette indices.
    ///
    /// # Arguments
    /// * `rgba` – the frame, `W * H * 4` bytes.
    /// * `out` – palette indices, `W * H` bytes.
    /// * `y0`, `y1` – half-open range of rows.
    pub fn convert(&self, rgba: &[u8], out: &mut [u8], y0: usize, y1: usize) {
        for y in y0..y1.min(H) {
            let row = &BAYER[y & 3];
            for x in 0..W {
                let t = row[x & 3] as usize;
                let i = y * W + x;
                let p = &rgba[i * 4..i * 4 + 3];
                out[i] =
                    self.r[t][p[0] as usize] + self.g[t][p[1] as usize] + self.b[t][p[2] as usize];
            }
        }
    }
}

impl Default for Dither {
    fn default() -> Self {
        Self::new()
    }
}

/// Nearest palette colour (no dithering), for swatches.
///
/// # Arguments
/// * `rgb` – colour with channels 0..1.
pub fn nearest(rgb: [f32; 3]) -> u8 {
    let q = |v: f32, n: usize| -> usize {
        let x = v.clamp(0.0, 1.0) * (n - 1) as f32 + 0.5;
        (x as usize).min(n - 1)
    };
    cube(q(rgb[0], NR), q(rgb[1], NG), q(rgb[2], NB))
}

/// Fill a rectangle with one colour.
///
/// # Arguments
/// * `out` – palette indices, `W * H` bytes.
/// * `x`, `y`, `w`, `h` – rectangle in pixels (clipped to the screen).
/// * `c` – palette index.
pub fn fill(out: &mut [u8], x: usize, y: usize, w: usize, h: usize, c: u8) {
    for yy in y.min(H)..(y + h).min(H) {
        for xx in x.min(W)..(x + w).min(W) {
            out[yy * W + xx] = c;
        }
    }
}

/// Glyph index of a byte (lowercase as uppercase, unknown as '?').
fn glyph(ch: u8) -> usize {
    let c = if ch.is_ascii_lowercase() { ch - 32 } else { ch } as u32;
    if !(font::FIRST..font::FIRST + font::COUNT).contains(&c) {
        (b'?' as u32 - font::FIRST) as usize
    } else {
        (c - font::FIRST) as usize
    }
}

/// Draw text with the 5 x 7 font (6 pixels per character); returns the x
/// position after the text.
///
/// # Arguments
/// * `out` – palette indices, `W * H` bytes.
/// * `x`, `y` – top left corner of the first character.
/// * `text` – ASCII text.
/// * `c` – palette index of the text.
pub fn text(out: &mut [u8], x: usize, y: usize, text: &[u8], c: u8) -> usize {
    let mut cx = x;
    for &ch in text {
        let g = glyph(ch) * 7;
        for r in 0..7 {
            let bits = font::GLYPHS[g + r];
            for col in 0..5 {
                if bits & (16 >> col) != 0 {
                    let (px, py) = (cx + col, y + r);
                    if px < W && py < H {
                        out[py * W + px] = c;
                    }
                }
            }
        }
        cx += 6;
    }
    cx
}

/// Width of a text in pixels.
///
/// # Arguments
/// * `text` – ASCII text.
pub fn text_width(text: &[u8]) -> usize {
    text.len() * 6
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn palette_corners() {
        let p = palette();
        assert_eq!(&p[BLACK as usize * 3..BLACK as usize * 3 + 3], &[0, 0, 0]);
        assert_eq!(
            &p[WHITE as usize * 3..WHITE as usize * 3 + 3],
            &[63, 63, 63]
        );
        assert_eq!(WHITE, 251);
    }

    #[test]
    fn dithering_preserves_average_colour() {
        // A flat colour dithered over a 4x4 tile averages to the colour
        let d = Dither::new();
        let pal = palette();
        for &(r, g, b) in &[
            (0u8, 0u8, 0u8),
            (255, 255, 255),
            (200, 90, 30),
            (17, 140, 250),
        ] {
            let mut rgba = std::vec![0u8; W * H * 4];
            for px in rgba.chunks_mut(4) {
                px.copy_from_slice(&[r, g, b, 255]);
            }
            let mut out = std::vec![0u8; W * H];
            d.convert(&rgba, &mut out, 0, 4);
            let mut sum = [0f32; 3];
            for y in 0..4 {
                for x in 0..4 {
                    let i = out[y * W + x] as usize * 3;
                    for c in 0..3 {
                        sum[c] += pal[i + c] as f32 * 255.0 / 63.0 / 16.0;
                    }
                }
            }
            for (c, &want) in [r, g, b].iter().enumerate() {
                assert!(
                    (sum[c] - want as f32).abs() < 12.0,
                    "{:?} channel {c}: {}",
                    (r, g, b),
                    sum[c]
                );
            }
        }
    }

    #[test]
    fn text_draws_inside_the_screen() {
        let mut out = std::vec![0u8; W * H];
        let end = text(&mut out, 314, 196, b"HI", WHITE);
        assert_eq!(end, 326);
        assert!(out.contains(&WHITE));
        assert_eq!(text_width(b"ABC"), 18);
        assert_eq!(nearest([1.0, 1.0, 1.0]), WHITE);
    }
}
