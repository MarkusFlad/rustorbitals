//! The VGA picture in mode 13h: 320 x 200 pixels, one byte per pixel, 256
//! colours from a palette of 262 144 (6 bits per channel).
//!
//! The palette follows the picture instead of being fixed: 16 entries hold
//! the colours of text, bands and element swatches, the other 240 are chosen
//! for every frame by median cut over a colour histogram of the rendered RGBA
//! frame ([`Quantizer`]). A molecule picture has few hues (background, two
//! phase colours, the nuclei), so 240 shades of them give smooth shading
//! without dithering. Text uses the 5 x 7 font.

use alloc::vec::Vec;

use crate::font;

/// Screen width in pixels.
pub const W: usize = 320;
/// Screen height in pixels.
pub const H: usize = 200;

/// Black.
pub const BLACK: u8 = 0;
/// White, for text.
pub const WHITE: u8 = 1;
/// Grey, for less important text.
pub const GREY: u8 = 2;
/// Blue-grey of the status bands.
pub const BAND: u8 = 3;
/// Colour of the progress bar.
pub const ACCENT: u8 = 4;

/// Elements with a fixed swatch colour, in the order of their entries.
const ELEMENTS: [u32; 6] = [1, 5, 6, 7, 8, 16];
/// First palette entry of the element swatches.
const FIRST_ELEMENT: usize = 5;
/// Entries with fixed colours (text, bands, swatches); the picture gets the rest.
pub const FIXED: usize = 16;
/// Entries chosen for each picture.
pub const PICTURE_COLOURS: usize = 256 - FIXED;

/// Palette entry of the legend swatch of element `z` (grey for unknown ones).
///
/// # Arguments
/// * `z` – atomic number.
pub fn element_entry(z: u32) -> u8 {
    match ELEMENTS.iter().position(|&e| e == z) {
        Some(i) => (FIRST_ELEMENT + i) as u8,
        None => GREY,
    }
}

/// The fixed part of the palette (6-bit DAC values).
///
/// # Arguments
/// * `element_rgb` – swatch colour (channels 0..1) of an atomic number.
fn fixed_entries(pal: &mut [u8; 768], element_rgb: &dyn Fn(u32) -> [f32; 3]) {
    let mut set = |i: usize, rgb: [u8; 3]| pal[i * 3..i * 3 + 3].copy_from_slice(&rgb);
    set(BLACK as usize, [0, 0, 0]);
    set(WHITE as usize, [63, 63, 63]);
    set(GREY as usize, [42, 46, 50]);
    set(BAND as usize, [3, 10, 13]);
    set(ACCENT as usize, [25, 38, 63]);
    for (i, &z) in ELEMENTS.iter().enumerate() {
        let c = element_rgb(z);
        let q = |v: f32| (v.clamp(0.0, 1.0) * 63.0 + 0.5) as u8;
        set(FIRST_ELEMENT + i, [q(c[0]), q(c[1]), q(c[2])]);
    }
}

/// Histogram bins: 6 bits per channel, the precision of the VGA DAC.
const BINS: usize = 1 << 18;

/// Bin of an RGBA pixel.
#[inline(always)]
fn bin(p: &[u8]) -> usize {
    ((p[0] as usize >> 2) << 12) | ((p[1] as usize >> 2) << 6) | (p[2] as usize >> 2)
}

/// Channel `c` (0..63) of bin `b`.
#[inline(always)]
fn chan(b: usize, c: usize) -> u32 {
    ((b >> (12 - 6 * c)) & 63) as u32
}

/// Adaptive palette: histogram of the frame, median cut, lookup table.
///
/// The histogram has one bin per DAC colour (6 bits per channel), so a
/// colour that the picture uses often gets exactly its own entry.
pub struct Quantizer {
    /// Pixels per bin
    count: Vec<u32>,
    /// Bins that occur in the current frame
    used: Vec<u32>,
    /// Palette entry of each used bin
    lut: Vec<u8>,
    /// The palette (6-bit DAC values)
    palette: [u8; 768],
}

/// A box of the median cut: a range of `Quantizer::used`.
#[derive(Clone, Copy)]
struct CutBox {
    lo: usize,
    hi: usize,
    /// Channel with the largest spread
    axis: usize,
    /// How much splitting this box would gain
    score: f32,
}

impl Quantizer {
    /// An empty quantizer; the fixed entries come from `element_rgb`.
    ///
    /// # Arguments
    /// * `element_rgb` – swatch colour (channels 0..1) of an atomic number.
    pub fn new(element_rgb: &dyn Fn(u32) -> [f32; 3]) -> Self {
        let mut palette = [0u8; 768];
        fixed_entries(&mut palette, element_rgb);
        Quantizer {
            count: alloc::vec![0; BINS],
            used: Vec::new(),
            lut: alloc::vec![BLACK; BINS],
            palette,
        }
    }

    /// The current palette (6-bit DAC values, 3 bytes per entry).
    pub fn palette(&self) -> &[u8; 768] {
        &self.palette
    }

    /// Spread of a box: the channel with the largest weighted variance, and
    /// the score (weighted squared error of the box along that channel,
    /// plus its extent, so that small but distinct details such as the
    /// nuclei are not swallowed by large areas).
    fn make_box(&self, lo: usize, hi: usize) -> CutBox {
        let mut n = 0f32;
        let mut s = [0f32; 3];
        let mut ss = [0f32; 3];
        let mut mn = [63u32; 3];
        let mut mx = [0u32; 3];
        for &b in &self.used[lo..hi] {
            let b = b as usize;
            let w = self.count[b] as f32;
            n += w;
            for c in 0..3 {
                let v = chan(b, c);
                mn[c] = mn[c].min(v);
                mx[c] = mx[c].max(v);
                let v = v as f32;
                s[c] += w * v;
                ss[c] += w * v * v;
            }
        }
        // weighted like the eye: green counts most, blue least
        let weight = [3.0, 4.0, 2.0];
        let mut axis = 0;
        let mut best = -1.0;
        let mut sse = 0.0;
        for c in 0..3 {
            let e = (ss[c] - s[c] * s[c] / n.max(1.0)).max(0.0) * weight[c];
            sse += e;
            let spread = e + (mx[c] - mn[c]) as f32 * weight[c];
            if spread > best {
                best = spread;
                axis = c;
            }
        }
        let extent: u32 = (0..3).map(|c| mx[c] - mn[c]).max().unwrap_or(0);
        let score = if hi - lo < 2 || extent == 0 {
            0.0
        } else {
            sse + 400.0 * extent as f32
        };
        CutBox {
            lo,
            hi,
            axis,
            score,
        }
    }

    /// Choose the picture colours for an RGBA frame and convert it.
    ///
    /// # Arguments
    /// * `rgba` – the rendered frame, `W * H * 4` bytes.
    /// * `out` – receives the palette indices, `W * H` bytes.
    /// * `refine` – map every colour to its nearest palette entry afterwards
    ///   (slower; better at the borders between boxes).
    pub fn convert(&mut self, rgba: &[u8], out: &mut [u8], refine: bool) {
        // Histogram
        for &b in &self.used {
            self.count[b as usize] = 0;
        }
        self.used.clear();
        for p in rgba.as_chunks::<4>().0 {
            let b = bin(p);
            if self.count[b] == 0 {
                self.used.push(b as u32);
            }
            self.count[b] += 1;
        }

        // Median cut: split the box that gains most, at its pixel median
        let mut boxes: Vec<CutBox> = Vec::with_capacity(PICTURE_COLOURS);
        boxes.push(self.make_box(0, self.used.len()));
        while boxes.len() < PICTURE_COLOURS {
            let mut pick = None;
            let mut best = 0.0f32;
            for (i, bx) in boxes.iter().enumerate() {
                if bx.score > best {
                    best = bx.score;
                    pick = Some(i);
                }
            }
            let Some(i) = pick else { break };
            let bx = boxes[i];
            let axis = bx.axis;
            self.used[bx.lo..bx.hi].sort_unstable_by_key(|&b| chan(b as usize, axis));
            let pixels: u32 = self.used[bx.lo..bx.hi]
                .iter()
                .map(|&b| self.count[b as usize])
                .sum();
            let mut acc = 0;
            let mut cut = bx.lo + 1;
            for k in bx.lo..bx.hi - 1 {
                acc += self.count[self.used[k] as usize];
                cut = k + 1;
                if acc * 2 >= pixels {
                    break;
                }
            }
            // never cut between two bins with the same value on the axis
            let v = |k: usize| chan(self.used[k] as usize, axis);
            while cut < bx.hi && v(cut) == v(cut - 1) {
                cut += 1;
            }
            if cut == bx.hi {
                cut = bx.lo + 1;
                while cut < bx.hi && v(cut) == v(cut - 1) {
                    cut += 1;
                }
            }
            boxes[i] = self.make_box(bx.lo, cut);
            boxes.push(self.make_box(cut, bx.hi));
        }

        // Palette entries: the mean colour of each box
        let mut colours = [[0u32; 3]; PICTURE_COLOURS];
        for (j, bx) in boxes.iter().enumerate() {
            let mut s = [0u64; 3];
            let mut n = 0u64;
            for &b in &self.used[bx.lo..bx.hi] {
                let b = b as usize;
                let w = self.count[b] as u64;
                for c in 0..3 {
                    s[c] += w * chan(b, c) as u64;
                }
                n += w;
                self.lut[b] = (FIXED + j) as u8;
            }
            let n = n.max(1);
            colours[j] = [
                ((s[0] + n / 2) / n) as u32,
                ((s[1] + n / 2) / n) as u32,
                ((s[2] + n / 2) / n) as u32,
            ];
        }
        for j in 0..PICTURE_COLOURS {
            for c in 0..3 {
                self.palette[(FIXED + j) * 3 + c] = colours[j][c] as u8;
            }
        }

        if refine {
            let n = boxes.len();
            for &b in &self.used {
                let b = b as usize;
                let mut best = u32::MAX;
                for (j, col) in colours[..n].iter().enumerate() {
                    let d = |c: usize| chan(b, c).abs_diff(col[c]);
                    let dist = 3 * d(0) * d(0) + 4 * d(1) * d(1) + 2 * d(2) * d(2);
                    if dist < best {
                        best = dist;
                        self.lut[b] = (FIXED + j) as u8;
                    }
                }
            }
        }

        for (o, p) in out.iter_mut().zip(rgba.as_chunks::<4>().0) {
            *o = self.lut[bin(p)];
        }
    }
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

    fn white(z: u32) -> [f32; 3] {
        if z == 1 {
            [1.0, 1.0, 1.0]
        } else {
            [0.5, 0.5, 0.5]
        }
    }

    fn frame(f: impl Fn(usize, usize) -> [u8; 3]) -> std::vec::Vec<u8> {
        let mut rgba = std::vec![0u8; W * H * 4];
        for y in 0..H {
            for x in 0..W {
                let i = (y * W + x) * 4;
                rgba[i..i + 3].copy_from_slice(&f(x, y));
                rgba[i + 3] = 255;
            }
        }
        rgba
    }

    /// Largest channel error (in 8-bit units) of the converted frame.
    fn max_error(q: &Quantizer, rgba: &[u8], out: &[u8]) -> u32 {
        let pal = q.palette();
        let mut worst = 0;
        for (p, &o) in rgba.as_chunks::<4>().0.iter().zip(out) {
            for c in 0..3 {
                let v = pal[o as usize * 3 + c] as u32 * 255 / 63;
                worst = worst.max(v.abs_diff(p[c] as u32));
            }
        }
        worst
    }

    #[test]
    fn fixed_entries() {
        let q = Quantizer::new(&white);
        let p = q.palette();
        assert_eq!(&p[0..3], &[0, 0, 0]);
        assert_eq!(&p[3..6], &[63, 63, 63]);
        let h = element_entry(1) as usize * 3;
        assert_eq!(&p[h..h + 3], &[63, 63, 63]);
        assert_eq!(element_entry(99), GREY);
    }

    #[test]
    fn few_colours_are_exact() {
        // fewer colours than entries: each keeps its own entry
        let rgba = frame(|x, y| [(x / 20 * 16) as u8, (y / 20 * 25) as u8, 77]);
        let mut q = Quantizer::new(&white);
        let mut out = std::vec![0u8; W * H];
        q.convert(&rgba, &mut out, false);
        assert!(
            max_error(&q, &rgba, &out) <= 4,
            "{}",
            max_error(&q, &rgba, &out)
        );
        assert!(out.iter().all(|&o| o as usize >= FIXED));
    }

    #[test]
    fn smooth_shading_without_bands() {
        // a dark background with two shaded blobs, like a molecule picture
        let rgba = frame(|x, y| {
            let blob = |cx: f32, cy: f32| {
                let d = ((x as f32 - cx).powi(2) + (y as f32 - cy).powi(2)).sqrt();
                (1.0 - d / 60.0).max(0.0)
            };
            let a = blob(110.0, 100.0);
            let b = blob(210.0, 100.0);
            let r = 12.0 + 230.0 * a + 20.0 * b;
            let g = 14.0 + 120.0 * a + 190.0 * b;
            let bl = 30.0 + 40.0 * a + 200.0 * b;
            [r as u8, g as u8, bl as u8]
        });
        let mut q = Quantizer::new(&white);
        let mut out = std::vec![0u8; W * H];
        q.convert(&rgba, &mut out, false);
        let rough = max_error(&q, &rgba, &out);
        q.convert(&rgba, &mut out, true);
        let fine = max_error(&q, &rgba, &out);
        assert!(fine <= rough && fine <= 16, "{rough} {fine}");
    }

    #[test]
    fn text_draws_inside_the_screen() {
        let mut out = std::vec![0u8; W * H];
        let end = text(&mut out, 314, 196, b"HI", WHITE);
        assert_eq!(end, 326);
        assert!(out.contains(&WHITE));
        assert_eq!(text_width(b"ABC"), 18);
    }
}
