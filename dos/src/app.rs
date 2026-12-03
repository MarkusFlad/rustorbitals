//! The DOS application: keys, main loop and screen layout, independent of
//! the hardware (see [`Platform`]), so the same code runs under DOS, in the
//! Linux test harness and in the unit tests.
//!
//! Everything slow is done in small steps with the keyboard polled in
//! between: the Hartree-Fock calculation (`Viewer::compute_step`), the grid
//! (a few z layers at a time) and the full-quality picture (bands of rows).
//! While keys arrive, a quick preview (one ray per 3 x 3 pixels) is shown;
//! about a third of a second after the last key the full picture follows.

use alloc::vec::Vec;
use core::fmt::Write;

use rustorbitals::molecule::Species;
use rustorbitals::volume::{GridLimits, Mode};
use rustorbitals::{element_style, Viewer};

use crate::screen::{self, Quantizer, ACCENT, BAND, BLACK, GREY, H, W, WHITE};

/// What the keyboard can ask for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Key {
    /// Quit
    Esc,
    /// Rotate the camera
    Left,
    /// Rotate the camera
    Right,
    /// Tilt the camera
    Up,
    /// Tilt the camera
    Down,
    /// Closer
    ZoomIn,
    /// Further away
    ZoomOut,
    /// Next molecule in the list
    NextMolecule,
    /// Previous molecule in the list
    PrevMolecule,
    /// Density -> difference density -> orbital
    Mode,
    /// Next orbital (orbital mode)
    NextOrbital,
    /// Previous orbital (orbital mode)
    PrevOrbital,
    /// Camera back to the start
    Reset,
    /// Show or hide the key help
    Help,
}

/// The hardware (or its stand-in in tests).
pub trait Platform {
    /// The next key pressed, if any (does not wait).
    fn poll_key(&mut self) -> Option<Key>;
    /// A clock counting 18.2 ticks per second (the PC timer).
    fn ticks(&self) -> u32;
    /// Show the picture with its palette.
    ///
    /// # Arguments
    /// * `screen` – the picture, palette indices, `W * H` bytes.
    /// * `palette` – 6-bit DAC values (R, G, B) of the 256 entries.
    fn present(&mut self, screen: &[u8], palette: &[u8; 768]);
    /// Wait for something to happen (e.g. `hlt` until the next interrupt).
    fn idle(&mut self) {}
}

/// Order of the molecules in the DOS edition (indices into `rustorbitals::MOLECULES`),
/// from small to large as in the web page.
pub const ORDER: [usize; 16] = [0, 8, 1, 2, 3, 9, 4, 5, 10, 11, 12, 6, 14, 13, 15, 7];

/// Names shown on screen, by index into `rustorbitals::MOLECULES`.
const NAMES: [&str; 16] = [
    "H2 HYDROGEN",
    "H2O WATER",
    "NH3 AMMONIA",
    "CH4 METHANE",
    "C2H4 ETHYLENE",
    "H2CO FORMALDEHYDE",
    "C6H6 BENZENE",
    "H2SO4 SULFURIC ACID",
    "N2 NITROGEN",
    "CO2 CARBON DIOXIDE",
    "C3H6 CYCLOPROPANE",
    "B2H6 DIBORANE",
    "(H2O)2 WATER DIMER",
    "C8H8 CUBANE",
    "C4H4S THIOPHENE",
    "GLYCINE",
];

/// Grid resolution for a Pentium: about 120 000 points instead of 1.6
/// million (the pictures get a little softer, not wrong).
pub const DOS_GRID: GridLimits = GridLimits {
    points_across: 48,
    max_points: 120_000.0,
};

/// Primitive integral quartets per calculation step (short enough that the
/// keyboard stays responsive on a Pentium).
const STEP_BUDGET: usize = 8_000;
/// Rows per band of the full picture.
const BAND_ROWS: usize = 20;
/// Ticks without a key before the full picture is drawn (about 1/3 s).
const SETTLE_TICKS: u32 = 6;
/// Height of the status bands at the top and bottom.
const BAND_H: usize = 9;

/// A step of the demonstration (option D): show a molecule in a mode for a
/// while, then continue with the next step; quit after the last. Orbital
/// mode shows the HOMO.
#[derive(Clone, Copy)]
pub struct DemoStep {
    /// Index into `rustorbitals::MOLECULES`
    pub molecule: usize,
    /// Field shown
    pub mode: Mode,
}

/// The demonstration used by option D and the automatic tests: H2 density,
/// the lone pair of water (HOMO), the bent bonds of cyclopropane, the pi
/// bond of ethylene.
pub const DEMO: [DemoStep; 4] = [
    DemoStep {
        molecule: 0,
        mode: Mode::Density,
    },
    DemoStep {
        molecule: 1,
        mode: Mode::Orbital,
    },
    DemoStep {
        molecule: 10,
        mode: Mode::Difference,
    },
    DemoStep {
        molecule: 4,
        mode: Mode::Orbital,
    },
];

/// Text of up to 64 bytes, filled with `write!`.
struct Line {
    buf: [u8; 64],
    len: usize,
}

impl Line {
    fn new() -> Self {
        Line {
            buf: [0; 64],
            len: 0,
        }
    }
    fn as_bytes(&self) -> &[u8] {
        &self.buf[..self.len]
    }
}

impl Write for Line {
    fn write_str(&mut self, s: &str) -> core::fmt::Result {
        for &b in s.as_bytes() {
            if self.len < self.buf.len() {
                self.buf[self.len] = b;
                self.len += 1;
            }
        }
        Ok(())
    }
}

/// The application state.
pub struct App {
    viewer: Viewer,
    /// Position in [`ORDER`]
    pos: usize,
    screen: Vec<u8>,
    /// Adaptive palette of the picture
    quant: Quantizer,
    help: bool,
    /// The nuclei were drawn for the running calculation
    atoms_shown: bool,
    /// The full-quality picture is on screen
    full_done: bool,
    /// Tick of the last key that changed the picture
    last_key: u32,
    /// Messages for the end (shown by the loader after returning to DOS)
    pub log: Vec<u8>,
    demo: Option<(&'static [DemoStep], usize, u32)>,
    quit: bool,
}

impl App {
    /// A new application showing the first molecule.
    pub fn new() -> Self {
        let mut viewer = Viewer::new(W, H);
        viewer.grid_limits = (DOS_GRID, DOS_GRID);
        viewer.pixel_aspect = 1.2; // 320 x 200 on a 4:3 monitor
        let mut app = App {
            viewer,
            pos: 0,
            screen: alloc::vec![BLACK; W * H],
            quant: Quantizer::new(&|z| element_style(z).1),
            help: false,
            atoms_shown: false,
            full_done: false,
            last_key: 0,
            log: Vec::new(),
            demo: None,
            quit: false,
        };
        app.select(0);
        app
    }

    /// Run the given demonstration instead of waiting for keys.
    ///
    /// # Arguments
    /// * `steps` – what to show, in order.
    pub fn set_demo(&mut self, steps: &'static [DemoStep]) {
        self.demo = Some((steps, 0, 0));
        self.apply_demo_step(0);
    }

    fn apply_demo_step(&mut self, i: usize) {
        if let Some((steps, _, _)) = self.demo {
            let s = steps[i];
            if let Some(p) = ORDER.iter().position(|&m| m == s.molecule) {
                self.select(p);
            }
            self.viewer.params.mode = s.mode;
            self.demo = Some((steps, i, 0));
        }
    }

    fn select(&mut self, pos: usize) {
        self.pos = pos;
        self.viewer.set_molecule(ORDER[pos]);
        self.full_done = false;
        self.atoms_shown = false;
    }

    /// The palette of the picture (6-bit DAC values).
    pub fn palette(&self) -> &[u8; 768] {
        self.quant.palette()
    }

    /// The picture as palette indices (`W * H` bytes).
    pub fn screen(&self) -> &[u8] {
        &self.screen
    }

    /// The viewer (molecule, parameters, results).
    pub fn viewer(&mut self) -> &mut Viewer {
        &mut self.viewer
    }

    fn log_line(&mut self, s: &[u8]) {
        self.log.extend_from_slice(s);
        self.log.extend_from_slice(b"\r\n");
    }

    /// Carry out a key.
    fn handle(&mut self, key: Key, now: u32) {
        match key {
            Key::Esc => self.quit = true,
            Key::Left => self.viewer.camera.rotate(0.2, 0.0),
            Key::Right => self.viewer.camera.rotate(-0.2, 0.0),
            Key::Up => self.viewer.camera.rotate(0.0, 0.15),
            Key::Down => self.viewer.camera.rotate(0.0, -0.15),
            Key::ZoomIn => self.viewer.camera.zoom(0.9),
            Key::ZoomOut => self.viewer.camera.zoom(1.0 / 0.9),
            Key::Reset => self.viewer.reset_view(),
            Key::NextMolecule => self.select((self.pos + 1) % ORDER.len()),
            Key::PrevMolecule => self.select((self.pos + ORDER.len() - 1) % ORDER.len()),
            Key::Mode => {
                let m = &mut self.viewer.params.mode;
                *m = Mode::from_u32((m.to_u32() + 1) % 3);
            }
            Key::NextOrbital | Key::PrevOrbital => {
                let n = self.viewer.orbital_count();
                if n > 0 {
                    let o = self.viewer.params.orbital.min(n - 1);
                    self.viewer.params.orbital = if key == Key::NextOrbital {
                        (o + 1) % n
                    } else {
                        (o + n - 1) % n
                    };
                    self.viewer.params.mode = Mode::Orbital;
                }
            }
            Key::Help => self.help = !self.help,
        }
        self.full_done = false;
        self.last_key = now;
    }

    /// Main loop; returns when Escape is pressed or the demonstration ends.
    ///
    /// # Arguments
    /// * `p` – the hardware.
    pub fn run<P: Platform>(&mut self, p: &mut P) {
        self.log_line(b"rustorbitals for DOS");
        while !self.quit {
            // Keys first: they decide what the next steps are
            let mut changed = false;
            while let Some(k) = p.poll_key() {
                self.handle(k, p.ticks());
                changed = true;
            }
            if self.quit {
                break;
            }
            if !self.viewer.ready() {
                self.compute_step(p);
                continue;
            }
            if !self.viewer.volume_current() && !self.build_volume(p) {
                continue; // interrupted by a key
            }
            if changed && !self.full_done {
                self.draw_quick(p);
                continue;
            }
            let settled = p.ticks().wrapping_sub(self.last_key) >= SETTLE_TICKS;
            if !self.full_done && (settled || self.demo.is_some()) {
                self.draw_full(p);
                continue;
            }
            if self.full_done {
                if let Some((steps, i, held)) = self.demo {
                    // Hold each picture about 2 s, then the next step
                    if held >= 36 {
                        if i + 1 < steps.len() {
                            self.apply_demo_step(i + 1);
                        } else {
                            self.quit = true;
                        }
                    } else {
                        self.demo = Some((steps, i, held + 1));
                    }
                }
            }
            p.idle();
        }
        self.log_line(b"Bye!");
    }

    /// Compute and draw one molecule completely, without keys (for the
    /// test harness).
    ///
    /// # Arguments
    /// * `pos` – position in [`ORDER`].
    /// * `mode` – field to show.
    /// * `p` – the hardware stand-in (clock, presentation).
    pub fn still<P: Platform>(&mut self, pos: usize, mode: Mode, p: &mut P) {
        self.select(pos);
        self.viewer.params.mode = mode;
        while !self.viewer.ready() {
            self.compute_step(p);
        }
        while !self.viewer.volume_current() {
            self.build_volume(p);
        }
        while !self.full_done {
            self.draw_full(p);
        }
    }

    fn log_result(&mut self) {
        let mut l = Line::new();
        let name = NAMES[ORDER[self.pos]];
        let _ = write!(l, "{name}: ");
        match self.viewer.system() {
            Some(s) => {
                let _ = write!(
                    l,
                    "E = {:.5} Eh, {} iterations",
                    s.scf.total_energy, s.scf.iterations
                );
            }
            None => {
                let _ = write!(l, "model wave function");
            }
        }
        let line = l;
        self.log_line(line.as_bytes());
    }

    fn compute_step<P: Platform>(&mut self, p: &mut P) {
        if !self.atoms_shown {
            // Show the nuclei while the calculation runs
            self.render_rows(3, 0, H);
            self.atoms_shown = true;
        }
        let progress = self.viewer.compute_step(STEP_BUDGET);
        self.overlay(Some(("HARTREE-FOCK", progress)));
        p.present(&self.screen, self.quant.palette());
        if progress >= 1.0 {
            self.full_done = false;
            self.log_result();
        }
    }

    /// Build the volume a few layers at a time; false if a key interrupted.
    fn build_volume<P: Platform>(&mut self, p: &mut P) -> bool {
        let Some(grid) = self.viewer.volume_grid() else {
            return false;
        };
        let nz = grid.n[2];
        let mut data = Vec::with_capacity(grid.len());
        let chunk = 2;
        let mut k = 0;
        while k < nz {
            let k1 = (k + chunk).min(nz);
            data.extend_from_slice(&self.viewer.compute_layers(k, k1));
            k = k1;
            self.overlay(Some(("GRID", k as f32 / nz as f32)));
            p.present(&self.screen, self.quant.palette());
            if let Some(key) = p.poll_key() {
                self.handle(key, p.ticks());
                if !matches!(
                    key,
                    Key::Left
                        | Key::Right
                        | Key::Up
                        | Key::Down
                        | Key::ZoomIn
                        | Key::ZoomOut
                        | Key::Help
                        | Key::Reset
                ) {
                    return false; // the volume itself changes
                }
            }
        }
        self.viewer.set_volume_data(data);
        true
    }

    fn render_rows(&mut self, block: usize, y0: usize, y1: usize) {
        let fb = self.viewer.render_rows(block, y0, y1);
        // The palette follows the whole picture (the rows drawn so far and
        // the preview below them); the last band of a full picture also maps
        // every colour to its nearest entry
        let refine = block == 1 && y1 >= H;
        self.quant.convert(fb, &mut self.screen, refine);
    }

    fn draw_quick<P: Platform>(&mut self, p: &mut P) {
        self.render_rows(3, 0, H);
        self.overlay(None);
        p.present(&self.screen, self.quant.palette());
    }

    /// Full-quality picture in bands; stops early when a key arrives.
    fn draw_full<P: Platform>(&mut self, p: &mut P) {
        let mut y = 0;
        while y < H {
            let y1 = (y + BAND_ROWS).min(H);
            self.render_rows(1, y, y1);
            y = y1;
            self.overlay(None);
            p.present(&self.screen, self.quant.palette());
            if let Some(key) = p.poll_key() {
                self.handle(key, p.ticks());
                return;
            }
        }
        self.full_done = true;
    }

    /// Status bands, element legend and help on top of the picture.
    fn overlay(&mut self, progress: Option<(&str, f32)>) {
        let s = &mut self.screen;
        screen::fill(s, 0, 0, W, BAND_H, BAND);
        screen::fill(s, 0, H - BAND_H, W, BAND_H, BAND);

        // Top: molecule and what is shown, or the progress of a calculation
        let mut top = Line::new();
        let _ = write!(top, "{}", NAMES[ORDER[self.pos]]);
        let x = screen::text(s, 2, 1, top.as_bytes(), WHITE);
        let mut what = Line::new();
        match progress {
            Some((label, f)) => {
                let _ = write!(what, "  {label} {:3.0}%", f * 100.0);
                let end = screen::text(s, x, 1, what.as_bytes(), GREY);
                let bar_w = W.saturating_sub(end + 8);
                screen::fill(s, end + 4, 2, bar_w, 5, BLACK);
                screen::fill(s, end + 4, 2, (bar_w as f32 * f) as usize, 5, ACCENT);
            }
            None => {
                let v = &self.viewer;
                match v.params.mode {
                    Mode::Density => {
                        let _ = write!(what, "  DENSITY");
                    }
                    Mode::Difference => {
                        let _ = write!(what, "  DIFFERENCE DENSITY");
                    }
                    Mode::Orbital => {
                        let i = v.params.orbital.min(v.orbital_count().saturating_sub(1));
                        let (sp, n) = v.orbital_label(i);
                        let name = match sp {
                            Species::A1 => "A1",
                            Species::B1 => "B1",
                            Species::B2 => "B2",
                            Species::SigmaG => "SIGMA G",
                            Species::SigmaU => "SIGMA U*",
                            Species::Sigma => "SIGMA",
                            Species::Pi => "PI",
                            Species::Plain => "",
                        };
                        if name.is_empty() {
                            let _ = write!(what, "  MO {n}");
                        } else {
                            let _ = write!(what, "  {n}{name}");
                        }
                        if let Some(sys) = v.system() {
                            let _ = write!(what, " {:.3} EH", sys.scf.orbital_energies[i]);
                        }
                        let occ = v.occupied_count();
                        if i + 1 == occ {
                            let _ = write!(what, " HOMO");
                        } else if i == occ {
                            let _ = write!(what, " LUMO");
                        }
                    }
                }
                screen::text(s, x, 1, what.as_bytes(), GREY);
            }
        }

        // Bottom: elements with their colours, and the help key
        let mut zs: Vec<u32> = self.viewer.atom_positions().iter().map(|a| a.1).collect();
        zs.sort_unstable();
        zs.dedup();
        let mut x = 2;
        for z in zs {
            let (name, sym) = element_name(z);
            let c = screen::element_entry(z);
            screen::fill(s, x, H - BAND_H + 2, 5, 5, c);
            x += 7;
            x = screen::text(s, x, H - BAND_H + 1, sym, WHITE);
            x = screen::text(s, x + 3, H - BAND_H + 1, name, GREY) + 8;
        }
        let hint: &[u8] = b"H=HELP";
        screen::text(
            s,
            W - screen::text_width(hint) - 2,
            H - BAND_H + 1,
            hint,
            GREY,
        );

        if self.help {
            const LINES: [&[u8]; 9] = [
                b"ARROWS     ROTATE",
                b"+ -        ZOOM",
                b"PGUP PGDN  MOLECULE",
                b"M          DENSITY / DIFFERENCE / ORBITAL",
                b"O P        NEXT / PREVIOUS ORBITAL",
                b"R          RESET VIEW",
                b"H          HELP ON / OFF",
                b"ESC        QUIT",
                b"",
            ];
            let (bw, bh) = (262, 9 * 10 + 6);
            let (bx, by) = ((W - bw) / 2, (H - bh) / 2);
            screen::fill(s, bx, by, bw, bh, BAND);
            for (i, l) in LINES.iter().enumerate() {
                screen::text(s, bx + 8, by + 6 + i * 10, l, WHITE);
            }
        }
    }
}

impl Default for App {
    fn default() -> Self {
        Self::new()
    }
}

/// Element name and symbol for the legend.
fn element_name(z: u32) -> (&'static [u8], &'static [u8]) {
    match z {
        1 => (b"HYDROGEN", b"H"),
        5 => (b"BORON", b"B"),
        6 => (b"CARBON", b"C"),
        7 => (b"NITROGEN", b"N"),
        8 => (b"OXYGEN", b"O"),
        16 => (b"SULFUR", b"S"),
        _ => (b"?", b"?"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Plays a list of keys, one per poll, with a clock advancing per call.
    struct Sim {
        keys: Vec<Option<Key>>,
        clock: u32,
        frames: usize,
    }

    impl Platform for Sim {
        fn poll_key(&mut self) -> Option<Key> {
            self.clock += 1;
            if self.keys.is_empty() {
                None
            } else {
                self.keys.remove(0)
            }
        }
        fn ticks(&self) -> u32 {
            self.clock
        }
        fn present(&mut self, _screen: &[u8], _palette: &[u8; 768]) {
            self.frames += 1;
        }
    }

    #[test]
    fn demo_runs_to_the_end_and_logs() {
        let mut app = App::new();
        app.set_demo(&DEMO);
        let mut sim = Sim {
            keys: Vec::new(),
            clock: 0,
            frames: 0,
        };
        app.run(&mut sim);
        let log = std::string::String::from_utf8(app.log.clone()).unwrap();
        assert!(log.contains("Bye!"), "{log}");
        assert!(log.contains("H2O WATER: E = -74.96"), "{log}");
        assert!(sim.frames > 20);
        // The last picture (ethylene pi orbital) shows something
        let lit = app.screen()[BAND_H * W..(H - BAND_H) * W]
            .iter()
            .filter(|&&c| c != BLACK)
            .count();
        assert!(lit > 2000, "{lit}");
    }

    #[test]
    fn keys_change_molecule_mode_and_orbital() {
        let mut app = App::new();
        let keys = std::vec![
            Some(Key::NextMolecule), // N2
            Some(Key::NextMolecule), // H2O
            None,
            Some(Key::Mode),
            Some(Key::Mode), // orbital
            None,            // (orbital keys only count once the orbitals exist)
            Some(Key::PrevOrbital),
            Some(Key::Help),
            Some(Key::Left),
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            Some(Key::Esc),
        ];
        let mut sim = Sim {
            keys,
            clock: 0,
            frames: 0,
        };
        app.run(&mut sim);
        let v = app.viewer();
        assert_eq!(v.params.molecule, 1);
        assert_eq!(v.params.mode, Mode::Orbital);
        assert_eq!(v.params.orbital, 3); // one below the HOMO (1b1 = index 4)
        assert!(app.help);
    }
}
