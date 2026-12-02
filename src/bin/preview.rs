//! Native preview: runs every molecule, renders frames to PPM and prints
//! timings. Usage: `cargo run --release --bin preview <out_dir>`

use std::{fs, io::Write, time::Instant};

use rustorbitals::{volume::Mode, Viewer, MOLECULES, STEP_BUDGET};

fn save_ppm(path: &str, rgba: &[u8], w: usize, h: usize) {
    let mut f = fs::File::create(path).expect("create file");
    write!(f, "P6\n{w} {h}\n255\n").unwrap();
    let rgb: Vec<u8> = rgba.chunks(4).flat_map(|p| [p[0], p[1], p[2]]).collect();
    f.write_all(&rgb).unwrap();
}

fn main() {
    let out = std::env::args().nth(1).unwrap_or_else(|| ".".into());
    let (w, h) = (480, 480);
    let mut v = Viewer::new(w, h);
    for (mol, name) in MOLECULES.iter().enumerate() {
        v.set_molecule(mol);
        let t = Instant::now();
        let mut steps = 0;
        let mut worst = 0.0f64;
        loop {
            let ts = Instant::now();
            let p = v.compute_step(STEP_BUDGET);
            worst = worst.max(ts.elapsed().as_secs_f64());
            steps += 1;
            if p >= 1.0 {
                break;
            }
        }
        let t_calc = t.elapsed();
        let energy = v.system().map(|s| (s.scf.total_energy, s.scf.iterations));
        println!(
            "{name:5} calc {t_calc:>8.1?} in {steps:3} steps (max {:.0} ms/step)  {energy:?}",
            worst * 1e3
        );
        for (mode, tag) in [
            (Mode::Density, "density"),
            (Mode::Difference, "difference"),
            (Mode::Orbital, "homo"),
        ] {
            v.params.mode = mode;
            let t = Instant::now();
            let integral = v.volume().integral;
            let t_grid = t.elapsed();
            let t = Instant::now();
            let fb = v.render(1).to_vec();
            println!(
                "      {tag:10} ∫ {integral:+8.3}  grid {t_grid:>8.1?}  render {:>8.1?}",
                t.elapsed()
            );
            // File-safe name: "(H2O)2" would read like H2O2 without brackets
            let file = if *name == "(H2O)2" { "H2O_dimer" } else { name };
            save_ppm(&format!("{out}/{file}_{tag}.ppm"), &fb, w, h);
        }
        v.params.mode = Mode::Density;
    }
}
