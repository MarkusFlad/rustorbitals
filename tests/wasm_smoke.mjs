// Smoke test for the WebAssembly build: loads rustorbitals.wasm without any
// imports (exactly like the web page), runs every molecule and checks
// energies, normalisation and that frames actually show something. With a
// second module (the SIMD build) it runs the same checks on it and requires
// identical frames from both, since vectorisation must not change results.
// Usage: node tests/wasm_smoke.mjs rustorbitals.wasm [rustorbitals_simd.wasm]
import { readFile } from "node:fs/promises";

let failed = false;
function check(ok, what) {
  console.log(`${ok ? "ok  " : "FAIL"} ${what}`);
  if (!ok) failed = true;
}

const W = 96, H = 96;

// STO-3G reference energies (hartree) at the built-in geometries
const molecules = [
  [1, "H2O", -74.9629, 10],
  [2, "NH3", -55.4540, 10],
  [3, "CH4", -39.7268, 10],
  [4, "C2H4", -77.0721, 16],
  [5, "H2CO", -112.3538, 16],
  [6, "C6H6", -227.8906, 42],
  // regression values of the native build (no literature value in STO-3G
  // at exactly these geometries)
  [7, "H2SO4", -689.2356, 50],
  [8, "N2", -107.4960, 14],
  [9, "CO2", -185.0647, 22],
  [10, "C3H6", -115.6655, 24],
  [11, "B2H6", -52.1631, 16],
  [12, "(H2O)2", -149.9341, 20],
  [13, "C8H8", -303.7800, 56],
  [14, "C4H4S", -545.0881, 44],
  [15, "Glycine", -279.1137, 40],
];

// Runs all checks on one module; returns frames for comparison between builds
async function smoke(path) {
  const bytes = await readFile(path);
  console.log(`\n== ${path} (${bytes.length} bytes)`);
  const x = (await WebAssembly.instantiate(bytes, {})).instance.exports;
  const frames = [];
  x.mol_init(W, H);
  const frame = () => {
    const ptr = x.mol_render(1); // may grow the memory: pointer first
    const f = new Uint8Array(x.memory.buffer, ptr, W * H * 4).slice();
    frames.push(f);
    return f;
  };
  // Pixels clearly brighter than the dark background
  const lit = () => {
    const f = frame();
    let n = 0;
    for (let i = 0; i < f.length; i += 4) if (f[i] + f[i + 1] + f[i + 2] > 150) n++;
    return n;
  };
  // Volume build time (the part SIMD speeds up)
  const timedIntegral = () => {
    const t0 = performance.now();
    const v = x.mol_integral();
    return [v, performance.now() - t0];
  };

  let [n, ms] = timedIntegral();
  check(Math.abs(n - 2) < 0.05, `H2 density integrates to ${n.toFixed(3)} electrons (grid ${ms.toFixed(0)} ms)`);
  check(lit() > 500, "H2 frame shows the density");

  for (const [id, name, reference, electrons] of molecules) {
    x.mol_set_molecule(id);
    check(x.mol_ready() === 0, `${name}: calculation pending after selection`);
    const t0 = performance.now();
    let steps = 1;
    while (x.mol_compute_step() < 1) steps++;
    const scfMs = performance.now() - t0;
    const e = x.mol_total_energy();
    check(Math.abs(e - reference) < 1e-3,
          `${name}: E = ${e.toFixed(5)} Eh (${steps} steps, ${scfMs.toFixed(0)} ms)`);
    x.mol_set_mode(0);
    [n, ms] = timedIntegral();
    // The grid cannot resolve very compact cores (S 1s): allow 1 %
    check(Math.abs(n - electrons) < 0.01 * electrons, `${name}: ${n.toFixed(2)} electrons (grid ${ms.toFixed(0)} ms)`);
    x.mol_set_mode(2);
    [n, ms] = timedIntegral();
    check(Math.abs(n - 1) < 0.03, `${name}: HOMO normalised (${n.toFixed(3)}, grid ${ms.toFixed(0)} ms)`);
    check(lit() > 500, `${name}: HOMO visible`);
    x.mol_set_mode(0);
  }

  // Work sharing as done by the Web Workers: a second instance takes over
  // state and SCF result, computes the volume in bands and draws bands of
  // rows; the result must equal the serial frame of the first instance.
  const y = (await WebAssembly.instantiate(bytes, {})).instance.exports;
  y.mol_init(1, 1);
  x.mol_set_molecule(4); // ethylene
  while (x.mol_compute_step() < 1) {}
  x.mol_set_mode(2);
  x.mol_rotate(40, 15);
  const serial = frame();

  const len0 = x.mol_state_export();
  let ptr = x.mol_f64_buffer();
  let src = new Float64Array(x.memory.buffer, ptr, len0).slice();
  // Get pointers before creating views: a call may grow the memory
  ptr = y.mol_f64_reserve(len0);
  new Float64Array(y.memory.buffer, ptr, len0).set(src);
  check(y.mol_state_import() === 1, "state handed over");
  const len = x.mol_system_export();
  ptr = x.mol_f64_buffer();
  src = new Float64Array(x.memory.buffer, ptr, len).slice();
  ptr = y.mol_f64_reserve(len);
  new Float64Array(y.memory.buffer, ptr, len).set(src);
  check(y.mol_system_import() === 1 && y.mol_ready() === 1, "SCF result handed over");

  const nz = y.mol_volume_layers(), layer = y.mol_volume_layer_len();
  const full = new Float32Array(nz * layer);
  for (let k0 = 0; k0 < nz; k0 += 7) {
    const k1 = Math.min(nz, k0 + 7);
    ptr = y.mol_volume_compute(k0, k1);
    full.set(new Float32Array(y.memory.buffer, ptr, (k1 - k0) * layer), k0 * layer);
  }
  ptr = y.mol_volume_reserve();
  new Float32Array(y.memory.buffer, ptr, full.length).set(full);
  check(y.mol_volume_commit() === 1 && y.mol_volume_current() === 1, "volume assembled from bands");

  const banded = new Uint8Array(W * H * 4);
  for (let y0 = 0; y0 < H; y0 += 18) {
    const y1 = Math.min(H, y0 + 18);
    ptr = y.mol_render_rows(1, y0, y1);
    banded.set(new Uint8Array(y.memory.buffer, ptr + y0 * W * 4, (y1 - y0) * W * 4), y0 * W * 4);
  }
  check(banded.every((v, i) => v === serial[i]), "frame from bands equals the serial frame");
  return frames;
}

const paths = process.argv.slice(2);
const results = [];
for (const p of paths) results.push(await smoke(p));
if (results.length === 2) {
  console.log("\n== comparing both builds");
  const [a, b] = results;
  const same = a.length === b.length && a.every((f, i) => f.every((v, j) => v === b[i][j]));
  check(same, `all ${a.length} frames identical in both builds`);
}

if (failed) process.exit(1);
console.log("\nall checks passed");
