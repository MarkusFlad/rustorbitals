// Smoke test for the WebAssembly build: loads rustorbitals.wasm without any
// imports (exactly like the web page), runs every molecule and checks
// energies, normalisation and that frames actually show something.
// Usage: node tests/wasm_smoke.mjs path/to/rustorbitals.wasm
import { readFile } from "node:fs/promises";

const bytes = await readFile(process.argv[2]);
const { instance } = await WebAssembly.instantiate(bytes, {});
const x = instance.exports;

let failed = false;
function check(ok, what) {
  console.log(`${ok ? "ok  " : "FAIL"} ${what}`);
  if (!ok) failed = true;
}

const W = 96, H = 96;
x.mol_init(W, H);
// Pixels clearly brighter than the dark background
const lit = () => {
  const ptr = x.mol_render(1); // may grow the memory: pointer first
  const f = new Uint8Array(x.memory.buffer, ptr, W * H * 4);
  let n = 0;
  for (let i = 0; i < f.length; i += 4) if (f[i] + f[i + 1] + f[i + 2] > 150) n++;
  return n;
};

check(Math.abs(x.mol_integral() - 2) < 0.05, `H2 density integrates to ${x.mol_integral().toFixed(3)} electrons`);
check(lit() > 500, "H2 frame shows the density");

// STO-3G reference energies (hartree) at the built-in geometries
const molecules = [
  [1, "H2O", -74.9629, 10],
  [2, "NH3", -55.4540, 10],
  [3, "CH4", -39.7268, 10],
  [4, "C2H4", -77.0721, 16],
  [5, "H2CO", -112.3538, 16],
  [6, "C6H6", -227.8906, 42],
];
for (const [id, name, reference, electrons] of molecules) {
  x.mol_set_molecule(id);
  check(x.mol_ready() === 0 || id === 1, `${name}: calculation pending after selection`);
  const t0 = performance.now();
  let steps = 1;
  while (x.mol_compute_step() < 1) steps++;
  const ms = performance.now() - t0;
  const e = x.mol_total_energy();
  check(Math.abs(e - reference) < 1e-3,
        `${name}: E = ${e.toFixed(5)} Eh (${steps} steps, ${ms.toFixed(0)} ms)`);
  x.mol_set_mode(0);
  check(Math.abs(x.mol_integral() - electrons) < 0.1, `${name}: ${x.mol_integral().toFixed(2)} electrons`);
  x.mol_set_mode(2);
  check(Math.abs(x.mol_integral() - 1) < 0.03, `${name}: HOMO normalised (${x.mol_integral().toFixed(3)})`);
  check(lit() > 500, `${name}: HOMO visible`);
  x.mol_set_mode(0);
}

// Work sharing as done by the Web Workers: a second instance takes over
// state and SCF result, computes the volume in bands and draws bands of
// rows; the result must equal the serial frame of the first instance.
{
  const y = (await WebAssembly.instantiate(bytes, {})).instance.exports;
  y.mol_init(1, 1);
  x.mol_set_molecule(4); // ethylene
  while (x.mol_compute_step() < 1) {}
  x.mol_set_mode(2);
  x.mol_rotate(40, 15);
  let ptr = x.mol_render(1);
  const serial = new Uint8Array(x.memory.buffer, ptr, W * H * 4).slice();

  const n = x.mol_state_export();
  let src = new Float64Array(x.memory.buffer, x.mol_f64_buffer(), n).slice();
  // Get pointers before creating views: a call may grow the memory
  ptr = y.mol_f64_reserve(n);
  new Float64Array(y.memory.buffer, ptr, n).set(src);
  check(y.mol_state_import() === 1, "state handed over");
  const len = x.mol_system_export();
  src = new Float64Array(x.memory.buffer, x.mol_f64_buffer(), len).slice();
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

  const frame = new Uint8Array(W * H * 4);
  for (let y0 = 0; y0 < H; y0 += 18) {
    const y1 = Math.min(H, y0 + 18);
    ptr = y.mol_render_rows(1, y0, y1);
    frame.set(new Uint8Array(y.memory.buffer, ptr + y0 * W * 4, (y1 - y0) * W * 4), y0 * W * 4);
  }
  check(frame.every((v, i) => v === serial[i]), "frame from bands equals the serial frame");
}

if (failed) process.exit(1);
console.log("all checks passed");
