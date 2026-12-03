// Glue: load the wasm module, copy its framebuffer to the canvas and forward
// input. All physics, quantum chemistry and rendering live in Rust.
//
// Frames can be shared between Web Workers (worker.js), each running its own
// single-threaded instance of the module: the volume is computed in bands of
// z layers, assembled here and handed to every worker, then each worker draws
// bands of rows. The main thread keeps one instance for the UI state, the
// Hartree-Fock calculation and as a serial fallback.
"use strict";

// Render resolution follows the canvas size, capped so a frame stays fast
// on large or high-DPI screens; the browser scales the image up smoothly.
const MAX_PIXELS = 360000;
let W = 480, H = 480;
const BOHR_IN_ANGSTROM = 0.529177;
const $ = (id) => document.getElementById(id);
const SPECIES = ["a₁", "b₁", "b₂", "σg", "σu*", "σ", "π", ""];

async function compileWasm(url) {
  try {
    return await WebAssembly.compileStreaming(fetch(url));
  } catch {
    // Fallback for servers that do not send application/wasm
    return await WebAssembly.compile(await (await fetch(url)).arrayBuffer());
  }
}

// A set of workers that take tasks one at a time from a shared queue, so
// fast and slow cores (phones) both stay busy.
class Pool {
  constructor(module, size) {
    this.module = module;
    this.workers = [];
    this.size = size;
    this.handler = null;
  }

  async start() {
    const ready = [];
    for (let i = 0; i < this.size; i++) {
      const w = new Worker("worker.js");
      ready.push(new Promise((resolve, reject) => {
        w.onmessage = (e) => (e.data.type === "ready" ? resolve() : reject(e.data));
        w.onerror = reject;
      }));
      w.postMessage({ type: "init", module: this.module });
      this.workers.push(w);
    }
    await Promise.all(ready);
    for (const w of this.workers) {
      w.onmessage = (e) => this.handler && this.handler(w, e.data);
    }
  }

  broadcast(msg) {
    for (const w of this.workers) w.postMessage(msg);
  }

  // Run all tasks; `onResult(task, reply)` is called for each reply.
  run(tasks, onResult) {
    return new Promise((resolve, reject) => {
      if (tasks.length === 0) return resolve();
      let next = 0, done = 0;
      const give = (w) => {
        if (next < tasks.length) {
          w.task = tasks[next++];
          w.postMessage(w.task);
        }
      };
      this.handler = (w, reply) => {
        onResult(w.task, reply);
        if (++done === tasks.length) resolve();
        else give(w);
      };
      for (const w of this.workers) {
        w.onerror = (err) => reject(err);
        give(w);
      }
    });
  }
}

// Tiny module with one SIMD instruction (i8x16.splat): valid only where the
// browser supports WebAssembly SIMD
const simdSupported = WebAssembly.validate(new Uint8Array([
  0, 97, 115, 109, 1, 0, 0, 0, 1, 5, 1, 96, 0, 1, 123, 3, 2, 1, 0, 10, 8, 1, 6, 0, 65, 0, 253, 15, 11,
]));
// Both builds compute identical results; the SIMD one is faster
const wasmFile = simdSupported ? "rustorbitals_simd.wasm" : "rustorbitals.wasm";

compileWasm(wasmFile).then(async (module) => {
  const instance = await WebAssembly.instantiate(module, {});
  const x = instance.exports;
  const canvas = $("view");
  const ctx = canvas.getContext("2d");
  x.mol_init(W, H);
  let molecule = 0; // index: 0 H2, 1 H2O, 2 NH3, 3 CH4, 4 C2H4, 5 H2CO, 6 C6H6

  // --- workers: as many as there are cores (up to 8); "Cores" can turn
  // them off. Without workers everything runs on this thread.
  const cores = Math.min(8, navigator.hardwareConcurrency || 1);
  let pool = null, useWorkers = true, systemDirty = true;
  try { useWorkers = localStorage.getItem("rustorbitals.cores") !== "1"; } catch {}
  $("cores").options[0].text = `All (${cores})`;
  $("cores").value = useWorkers ? "all" : "1";
  $("cores").onchange = (e) => {
    useWorkers = e.target.value !== "1";
    try { localStorage.setItem("rustorbitals.cores", useWorkers ? "all" : "1"); } catch {}
    redraw();
  };
  if (cores > 1 && typeof Worker !== "undefined") {
    const p = new Pool(module, cores);
    p.start().then(() => { pool = p; redraw(); })
      .catch((err) => console.warn("workers unavailable, rendering on one core:", err));
  }
  const parallel = () => pool !== null && useWorkers;
  const engineText = () => (simdSupported ? "WebAssembly SIMD" : "WebAssembly") +
    ` · ${parallel() ? pool.size + " workers" : "1 core"}`;

  // Hand the viewer state (and a new Hartree-Fock result) to all workers
  function syncWorkers() {
    // Always take the pointer before creating a view: calls may grow memory
    const n = x.mol_state_export();
    let ptr = x.mol_f64_buffer();
    pool.broadcast({ type: "state", data: new Float64Array(x.memory.buffer, ptr, n).slice() });
    if (systemDirty) {
      const len = x.mol_system_export();
      ptr = x.mol_f64_buffer();
      if (len > 0) {
        pool.broadcast({ type: "system", data: new Float64Array(x.memory.buffer, ptr, len).slice() });
      }
      systemDirty = false;
    }
  }

  // Volume in bands of layers on the workers, assembled here and installed
  // in this instance (for statistics) and in every worker (for drawing)
  async function buildVolume() {
    const nz = x.mol_volume_layers(), layer = x.mol_volume_layer_len();
    const full = new Float32Array(nz * layer);
    const step = Math.max(1, Math.ceil(nz / (pool.size * 4)));
    const tasks = [];
    for (let k0 = 0; k0 < nz; k0 += step) tasks.push({ type: "layers", k0, k1: Math.min(nz, k0 + step) });
    await pool.run(tasks, (task, reply) => full.set(reply.data, task.k0 * layer));
    const ptr = x.mol_volume_reserve();
    new Float32Array(x.memory.buffer, ptr, full.length).set(full);
    x.mol_volume_commit();
    pool.broadcast({ type: "volume", data: full });
  }

  let frameBuf = null;
  async function parallelFrame(block) {
    syncWorkers();
    if (!x.mol_volume_current()) await buildVolume();
    if (!frameBuf || frameBuf.length !== W * H * 4) frameBuf = new Uint8ClampedArray(W * H * 4);
    // Bands are multiples of 6 rows so they fit block sizes 1, 2 and 3
    const band = Math.max(6, Math.ceil(H / (pool.size * 3) / 6) * 6);
    const tasks = [];
    for (let y0 = 0; y0 < H; y0 += band) {
      tasks.push({ type: "rows", block, y0, y1: Math.min(H, y0 + band), width: W });
    }
    const [w, h] = [W, H];
    await pool.run(tasks, (task, reply) => frameBuf.set(reply.data, task.y0 * w * 4));
    if (w === W && h === H) ctx.putImageData(new ImageData(frameBuf, W, H), 0, 0);
  }

  // --- rendering: fast block preview while interacting, full frame when idle
  let frameQueued = false, idleTimer = 0;
  function blit(block) {
    const ptr = x.mol_render(block);
    // Re-create the view each time: wasm memory may have grown
    const pixels = new Uint8ClampedArray(x.memory.buffer, ptr, W * H * 4);
    ctx.putImageData(new ImageData(pixels, W, H), 0, 0);
  }

  // One frame at a time; a request during a frame replaces older ones
  let busy = false, queued = 0;
  async function requestFrame(block) {
    queued = block;
    if (busy) return;
    busy = true;
    while (queued) {
      const b = queued;
      queued = 0;
      try {
        if (parallel() && x.mol_ready()) await parallelFrame(b);
        else blit(b);
      } catch (err) {
        console.warn("worker frame failed, falling back to one core:", err);
        pool = null;
        blit(b);
      }
      showStats();
    }
    busy = false;
  }
  // Pixel block size while interacting (3 = 1/3 resolution ... 1 = full);
  // remembered per browser where storage is available
  let dragBlock = 3;
  try { dragBlock = +(localStorage.getItem("rustorbitals.dragBlock") || 3); } catch {}
  if (![1, 2, 3].includes(dragBlock)) dragBlock = 3;
  $("drag-quality").value = dragBlock;
  $("drag-quality").onchange = (e) => {
    dragBlock = +e.target.value;
    try { localStorage.setItem("rustorbitals.dragBlock", dragBlock); } catch {}
  };

  function redraw() {
    if (!frameQueued) {
      frameQueued = true;
      requestAnimationFrame(() => { frameQueued = false; requestFrame(dragBlock); });
    }
    clearTimeout(idleTimer);
    // The full frame after interaction is only needed for reduced previews
    if (dragBlock > 1) idleTimer = setTimeout(() => requestFrame(1), 180);
  }

  // --- follow the size of the view area
  function fitCanvas() {
    const rect = $("stage").getBoundingClientRect();
    if (rect.width < 1 || rect.height < 1) return;
    const dpr = window.devicePixelRatio || 1;
    const scale = Math.min(dpr, Math.sqrt(MAX_PIXELS / (rect.width * rect.height)));
    const w = Math.max(1, Math.round(rect.width * scale));
    const h = Math.max(1, Math.round(rect.height * scale));
    if (w === W && h === H) return;
    W = w; H = h;
    canvas.width = W;
    canvas.height = H;
    x.mol_resize(W, H);
    redraw();
  }
  new ResizeObserver(fitCanvas).observe($("stage"));

  // --- info panel and dynamic controls
  const swatch = (c) => `<span style="background:${c}"></span>`;
  const legends = [
    swatch("#fde725") + "0.25" + swatch("#35b779") + "0.1" + swatch("#31688e") + "0.025" +
      swatch("#7846aa") + "0.005 e/bohr³",
    swatch("#d72828") + "charge gained" + swatch("#2850d7") + "charge lost",
    swatch("#f08228") + "ψ > 0" + swatch("#1ea0aa") + "ψ < 0 (|ψ| = 0.15 and 0.06)",
  ];

  function orbitalName(i) {
    const code = x.mol_orbital_label(i), n = code & 255, sp = code >> 8;
    return sp === 7 ? `MO ${n}` : `${n}${SPECIES[sp]}`;
  }

  // --- Hartree-Fock runs in small steps so the page stays responsive
  let computing = false;
  function pump() {
    const p = x.mol_compute_step();
    $("progress-bar").style.width = `${Math.round(p * 100)}%`;
    if (p < 1) {
      $("method").textContent = `Hartree-Fock: computing integrals … ${Math.round(p * 100)} %`;
      setTimeout(pump, 0);
    } else {
      computing = false;
      systemDirty = true;
      $("progress").classList.add("hidden");
      syncControls();
      redraw();
    }
  }
  function compute() {
    if (x.mol_ready()) return;
    if (!computing) {
      computing = true;
      $("progress").classList.remove("hidden");
      blit(2); // shows the nuclei while the calculation runs
      pump();
    }
  }

  function fillOrbitals() {
    const sel = $("orbital");
    const n = x.mol_orbital_count(), occ = x.mol_occupied_count();
    sel.innerHTML = "";
    for (let i = 0; i < n; i++) {
      let text = orbitalName(i);
      const e = x.mol_orbital_energy(i);
      if (!Number.isNaN(e)) text += `  ${e.toFixed(3)} Eₕ`;
      text += i < occ ? (i === occ - 1 ? "  (HOMO)" : "  occupied") :
                        (i === occ ? "  (LUMO)" : "  empty");
      sel.add(new Option(text, i));
    }
    sel.value = x.mol_orbital();
  }

  // Element names for the legend of the nuclei (colours come from Rust)
  const ELEMENTS = { 1: ["H", "hydrogen"], 5: ["B", "boron"], 6: ["C", "carbon"],
                     7: ["N", "nitrogen"], 8: ["O", "oxygen"], 16: ["S", "sulfur"] };
  function showAtomLegend() {
    const counts = new Map();
    for (let i = 0; i < x.mol_atom_count(); i++) {
      const z = x.mol_atom_z(i);
      counts.set(z, (counts.get(z) || 0) + 1);
    }
    $("atoms").innerHTML = [...counts.keys()].sort((a, b) => a - b).map((z) => {
      const [sym, name] = ELEMENTS[z] || [`Z=${z}`, ""];
      const color = "#" + x.mol_element_color(z).toString(16).padStart(6, "0");
      return `<span style="background:${color};border-radius:50%"></span>${sym} ${name} ×${counts.get(z)}`;
    }).join("");
  }

  function syncControls() {
    const mode = +$("mode").value;
    showAtomLegend();
    document.querySelectorAll(".h2-only").forEach((e) => e.classList.toggle("hidden", molecule !== 0));
    document.querySelectorAll(".h2o-only").forEach((e) => e.classList.toggle("hidden", molecule !== 1));
    document.querySelectorAll(".orbital-only").forEach((e) => e.classList.toggle("hidden", mode !== 2));
    if (!x.mol_ready()) {
      $("stats").textContent = "";
      $("legend").innerHTML = legends[mode];
      return;
    }
    if (molecule === 0) {
      const r = x.mol_distance(), z = x.mol_zeta();
      $("distance").value = r;
      $("zeta").value = z;
      $("distance-value").textContent = `${r.toFixed(2)} a₀`;
      $("zeta-value").textContent = z.toFixed(3);
      $("method").textContent = (+$("model").value === 0 ? "Heitler-London" : "LCAO-MO") +
        " with Slater 1s orbitals" + (mode === 2 ? " (orbitals shown as LCAO σg/σu*)" : "");
      statsPrefix = `R = ${(r * BOHR_IN_ANGSTROM).toFixed(3)} Å · overlap S = ${x.mol_overlap().toFixed(3)}`;
    } else {
      if (molecule === 1) {
        const oh = x.mol_oh(), a = x.mol_angle();
        $("oh").value = oh;
        $("angle").value = a;
        $("oh-value").textContent = `${(oh * BOHR_IN_ANGSTROM).toFixed(3)} Å`;
        $("angle-value").textContent = `${a.toFixed(1)}°`;
      }
      $("method").textContent = `Hartree-Fock (RHF/STO-3G, ${x.mol_basis_size()} basis functions): ` +
        `E = ${x.mol_total_energy().toFixed(5)} Eₕ`;
      statsPrefix = `${x.mol_occupied_count() * 2} electrons`;
    }
    if (mode === 2) fillOrbitals();
    $("legend").innerHTML = legends[mode];
    showStats();
  }

  // The check value needs the volume; it is shown once a frame has built it
  // (asking for it earlier would build the volume here on one core)
  let statsPrefix = "";
  function showStats() {
    $("engine").textContent = `Engine: ${engineText()}`;
    if (!x.mol_ready()) return;
    let check = "…";
    if (x.mol_volume_current()) {
      check = (+$("mode").value === 2 ? "∫ψ² dV = " : "∫ field dV = ") + x.mol_integral().toFixed(3);
    }
    $("stats").textContent = `${statsPrefix} · ${check}`;
  }

  const update = (fn) => (e) => { fn(e); compute(); syncControls(); redraw(); };
  // Sliders: coarse grid while dragging, full grid on release
  const slider = (id, setter) => {
    $(id).oninput = update((e) => { x.mol_set_draft(1); setter(+e.target.value); });
    $(id).onchange = update(() => x.mol_set_draft(0));
  };

  $("molecule").onchange = update((e) => {
    molecule = +e.target.value;
    x.mol_set_molecule(molecule);
  });
  $("model").onchange = update((e) => x.mol_set_model(+e.target.value));
  $("mode").onchange = update((e) => x.mol_set_mode(+e.target.value));
  $("orbital").onchange = update((e) => x.mol_set_orbital(+e.target.value));
  $("reset").onclick = update(() => x.mol_reset_view());
  slider("distance", x.mol_set_distance);
  slider("zeta", x.mol_set_zeta);
  slider("oh", x.mol_set_oh);
  slider("angle", x.mol_set_angle);

  // --- pointer input: one pointer rotates, two pointers pinch-zoom
  const pointers = new Map();
  let pinchDist = 0;
  const spread = () => {
    const [a, b] = [...pointers.values()];
    return Math.hypot(a.x - b.x, a.y - b.y);
  };
  canvas.addEventListener("pointerdown", (e) => {
    canvas.setPointerCapture(e.pointerId);
    pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
    if (pointers.size === 2) pinchDist = spread();
  });
  canvas.addEventListener("pointermove", (e) => {
    const p = pointers.get(e.pointerId);
    if (!p) return;
    if (pointers.size === 1) {
      x.mol_rotate(e.clientX - p.x, e.clientY - p.y);
    }
    p.x = e.clientX; p.y = e.clientY;
    if (pointers.size === 2) {
      const d = spread();
      if (pinchDist > 0) x.mol_zoom(pinchDist / d);
      pinchDist = d;
    }
    redraw();
  });
  const release = (e) => { pointers.delete(e.pointerId); pinchDist = 0; };
  canvas.addEventListener("pointerup", release);
  canvas.addEventListener("pointercancel", release);
  canvas.addEventListener("wheel", (e) => {
    e.preventDefault();
    x.mol_zoom(Math.exp(e.deltaY * 0.001));
    redraw();
  }, { passive: false });

  fitCanvas();
  syncControls();
  requestFrame(1);
}).catch((err) => {
  document.body.insertAdjacentHTML("beforeend",
    `<p style="color:#f88">Could not load ${wasmFile}: ${err}</p>`);
});
