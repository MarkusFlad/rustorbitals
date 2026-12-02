// Minimal glue: load the wasm module, copy its framebuffer to the canvas and
// forward input. All physics, quantum chemistry and rendering live in Rust.
"use strict";

// Render resolution follows the canvas size, capped so a frame stays fast
// on large or high-DPI screens; the browser scales the image up smoothly.
const MAX_PIXELS = 360000;
let W = 480, H = 480;
const BOHR_IN_ANGSTROM = 0.529177;
const $ = (id) => document.getElementById(id);
const SPECIES = ["a₁", "b₁", "b₂", "σg", "σu*", "σ", "π", ""];

async function loadWasm(url) {
  try {
    return (await WebAssembly.instantiateStreaming(fetch(url), {})).instance;
  } catch {
    // Fallback for servers that do not send application/wasm
    const bytes = await (await fetch(url)).arrayBuffer();
    return (await WebAssembly.instantiate(bytes, {})).instance;
  }
}

loadWasm("rustorbitals.wasm").then((instance) => {
  const x = instance.exports;
  const canvas = $("view");
  const ctx = canvas.getContext("2d");
  x.mol_init(W, H);
  let molecule = 0; // index: 0 H2, 1 H2O, 2 NH3, 3 CH4, 4 C2H4, 5 H2CO, 6 C6H6

  // --- rendering: fast block preview while interacting, full frame when idle
  let frameQueued = false, idleTimer = 0;
  function blit(block) {
    const ptr = x.mol_render(block);
    // Re-create the view each time: wasm memory may have grown
    const pixels = new Uint8ClampedArray(x.memory.buffer, ptr, W * H * 4);
    ctx.putImageData(new ImageData(pixels, W, H), 0, 0);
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
      requestAnimationFrame(() => { frameQueued = false; blit(dragBlock); });
    }
    clearTimeout(idleTimer);
    // The full frame after interaction is only needed for reduced previews
    if (dragBlock > 1) idleTimer = setTimeout(() => blit(1), 180);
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

  function syncControls() {
    const mode = +$("mode").value;
    document.querySelectorAll(".h2-only").forEach((e) => e.classList.toggle("hidden", molecule !== 0));
    document.querySelectorAll(".h2o-only").forEach((e) => e.classList.toggle("hidden", molecule !== 1));
    document.querySelectorAll(".orbital-only").forEach((e) => e.classList.toggle("hidden", mode !== 2));
    if (!x.mol_ready()) {
      $("stats").textContent = "";
      $("legend").innerHTML = legends[mode];
      return;
    }
    const check = mode === 2 ? `∫ψ² dV = ${x.mol_integral().toFixed(3)}`
                             : `∫ field dV = ${x.mol_integral().toFixed(3)}`;
    if (molecule === 0) {
      const r = x.mol_distance(), z = x.mol_zeta();
      $("distance").value = r;
      $("zeta").value = z;
      $("distance-value").textContent = `${r.toFixed(2)} a₀`;
      $("zeta-value").textContent = z.toFixed(3);
      $("method").textContent = (+$("model").value === 0 ? "Heitler-London" : "LCAO-MO") +
        " with Slater 1s orbitals" + (mode === 2 ? " (orbitals shown as LCAO σg/σu*)" : "");
      $("stats").textContent =
        `R = ${(r * BOHR_IN_ANGSTROM).toFixed(3)} Å · overlap S = ${x.mol_overlap().toFixed(3)} · ${check}`;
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
      $("stats").textContent = `${x.mol_occupied_count() * 2} electrons · ${check}`;
    }
    if (mode === 2) fillOrbitals();
    $("legend").innerHTML = legends[mode];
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
  blit(1);
}).catch((err) => {
  document.body.insertAdjacentHTML("beforeend",
    `<p style="color:#f88">Could not load rustorbitals.wasm: ${err}</p>`);
});
