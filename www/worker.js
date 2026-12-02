// Web Worker with its own instance of rustorbitals.wasm. The page sends the
// viewer state, the Hartree-Fock result and the volume, and hands out work:
// bands of volume layers or bands of image rows. The Rust code itself stays
// single-threaded; this file only moves data in and out of linear memory.
"use strict";

let x = null;

// Copy `src` into a fresh f64 exchange buffer of the module.
function putF64(src) {
  const ptr = x.mol_f64_reserve(src.length);
  new Float64Array(x.memory.buffer, ptr, src.length).set(src);
}

onmessage = async (e) => {
  const m = e.data;
  switch (m.type) {
    case "init": {
      const instance = await WebAssembly.instantiate(m.module, {});
      x = instance.exports;
      x.mol_init(1, 1);
      postMessage({ type: "ready" });
      break;
    }
    case "state":
      putF64(m.data);
      x.mol_state_import();
      break;
    case "system":
      putF64(m.data);
      x.mol_system_import();
      break;
    case "volume": {
      const ptr = x.mol_volume_reserve();
      new Float32Array(x.memory.buffer, ptr, m.data.length).set(m.data);
      x.mol_volume_commit();
      break;
    }
    case "layers": {
      const len = (m.k1 - m.k0) * x.mol_volume_layer_len();
      const ptr = x.mol_volume_compute(m.k0, m.k1);
      // Copy out of linear memory (it may grow on the next call)
      const data = new Float32Array(x.memory.buffer, ptr, len).slice();
      postMessage({ type: "layers", k0: m.k0, data }, [data.buffer]);
      break;
    }
    case "rows": {
      const ptr = x.mol_render_rows(m.block, m.y0, m.y1);
      const start = m.y0 * m.width * 4, end = m.y1 * m.width * 4;
      const data = new Uint8ClampedArray(x.memory.buffer, ptr + start, end - start).slice();
      postMessage({ type: "rows", y0: m.y0, data }, [data.buffer]);
      break;
    }
  }
};
