//! Entry points for the Linux test harness (`dos/selftest.c`): the same
//! code as in the DOS image, without hardware. The harness provides the
//! memory for the heap and stand-ins for port access.

use crate::app::{App, Key, Platform, DEMO, ORDER};
use crate::runtime::{HEAP, LOG};
use crate::screen::{H, W};
use rustorbitals::volume::Mode;

/// A clock that advances with every poll and no keys (or Escape once the
/// picture is complete, for single pictures).
struct Sim {
    clock: u32,
    frames: u32,
}

impl Platform for Sim {
    fn poll_key(&mut self) -> Option<Key> {
        self.clock += 1;
        None
    }
    fn ticks(&self) -> u32 {
        self.clock
    }
    fn present(&mut self, _screen: &[u8], _palette: &[u8; 768]) {
        self.frames += 1;
    }
}

static mut LOG_BUF: [u8; 16384] = [0; 16384];

/// Run the demonstration (`what` = 0) or show one molecule (`what` = 1 +
/// position in the DOS list, `mode` 0..2) and copy the last picture with
/// its palette to `out` (64 000 palette indices, then 768 bytes of 6-bit
/// RGB). Returns the number of pictures presented.
///
/// # Safety
/// `heap` must point to `heap_len` writable bytes, `out` to 64 768 bytes.
///
/// # Arguments
/// * `heap`, `heap_len` – memory for the allocator (called once).
/// * `out` – receives the picture and the palette.
/// * `what` – 0 = demonstration, 1.. = single molecule.
/// * `mode` – field for a single molecule: 0 density, 1 difference, 2 orbital.
#[no_mangle]
pub unsafe extern "C" fn rust_selftest(
    heap: *mut u8,
    heap_len: usize,
    out: *mut u8,
    what: u32,
    mode: u32,
) -> u32 {
    if HEAP.free_bytes() == 0 {
        HEAP.init(heap as usize, heap_len);
        LOG.ptr = core::ptr::addr_of_mut!(LOG_BUF) as *mut u8;
        LOG.cap = 16384;
        LOG.len = 0;
    }
    let mut app = App::new();
    let mut sim = Sim {
        clock: 0,
        frames: 0,
    };
    if what == 0 {
        app.set_demo(&DEMO);
        app.run(&mut sim);
    } else {
        let pos = (what as usize - 1).min(ORDER.len() - 1);
        app.still(pos, Mode::from_u32(mode), &mut sim);
    }
    crate::runtime::log(&app.log);
    let o = core::slice::from_raw_parts_mut(out, W * H + 768);
    o[..W * H].copy_from_slice(app.screen());
    o[W * H..].copy_from_slice(app.palette());
    sim.frames
}

/// The messages so far (pointer to the bytes, length in `*len`).
///
/// # Safety
/// `len` must be writable.
///
/// # Arguments
/// * `len` – receives the number of bytes.
#[no_mangle]
pub unsafe extern "C" fn rust_selftest_log(len: *mut usize) -> *const u8 {
    *len = (*core::ptr::addr_of!(LOG)).len;
    (*core::ptr::addr_of!(LOG)).ptr
}
