//! rustorbitals for DOS: the viewer on a PC with VGA, in 32-bit protected
//! mode set up by `ORBITALS.COM` (`dos/stub.asm`) and `dos/entry.asm`.
//!
//! The crate is built for `i586-unknown-linux-gnu` as a static library with
//! `core` and `alloc` only; no Linux function is ever called. The quantum
//! chemistry and the renderer are the same code as in the browser (the
//! `rustorbitals` library without its `std` feature). See `docs/DOS.md`.
//!
//! * [`app`] – keys, main loop and screen layout (independent of hardware)
//! * [`screen`] – adaptive palette (median cut) and text in mode 13h
//! * [`heap`] – the allocator for the extended memory
//! * `dos` – boot information, VGA, keyboard, timer (only in the DOS image)
//! * `selftest` – entry point for the Linux test harness (`dos/selftest.c`)

#![cfg_attr(not(test), no_std)]
#![warn(missing_docs)]
#![allow(clippy::needless_range_loop)]

extern crate alloc;

pub mod app;
pub mod font;
pub mod heap;
pub mod screen;

#[cfg(not(test))]
mod dos;
#[cfg(not(test))]
mod selftest;

#[cfg(not(test))]
mod runtime {
    //! Allocator, panic handler and the log shared by the DOS image and the
    //! test harness.

    use core::fmt::Write;

    use crate::heap::Heap;

    extern "C" {
        /// Leave the program with an exit code (entry.asm or the harness).
        pub fn rt_exit(code: u32) -> !;
    }

    #[global_allocator]
    pub static HEAP: Heap = Heap::empty();

    /// Where messages go: a buffer (conventional memory under DOS).
    pub struct Log {
        pub ptr: *mut u8,
        pub cap: usize,
        pub len: usize,
    }

    pub static mut LOG: Log = Log {
        ptr: core::ptr::null_mut(),
        cap: 0,
        len: 0,
    };

    /// Append bytes to the log (zero-terminated for the loader).
    pub fn log(bytes: &[u8]) {
        unsafe {
            let l = &mut *core::ptr::addr_of_mut!(LOG);
            for &b in bytes {
                if l.len + 1 < l.cap {
                    *l.ptr.add(l.len) = b;
                    l.len += 1;
                }
            }
            if l.cap > 0 {
                *l.ptr.add(l.len) = 0;
            }
        }
    }

    struct LogWriter;

    impl Write for LogWriter {
        fn write_str(&mut self, s: &str) -> core::fmt::Result {
            log(s.as_bytes());
            Ok(())
        }
    }

    #[panic_handler]
    fn panic(info: &core::panic::PanicInfo) -> ! {
        let _ = write!(LogWriter, "\r\nPANIC: {}\r\n", info.message());
        if let Some(loc) = info.location() {
            let _ = write!(LogWriter, "at {}:{}\r\n", loc.file(), loc.line());
        }
        let free = HEAP.free_bytes();
        let _ = write!(LogWriter, "free memory: {} KB\r\n", free / 1024);
        unsafe { rt_exit(3) }
    }
}
