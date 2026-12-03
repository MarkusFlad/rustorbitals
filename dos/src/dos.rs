//! The DOS side: boot information from `ORBITALS.COM`, VGA mode 13h, the
//! keyboard controller and the PC timer.
//!
//! Memory is addressed through segments whose base is the image's load
//! address: physical address `p` is pointer `p - base` (the 4 GB segment
//! limit makes this wrap around correctly for addresses below the image,
//! such as the VGA memory at A0000h).

use core::ptr::{addr_of, addr_of_mut, read_volatile, write_volatile};

use crate::app::{App, Key, Platform, DEMO};
use crate::runtime::{log, HEAP, LOG};
use crate::screen::{H, W};

extern "C" {
    fn inb(port: u32) -> u32;
    fn outb(port: u32, value: u32);
    fn irq_enable();
    fn irq_disable();
    /// `sti; hlt`: wait for the next interrupt.
    fn cpu_halt();
    /// End of the image (code, data, bss, stack); the heap starts here.
    static __image_end: u8;
}

/// What ORBITALS.COM hands over (physical addresses); see `bootinfo` in
/// stub.asm and the exception fields written by entry.asm.
#[repr(C)]
struct BootInfo {
    /// Physical address of the image (= segment base)
    base: u32,
    /// Bytes of memory from `base` on (image and heap)
    mem_size: u32,
    /// Conventional memory for messages printed after returning to DOS
    log_phys: u32,
    log_len: u32,
    /// Value of the ORBITALS environment variable (ASCIIZ), or 0
    opt_phys: u32,
    /// Command line: length byte, then the text (PSP:80h)
    cmd_phys: u32,
    /// Written by entry.asm on a CPU exception: EIP and error code
    eip: u32,
    err: u32,
}

static mut BASE: u32 = 0;
/// Timer ticks (18.2 per second), counted in the interrupt.
static mut TICKS: u32 = 0;

fn phys(p: u32) -> usize {
    unsafe { p.wrapping_sub(BASE) as usize }
}

/// Entry from entry.asm: runs the program and returns the exit code.
///
/// # Arguments
/// * `base` – physical load address of the image.
/// * `boot_phys` – physical address of the boot information.
#[no_mangle]
pub extern "C" fn rust_main(base: u32, boot_phys: u32) -> u32 {
    unsafe {
        BASE = base;
        let bi = &*(phys(boot_phys) as *const BootInfo);
        LOG.ptr = phys(bi.log_phys) as *mut u8;
        LOG.cap = bi.log_len as usize;
        LOG.len = 0;
        // The heap: everything between the end of the image and the end of
        // the memory block
        let heap_start = addr_of!(__image_end) as usize;
        let heap_end = bi.mem_size as usize;
        if heap_end <= heap_start + (4 << 20) {
            log(b"ORBITALS: less than 4 MB of memory for calculations.\r\n");
            return 1;
        }
        HEAP.init(heap_start, heap_end - heap_start);

        let opts = options(bi);
        if opts.help {
            log(HELP);
            return 0;
        }

        // Timer interrupt on (IRQ 0 at vector 20h), everything else masked
        outb(0x21, 0xFE);
        irq_enable();

        let mut app = App::new();
        if opts.demo {
            app.set_demo(&DEMO);
        }
        let mut hw = Dos {
            ext: false,
            dac: [0xFF; 768],
        };
        app.run(&mut hw);

        irq_disable();
        outb(0x21, 0xFF);
        log(&app.log);
        0
    }
}

/// Timer interrupt (IRQ 0); other interrupts stay masked. Returns 0.
///
/// # Arguments
/// * `irq` – interrupt line 0..15.
#[no_mangle]
pub extern "C" fn rust_irq(irq: u32) -> u32 {
    unsafe {
        if irq == 0 {
            let t = read_volatile(addr_of!(TICKS));
            write_volatile(addr_of_mut!(TICKS), t.wrapping_add(1));
        }
        if irq >= 8 {
            outb(0xA0, 0x20);
        }
        outb(0x20, 0x20);
    }
    0
}

struct Options {
    demo: bool,
    help: bool,
}

/// Options from the ORBITALS environment variable and the command line:
/// `D` (or `/D`) runs the demonstration and quits, `?` (`/?`) prints help.
unsafe fn options(bi: &BootInfo) -> Options {
    let mut o = Options {
        demo: false,
        help: false,
    };
    let mut scan = |p: usize, n: usize| {
        for i in 0..n {
            match (*((p + i) as *const u8)).to_ascii_uppercase() {
                0 => break,
                b'D' => o.demo = true,
                b'?' => o.help = true,
                _ => {}
            }
        }
    };
    if bi.opt_phys != 0 {
        scan(phys(bi.opt_phys), 64);
    }
    if bi.cmd_phys != 0 {
        let p = phys(bi.cmd_phys);
        let n = *(p as *const u8) as usize;
        scan(p + 1, n);
    }
    o
}

const HELP: &[u8] = b"rustorbitals for DOS - electron densities and orbitals in 3D\r\n\
\r\n\
  ORBITALS [/D] [/?]\r\n\
    /D   demonstration: four pictures, then back to DOS\r\n\
    /?   this help\r\n\
\r\n\
Keys: arrows rotate, + - zoom, PgUp PgDn molecule, M density / difference /\r\n\
orbital, O P next / previous orbital, R reset view, H help, Esc quit.\r\n";

/// Wait for the start of the vertical retrace (so the copy does not tear).
unsafe fn wait_retrace() {
    let mut n = 0;
    while inb(0x3DA) & 8 != 0 && n < 1_000_000 {
        n += 1;
    }
    n = 0;
    while inb(0x3DA) & 8 == 0 && n < 1_000_000 {
        n += 1;
    }
}

/// The PC hardware as a [`Platform`].
struct Dos {
    /// The last byte was the E0h prefix of an extended key
    ext: bool,
    /// What the VGA DAC holds (only changed entries are written)
    dac: [u8; 768],
}

impl Platform for Dos {
    fn poll_key(&mut self) -> Option<Key> {
        unsafe {
            loop {
                let st = inb(0x64);
                if st & 1 == 0 {
                    return None;
                }
                let code = inb(0x60);
                if st & 0x20 != 0 {
                    continue; // mouse data
                }
                if code == 0xE0 {
                    self.ext = true;
                    continue;
                }
                let ext = core::mem::replace(&mut self.ext, false);
                if code & 0x80 != 0 {
                    continue; // key released
                }
                // Set-1 make codes (keypad keys work with and without E0)
                let key = match (code, ext) {
                    (0x01, _) => Key::Esc,
                    (0x4B, _) => Key::Left,
                    (0x4D, _) => Key::Right,
                    (0x48, _) => Key::Up,
                    (0x50, _) => Key::Down,
                    (0x4E, _) | (0x0D, _) => Key::ZoomIn, // keypad +, =/+
                    (0x4A, _) | (0x0C, _) => Key::ZoomOut, // keypad -, -
                    (0x51, _) => Key::NextMolecule,       // PgDn
                    (0x49, _) => Key::PrevMolecule,       // PgUp
                    (0x32, _) => Key::Mode,               // M
                    (0x18, _) => Key::NextOrbital,        // O
                    (0x19, _) => Key::PrevOrbital,        // P
                    (0x13, _) => Key::Reset,              // R
                    (0x23, _) => Key::Help,               // H
                    _ => continue,
                };
                return Some(key);
            }
        }
    }

    fn ticks(&self) -> u32 {
        unsafe { read_volatile(addr_of!(TICKS)) }
    }

    fn present(&mut self, frame: &[u8], palette: &[u8; 768]) {
        unsafe {
            wait_retrace();
            // Changed palette entries first, during the retrace
            let mut i = 0;
            while i < 256 {
                if self.dac[i * 3..i * 3 + 3] != palette[i * 3..i * 3 + 3] {
                    // a run of changed entries with one index write
                    outb(0x3C8, i as u32);
                    while i < 256 && self.dac[i * 3..i * 3 + 3] != palette[i * 3..i * 3 + 3] {
                        for c in 0..3 {
                            outb(0x3C9, palette[i * 3 + c] as u32);
                        }
                        i += 1;
                    }
                } else {
                    i += 1;
                }
            }
            self.dac = *palette;
            let vram = phys(0xA0000) as *mut u32;
            let src = frame.as_ptr() as *const u32;
            for i in 0..W * H / 4 {
                write_volatile(vram.add(i), *src.add(i));
            }
        }
    }

    fn idle(&mut self) {
        unsafe { cpu_halt() }
    }
}
