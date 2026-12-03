//! A small heap allocator for the extended memory behind the program image.
//!
//! First fit over an address-ordered list of free blocks; freed blocks are
//! merged with their neighbours, so memory does not fragment when molecules
//! (and their integral tables of up to some 40 MB) come and go. Every block
//! starts on a 16-byte boundary and carries a 16-byte header in front of the
//! returned pointer: the start and size of the block, so that alignments
//! above 16 bytes work too.
//!
//! The program runs single-threaded and the interrupt handler never
//! allocates, so no locking is needed.

use core::alloc::{GlobalAlloc, Layout};
use core::cell::UnsafeCell;
use core::ptr;

const ALIGN: usize = 16;
const HEADER: usize = 16;
/// Smallest free block worth keeping after a split.
const MIN_BLOCK: usize = 32;

/// Header of a free block, stored at its start.
#[repr(C)]
struct Free {
    size: usize,
    next: *mut Free,
}

/// The allocator state: the first free block.
pub struct Heap {
    head: UnsafeCell<*mut Free>,
    free_bytes: UnsafeCell<usize>,
}

// Single-threaded program; the interrupt handler does not allocate.
unsafe impl Sync for Heap {}

fn align_up(v: usize, a: usize) -> usize {
    (v + a - 1) & !(a - 1)
}

impl Heap {
    /// An empty heap; give it memory with [`Heap::init`].
    pub const fn empty() -> Self {
        Heap {
            head: UnsafeCell::new(ptr::null_mut()),
            free_bytes: UnsafeCell::new(0),
        }
    }

    /// Hand the memory `start .. start + len` to the heap.
    ///
    /// # Safety
    /// The range must be writable, unused and stay reserved for the heap.
    ///
    /// # Arguments
    /// * `start` – first byte of the memory.
    /// * `len` – size in bytes.
    pub unsafe fn init(&self, start: usize, len: usize) {
        let s = align_up(start, ALIGN);
        let e = (start + len) & !(ALIGN - 1);
        if e <= s + MIN_BLOCK {
            *self.head.get() = ptr::null_mut();
            *self.free_bytes.get() = 0;
            return;
        }
        let b = s as *mut Free;
        (*b).size = e - s;
        (*b).next = ptr::null_mut();
        *self.head.get() = b;
        *self.free_bytes.get() = e - s;
    }

    /// Bytes currently free (in all free blocks together).
    pub fn free_bytes(&self) -> usize {
        unsafe { *self.free_bytes.get() }
    }

    /// Size of the largest free block in bytes.
    pub fn largest_free(&self) -> usize {
        let mut best = 0;
        let mut b = unsafe { *self.head.get() };
        while !b.is_null() {
            unsafe {
                best = best.max((*b).size);
                b = (*b).next;
            }
        }
        best
    }

    unsafe fn alloc_block(&self, layout: Layout) -> *mut u8 {
        let align = layout.align().max(ALIGN);
        let extra = if align > ALIGN { align } else { 0 };
        let total = align_up(layout.size().max(1) + HEADER + extra, ALIGN).max(MIN_BLOCK);
        // First fit
        let mut prev: *mut Free = ptr::null_mut();
        let mut b = *self.head.get();
        while !b.is_null() && (*b).size < total {
            prev = b;
            b = (*b).next;
        }
        if b.is_null() {
            return ptr::null_mut();
        }
        let start = b as usize;
        let size = (*b).size;
        let next = (*b).next;
        // Take the front of the block; the rest stays free
        let (used, rest) = if size - total >= MIN_BLOCK {
            let r = (start + total) as *mut Free;
            (*r).size = size - total;
            (*r).next = next;
            (total, r)
        } else {
            (size, next)
        };
        if prev.is_null() {
            *self.head.get() = rest;
        } else {
            (*prev).next = rest;
        }
        *self.free_bytes.get() -= used;
        let payload = align_up(start + HEADER, align);
        let hdr = (payload - HEADER) as *mut usize;
        *hdr = start;
        *hdr.add(1) = used;
        payload as *mut u8
    }

    unsafe fn free_block(&self, p: *mut u8) {
        let hdr = (p as usize - HEADER) as *const usize;
        let start = *hdr;
        let size = *hdr.add(1);
        *self.free_bytes.get() += size;
        // Insert in address order, then merge with the neighbours
        let mut prev: *mut Free = ptr::null_mut();
        let mut b = *self.head.get();
        while !b.is_null() && (b as usize) < start {
            prev = b;
            b = (*b).next;
        }
        let f = start as *mut Free;
        (*f).size = size;
        (*f).next = b;
        if !b.is_null() && start + size == b as usize {
            (*f).size += (*b).size;
            (*f).next = (*b).next;
        }
        if prev.is_null() {
            *self.head.get() = f;
        } else if prev as usize + (*prev).size == start {
            (*prev).size += (*f).size;
            (*prev).next = (*f).next;
        } else {
            (*prev).next = f;
        }
    }
}

unsafe impl GlobalAlloc for Heap {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        self.alloc_block(layout)
    }

    unsafe fn dealloc(&self, p: *mut u8, _layout: Layout) {
        self.free_block(p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::vec::Vec;

    #[test]
    fn alloc_free_merge_and_alignment() {
        let mut mem = vec![0u64; 1 << 16]; // 512 KB
        let heap = Heap::empty();
        unsafe { heap.init(mem.as_mut_ptr() as usize, mem.len() * 8) };
        let total = heap.free_bytes();
        // Pseudo-random sequence of allocations and frees
        let mut live: Vec<(*mut u8, Layout, u8)> = Vec::new();
        let mut seed = 12345u32;
        for step in 0..4000 {
            seed = seed.wrapping_mul(1103515245).wrapping_add(12345);
            if live.len() < 40 && !(seed >> 16).is_multiple_of(3) {
                let size = 1 + (seed as usize >> 3) % 9000;
                let align = [1, 8, 16, 64, 256][(seed >> 20) as usize % 5];
                let layout = Layout::from_size_align(size, align).unwrap();
                let p = unsafe { heap.alloc(layout) };
                assert!(!p.is_null(), "out of memory at step {step}");
                assert_eq!(p as usize % align, 0);
                let tag = step as u8;
                unsafe { ptr::write_bytes(p, tag, size) };
                live.push((p, layout, tag));
            } else if !live.is_empty() {
                let i = (seed as usize >> 4) % live.len();
                let (p, layout, tag) = live.swap_remove(i);
                // Nobody wrote into this block
                for k in 0..layout.size() {
                    assert_eq!(unsafe { *p.add(k) }, tag);
                }
                unsafe { heap.dealloc(p, layout) };
            }
        }
        for (p, layout, _) in live {
            unsafe { heap.dealloc(p, layout) };
        }
        // Everything merged back into one block
        assert_eq!(heap.free_bytes(), total);
        assert_eq!(heap.largest_free(), total);
    }

    #[test]
    fn out_of_memory_returns_null() {
        let mut mem = vec![0u64; 512];
        let heap = Heap::empty();
        unsafe { heap.init(mem.as_mut_ptr() as usize, mem.len() * 8) };
        let p = unsafe { heap.alloc(Layout::from_size_align(1 << 20, 8).unwrap()) };
        assert!(p.is_null());
    }
}
