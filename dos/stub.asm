; ORBITALS.COM: DOS loader of rustorbitals (adapted from the Rustracker's RTRACK.COM).
;   ORBITALS [/D] [/?]   (the options are read by ORBITALS.BIN from the command line)
; Loads ORBITALS.BIN (32-bit image, see entry.asm) into extended memory (XMS when
; HIMEM.SYS is loaded, otherwise the memory reported by INT 15h/88h above 1.1 MB) and
; takes as much extended memory as it gets (up to 60 MB) for the calculations, switches
; to VGA mode 13h and starts the image in 32-bit protected mode. When it returns, real
; mode, the interrupt controllers and text mode are restored, and the messages the image
; left in the log buffer are shown.
; Needs a Pentium or newer in real mode (no EMM386, QEMM or Windows DOS box).
cpu 386
bits 16
org 100h

IOBUF_SIZE equ 32768
LOG_SIZE   equ 4096
MAX_KB     equ 60*1024

start:
    mov sp, stack_top
    mov bx, prog_end            ; give the rest of conventional memory back to DOS
    add bx, 15
    shr bx, 4
    mov ah, 4Ah
    int 21h
    mov dx, msg_mem
    jc fail
    smsw ax                     ; protected mode bit set: a memory manager runs us in V86
    test al, 1
    mov dx, msg_v86
    jnz fail
    xor eax, eax
    mov ax, cs
    shl eax, 4
    mov [cs_phys], eax
    mov [real_cs], cs
    mov byte [logbuf], 0
    call get_prefix

    mov dx, binpath             ; ORBITALS.BIN: header, then rewind
    mov ax, 3D00h
    int 21h
    mov dx, msg_bin
    jc fail
    mov [h_bin], ax
    mov bx, ax
    mov ah, 3Fh
    mov cx, 20
    mov dx, header
    int 21h
    mov dx, msg_bin
    jc fail
    cmp ax, 20
    jne fail
    cmp dword [header+8], 'RORB'
    jne fail
    mov eax, [header+12]
    add eax, 4095
    and eax, 0FFFFF000h
    mov [img_mem], eax
    mov ax, 4200h
    xor cx, cx
    xor dx, dx
    int 21h

    mov eax, [img_mem]          ; at least the image and 4 MB for the calculations, in KB
    add eax, 4096*1024
    shr eax, 10
    mov [need_kb], eax
    call alloc_ext

    mov bx, [h_bin]
    xor edi, edi
    mov ecx, [header+16]
    call load_file
    mov bx, [h_bin]
    mov ah, 3Eh
    int 21h

    mov eax, [base]             ; boot information for the image
    mov [bi_base], eax
    mov eax, [got_kb]
    shl eax, 10
    mov [bi_mem], eax
    mov si, str_orbitals
    mov cx, 9
    call find_var
    mov [bi_opt], eax
    mov eax, [cs_phys]
    add eax, logbuf
    mov [bi_log], eax
    mov eax, [cs_phys]          ; command line: length byte at PSP:80h, text after it
    add eax, 80h
    mov [bi_cmd], eax
    mov dword [bi_loglen], LOG_SIZE

    mov eax, [base]             ; descriptors: flat 32-bit code/data at the image,
    mov bx, gdt+08h             ; 16-bit code/data at this program (for the way back)
    call set_base
    mov bx, gdt+10h
    call set_base
    mov eax, [cs_phys]
    mov bx, gdt+18h
    call set_base
    mov bx, gdt+20h
    call set_base
    mov eax, [cs_phys]
    add eax, gdt
    mov [gdtr+2], eax

    mov ax, 13h                 ; VGA 320 x 200, 256 colours
    int 10h
    in al, 21h
    mov [pic1], al
    in al, 0A1h
    mov [pic2], al
    cmp byte [use_xms], 1       ; without XMS: A20 on again (INT 15h/87h may switch it off)
    je .a20
    in al, 92h
    or al, 2
    and al, 0FEh
    out 92h, al
.a20:
    mov [save_sp], sp
    cli
    lgdt [gdtr]
    mov esi, [base]
    mov edi, [cs_phys]
    add edi, bootinfo
    mov ebp, pm_return
    mov eax, cr0
    or al, 1
    mov cr0, eax
    jmp dword 08h:0

; ---- back from the image (16-bit protected mode, code segment 18h), eax = exit code
pm_return:
    mov bx, 20h                 ; 64 KB segments again before leaving protected mode
    mov ds, bx
    mov es, bx
    mov fs, bx
    mov gs, bx
    mov ss, bx
    mov sp, [save_sp]
    mov [exit_code], eax
    mov eax, cr0
    and al, 0FEh
    mov cr0, eax
    push word [real_cs]
    push word rm_back
    retf
rm_back:
    mov ax, cs
    mov ds, ax
    mov es, ax
    mov fs, ax
    mov gs, ax
    mov ss, ax
    mov sp, [save_sp]
    lidt [rm_idtr]
    mov al, 11h                 ; interrupt controllers back to vectors 08h and 70h
    out 20h, al
    out 0A0h, al
    mov al, 08h
    out 21h, al
    mov al, 70h
    out 0A1h, al
    mov al, 4
    out 21h, al
    mov al, 2
    out 0A1h, al
    mov al, 1
    out 21h, al
    out 0A1h, al
    mov al, [pic1]
    out 21h, al
    mov al, [pic2]
    out 0A1h, al
    sti
    mov ax, 3
    int 10h
    mov si, logbuf
.log:
    lodsb
    test al, al
    jz .logged
    mov dl, al
    mov ah, 2
    int 21h
    jmp .log
.logged:
    mov eax, [exit_code]
    cmp eax, 100h
    jb .done
    mov dx, msg_exc
    mov ah, 9
    int 21h
    mov ax, [exit_code]
    sub ax, 100h
    call print_hex8
    mov dx, msg_eip
    mov ah, 9
    int 21h
    mov eax, [bi_eip]
    call print_hex32
    mov dx, msg_err
    mov ah, 9
    int 21h
    mov eax, [bi_err]
    call print_hex32
    mov dx, msg_crlf
    mov ah, 9
    int 21h
    mov byte [exit_code], 9
.done:
    call free_all
    mov al, [exit_code]
    mov ah, 4Ch
    int 21h

; ---- errors before the start: message, release memory, exit code 1
fail_free:
    push dx
    call free_all
    pop dx
fail:
    mov ah, 9
    int 21h
    mov ax, 4C01h
    int 21h

free_all:
    cmp word [xms_h], 0
    je .noxms
    mov ah, 0Dh
    mov dx, [xms_h]
    call far [xms]
    mov ah, 0Ah
    mov dx, [xms_h]
    call far [xms]
    mov word [xms_h], 0
.noxms:
    ret

; ---- extended memory: as much as possible (at least [need_kb] KB, at most MAX_KB);
;      size in [got_kb], physical start in [base]
alloc_ext:
    mov ax, 4300h
    int 2Fh
    cmp al, 80h
    jne .bios
    mov ax, 4310h
    int 2Fh
    mov [xms], bx
    mov [xms+2], es
    push cs
    pop es
    mov ah, 03h                 ; A20 on
    call far [xms]
    mov ah, 08h                 ; largest free block in KB (ax)
    call far [xms]
    movzx eax, ax
    cmp eax, MAX_KB
    jbe .xsize
    mov eax, MAX_KB
.xsize:
    cmp eax, [need_kb]
    jb .xmsfail
    mov [got_kb], eax
    mov dx, ax
    mov ah, 09h
    call far [xms]
    cmp ax, 1
    jne .xmsfail
    mov [xms_h], dx
    mov ah, 0Ch                 ; lock: dx:bx = physical address
    call far [xms]
    cmp ax, 1
    jne .xmsfail
    mov [base], bx
    mov [base+2], dx
    mov byte [use_xms], 1
    ret
.xmsfail:
    mov dx, msg_ext
    jmp fail_free
.bios:
    mov ah, 88h                 ; KB above 1 MB; the first 64 KB (HMA) stay untouched
    int 15h
    mov dx, msg_ext
    jc fail
    movzx eax, ax
    sub eax, 64
    jb fail
    cmp eax, 15*1024-64-16      ; int 15h/87h reaches only the first 16 MB
    jbe .bsize
    mov eax, 15*1024-64-16
.bsize:
    cmp eax, [need_kb]
    jb fail
    mov [got_kb], eax
    mov dword [base], 110000h
    in al, 92h                  ; A20 on (fast A20 gate)
    or al, 2
    and al, 0FEh
    out 92h, al
    ret

; ---- file bx, ecx bytes, to offset edi of the extended memory block
load_file:
    mov [lf_h], bx
    mov [lf_left], ecx
    mov [lf_dst], edi
.next:
    mov ecx, [lf_left]
    test ecx, ecx
    jz .done
    cmp ecx, IOBUF_SIZE
    jbe .n
    mov ecx, IOBUF_SIZE
.n:
    mov [lf_n], ecx
    mov bx, [lf_h]
    mov dx, iobuf
    mov ah, 3Fh
    int 21h
    mov dx, msg_read
    jc fail_free
    cmp ax, cx
    jne fail_free
    call copy_up
    mov eax, [lf_n]
    add [lf_dst], eax
    sub [lf_left], eax
    jmp .next
.done:
    ret

copy_up:                        ; [lf_n] bytes of iobuf to [lf_dst] (rounded up to even)
    mov eax, [lf_n]
    inc eax
    and al, 0FEh
    cmp byte [use_xms], 1
    jne .bios
    mov [xm_len], eax
    mov word [xm_srch], 0
    mov word [xm_srco], iobuf
    mov [xm_srco+2], cs
    mov ax, [xms_h]
    mov [xm_dsth], ax
    mov eax, [lf_dst]
    mov [xm_dsto], eax
    mov si, xmove
    mov ah, 0Bh
    call far [xms]
    cmp ax, 1
    mov dx, msg_read
    jne fail_free
    ret
.bios:
    shr eax, 1
    push ax
    mov eax, [cs_phys]
    add eax, iobuf
    mov bx, gdt15+10h
    call set_base
    mov eax, [base]
    add eax, [lf_dst]
    mov bx, gdt15+18h
    call set_base
    pop cx
    mov si, gdt15
    mov ah, 87h
    int 15h
    mov dx, msg_read
    jc fail_free
    ret

set_base:                       ; descriptor at bx gets base eax (eax is preserved)
    push eax
    mov [bx+2], ax
    shr eax, 16
    mov [bx+4], al
    mov [bx+7], ah
    pop eax
    ret

; ---- directory of ORBITALS.COM (from the environment) -> binpath
get_prefix:
    mov es, [2Ch]
    xor di, di
    xor cx, cx                  ; prefix length
    cmp byte [es:0], 0
    je .names
.scan:
    cmp word [es:di], 0
    je .found
    inc di
    jmp .scan
.found:
    cmp word [es:di+2], 1       ; strings after the environment (DOS 3+)
    jb .names
    lea si, [di+4]
    xor bx, bx
.copy:
    mov al, [es:si]
    inc si
    mov [binpath+bx], al
    inc bx
    test al, al
    jz .names
    cmp bx, 100
    jae .names
    cmp al, '\'
    je .mark
    cmp al, ':'
    jne .copy
.mark:
    mov cx, bx
    jmp .copy
.names:
    push cs
    pop es
    mov [prefix_len], cx
    mov di, binpath
    add di, [prefix_len]
    mov si, name_bin
    jmp strcpy

strcpy:                         ; ds:si -> es:di including the 0
    lodsb
    stosb
    test al, al
    jnz strcpy
    ret

; ---- environment variable (si = 'NAME=', cx = its length) -> physical address of its value
;      in eax (0 if missing)
find_var:
    mov es, [2Ch]
    xor di, di
    mov bx, si
    mov dx, cx
.var:
    cmp byte [es:di], 0
    je .none
    push di
    mov si, bx
    mov cx, dx
    repe cmpsb
    je .found
    pop di
.skip:
    mov al, [es:di]
    inc di
    test al, al
    jnz .skip
    jmp .var
.found:
    pop ax
    xor eax, eax
    mov ax, es
    shl eax, 4
    movzx edi, di
    add eax, edi
    push cs
    pop es
    ret
.none:
    push cs
    pop es
    xor eax, eax
    ret

print_hex32:                    ; eax
    mov cx, 4
.byte:
    rol eax, 8
    push eax
    push cx
    call print_hex8
    pop cx
    pop eax
    loop .byte
    ret

print_hex8:                     ; al
    push ax
    shr al, 4
    call .digit
    pop ax
.digit:
    and al, 15
    add al, '0'
    cmp al, '9'
    jbe .out
    add al, 7
.out:
    mov dl, al
    mov ah, 2
    int 21h
    ret

; ---- data
msg_mem     db 'ORBITALS: not enough conventional memory.', 13, 10, '$'
msg_v86     db 'ORBITALS: the CPU runs in V86 mode (EMM386, QEMM or Windows).', 13, 10
            db 'Please start DOS without a memory manager (HIMEM.SYS is fine).', 13, 10, '$'
msg_bin     db 'ORBITALS: ORBITALS.BIN is missing or damaged.', 13, 10, '$'
msg_ext     db 'ORBITALS: not enough extended memory (at least 6 MB needed).', 13, 10, '$'
msg_read    db 'ORBITALS: error while loading.', 13, 10, '$'
msg_exc     db 'ORBITALS: CPU exception $'
msg_eip     db ' at EIP $'
msg_err     db ', error code $'
msg_crlf    db 13, 10, '$'
name_bin    db 'ORBITALS.BIN', 0
str_orbitals db 'ORBITALS='

align 8
gdt:        dq 0
            dw 0FFFFh, 0, 9A00h, 00CFh  ; 08h: 32-bit code, 4 GB
            dw 0FFFFh, 0, 9200h, 00CFh  ; 10h: 32-bit data, 4 GB
            dw 0FFFFh, 0, 9A00h, 0000h  ; 18h: 16-bit code, 64 KB
            dw 0FFFFh, 0, 9200h, 0000h  ; 20h: 16-bit data, 64 KB
gdt_end:
gdtr:       dw gdt_end - gdt - 1
            dd 0
rm_idtr:    dw 3FFh
            dd 0
gdt15:      times 16 db 0               ; descriptor table for INT 15h/87h
            dw 0FFFFh, 0, 9300h, 0      ; source
            dw 0FFFFh, 0, 9300h, 0      ; destination
            times 16 db 0

align 4
bootinfo:                               ; = BootInfo in dos/src/dos.rs
bi_base     dd 0                        ; +0  physical load address
bi_mem      dd 0                        ; +4  bytes from there on (image and heap)
bi_log      dd 0                        ; +8  log buffer (physical)
bi_loglen   dd 0                        ; +12
bi_opt      dd 0                        ; +16 value of ORBITALS= (physical) or 0
bi_cmd      dd 0                        ; +20 command line (PSP:80h, physical)
bi_eip      dd 0                        ; +24 written by entry.asm on an exception
bi_err      dd 0                        ; +28

xmove:                                  ; XMS move structure
xm_len      dd 0
xm_srch     dw 0
xm_srco     dd 0
xm_dsth     dw 0
xm_dsto     dd 0

xms         dd 0
xms_h       dw 0
use_xms     db 0

section .bss
alignb 4
cs_phys     resd 1
base        resd 1
img_mem     resd 1
need_kb     resd 1
got_kb      resd 1
exit_code   resd 1
lf_left     resd 1
lf_dst      resd 1
lf_n        resd 1
lf_h        resw 1
h_bin       resw 1
real_cs     resw 1
save_sp     resw 1
prefix_len  resw 1
pic1        resb 1
pic2        resb 1
header      resb 20
binpath     resb 128
logbuf      resb LOG_SIZE
iobuf       resb IOBUF_SIZE + 2
            resb 2048
stack_top:
prog_end:
