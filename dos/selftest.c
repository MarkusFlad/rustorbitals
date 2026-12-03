/* Linux test harness for the DOS build: runs the same Rust code as ORBITALS.BIN
 * (liborbitals_dos.a) without hardware and writes the pictures as PPM files.
 *
 *   selftest OUTDIR            the demonstration and a picture of every molecule
 *   selftest OUTDIR demo       only the demonstration
 *
 * Built natively (64 bit) or with -m32 for the i586 build, see dos/build.sh.
 * Port access does nothing here; the program's messages go to standard output.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define W 320
#define H 200
#define HEAP_SIZE (96u << 20)

unsigned rust_selftest(unsigned char *heap, size_t heap_len, unsigned char *out,
                       unsigned what, unsigned mode);
const unsigned char *rust_selftest_log(size_t *len);

/* Stand-ins for what entry.asm and the linker provide in the DOS image */
char __image_end;
unsigned inb(unsigned port) { (void)port; return 0; }
void outb(unsigned port, unsigned value) { (void)port; (void)value; }
void irq_enable(void) {}
void irq_disable(void) {}
void cpu_halt(void) {}

/* Referenced by the precompiled core/alloc (built for unwinding); never
 * called, since this program aborts on panic. */
void rust_eh_personality(void) { abort(); }

static size_t log_shown;

static void show_log(void) {
    size_t len = 0;
    const unsigned char *p = rust_selftest_log(&len);
    if (p && len > log_shown) {
        fwrite(p + log_shown, 1, len - log_shown, stdout);
        log_shown = len;
    }
    fflush(stdout);
}

/* Called by the panic handler */
void rt_exit(unsigned code) {
    show_log();
    fprintf(stderr, "selftest: the program stopped with code %u\n", code);
    exit(code ? (int)code : 1);
}

static void write_ppm(const char *dir, const char *name, const unsigned char *out) {
    char path[512];
    snprintf(path, sizeof path, "%s/%s.ppm", dir, name);
    FILE *f = fopen(path, "wb");
    if (!f) {
        perror(path);
        exit(2);
    }
    fprintf(f, "P6\n%d %d\n255\n", W, H);
    const unsigned char *pal = out + W * H;
    for (int i = 0; i < W * H; i++) {
        const unsigned char *c = pal + 3 * out[i];
        unsigned char rgb[3] = {c[0] * 255 / 63, c[1] * 255 / 63, c[2] * 255 / 63};
        fwrite(rgb, 1, 3, f);
    }
    fclose(f);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: selftest OUTDIR [demo]\n");
        return 2;
    }
    unsigned char *heap = malloc(HEAP_SIZE);
    unsigned char *out = malloc(W * H + 768);
    if (!heap || !out) {
        fprintf(stderr, "selftest: no memory\n");
        return 2;
    }
    unsigned frames = rust_selftest(heap, HEAP_SIZE, out, 0, 0);
    show_log();
    printf("demonstration: %u pictures\n", frames);
    write_ppm(argv[1], "demo", out);
    if (argc > 2 && strcmp(argv[2], "demo") == 0)
        return 0;

    static const char *names[16] = {"h2", "n2", "h2o", "nh3", "ch4", "co2", "c2h4", "h2co",
                                    "c3h6", "b2h6", "h2o_dimer", "c6h6", "c4h4s", "c8h8",
                                    "glycine", "h2so4"};
    static const char *modes[3] = {"density", "difference", "orbital"};
    for (unsigned pos = 0; pos < 16; pos++) {
        unsigned mode = pos % 3; /* a mix of the three fields */
        rust_selftest(heap, HEAP_SIZE, out, 1 + pos, mode);
        show_log();
        char name[64];
        snprintf(name, sizeof name, "%s_%s", names[pos], modes[mode]);
        write_ppm(argv[1], name, out);
        printf("%s.ppm\n", name);
    }
    return 0;
}
