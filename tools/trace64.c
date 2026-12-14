/* Reference execution for a single periodic stencil. Exchange raw bits so
   the verifier sees signed zeros, subnormals and every intermediate result. */
#include <float.h>
#include <fenv.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(double) == sizeof(uint64_t) && FLT_RADIX == 2 &&
               DBL_MANT_DIG == 53 && DBL_MIN_EXP == -1021 && DBL_MAX_EXP == 1024,
               "requires binary64 double");

static uint64_t bits(double x) {
    uint64_t b;
    memcpy(&b, &x, sizeof b);
    return b;
}

static int read_value(double *x) {
    uint64_t b;
    if (scanf("%" SCNx64, &b) != 1) return 0;
    memcpy(x, &b, sizeof b);
    return 1;
}

struct tap { double w; unsigned x, y, z; };

int main(void) {
    unsigned nx, ny, nz, count;
    if (fegetround() != FE_TONEAREST || bits(1.0) != UINT64_C(0x3ff0000000000000))
        return 2;
    if (scanf("%u%u%u%u", &nx, &ny, &nz, &count) != 4 ||
        !nx || !ny || !nz || nx > 65536 || ny > 65536 || nz > 65536 ||
        (uint64_t)nx * ny * nz > 65536 || !count || count > 256) return 2;
    struct tap taps[256];
    for (unsigned k = 0; k < count; ++k) {
        struct tap *p = &taps[k];
        if (!read_value(&p->w) || scanf("%u%u%u", &p->x, &p->y, &p->z) != 3 ||
            p->x >= nx || p->y >= ny || p->z >= nz) return 2;
    }
    static double state[65536];
    for (unsigned i = 0; i < nx * ny * nz; ++i)
        if (!read_value(&state[i])) return 2;

    for (unsigned x = 0; x < nx; ++x)
    for (unsigned y = 0; y < ny; ++y)
    for (unsigned z = 0; z < nz; ++z) {
        volatile double sum = 0.0;
        for (unsigned k = 0; k < count; ++k) {
            const struct tap t = taps[k];
            const unsigned i = (((x + t.x) % nx) * ny + (y + t.y) % ny) * nz
                               + (z + t.z) % nz;
            volatile double product = t.w * state[i];
            sum = sum + product;
            printf("%016" PRIx64 " %016" PRIx64 " %016" PRIx64 " %016" PRIx64 "\n",
                   bits(t.w), bits(state[i]), bits(product), bits(sum));
        }
    }
    return ferror(stdout) ? 1 : 0;
}
