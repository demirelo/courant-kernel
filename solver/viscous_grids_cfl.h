#ifndef CK_VISCOUS_GRIDS_CFL_H
#define CK_VISCOUS_GRIDS_CFL_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

/* A product of two binary64 significands has no bits below 2^-2148.
 * Four words cover the two significands, two size_t factors, dimension and 2 or 3.
 * The sum needs only the words through the bit for one. */
enum { VG_EXACT_WORDS = 34, VG_TERM_WORDS = 4, VG_ONE_BIT = 2148 };

typedef struct {
    uint64_t mantissa;
    int exponent;
} ck_vg_dyadic;

static inline ck_vg_dyadic ck_vg_binary64(double value)
{
    uint64_t bits;
    memcpy(&bits, &value, sizeof bits);
    const unsigned exponent = (unsigned)((bits >> 52) & UINT64_C(0x7ff));
    uint64_t mantissa = bits & UINT64_C(0x000fffffffffffff);
    if (exponent != 0) {
        mantissa |= UINT64_C(1) << 52;
    }
    return (ck_vg_dyadic){mantissa, exponent == 0 ? -1074 : (int)exponent - 1075};
}

static inline void ck_vg_mul_word(uint64_t value[VG_TERM_WORDS], uint64_t factor)
{
    uint64_t carry = 0;
    for (size_t i = 0; i < VG_TERM_WORDS; ++i) {
        const __uint128_t product = (__uint128_t)value[i] * factor + carry;
        value[i] = (uint64_t)product;
        carry = (uint64_t)(product >> 64);
    }
}

static inline bool ck_vg_add_word(uint64_t sum[VG_EXACT_WORDS], size_t index, uint64_t value)
{
    while (value != 0) {
        if (index >= VG_EXACT_WORDS) {
            return false;
        }
        const uint64_t old = sum[index];
        sum[index] += value;
        value = sum[index] < old ? 1 : 0;
        ++index;
    }
    return true;
}

static inline bool ck_vg_add_term(uint64_t sum[VG_EXACT_WORDS], ck_vg_dyadic dt,
                                  ck_vg_dyadic coefficient, size_t d, size_t n, bool diffusion)
{
    uint64_t term[VG_TERM_WORDS] = {dt.mantissa, 0, 0, 0};
    ck_vg_mul_word(term, coefficient.mantissa);
    ck_vg_mul_word(term, n);
    ck_vg_mul_word(term, diffusion ? 2 : 3);
    ck_vg_mul_word(term, d);
    if (diffusion) {
        ck_vg_mul_word(term, n);
    }
    const unsigned shift = (unsigned)(dt.exponent + coefficient.exponent + VG_ONE_BIT);
    const unsigned bit = shift % 64;
    for (size_t i = 0; i < VG_TERM_WORDS; ++i) {
        const size_t index = shift / 64 + i;
        if (!ck_vg_add_word(sum, index, term[i] << bit) ||
            (bit != 0 && !ck_vg_add_word(sum, index + 1, term[i] >> (64 - bit)))) {
            return false;
        }
    }
    return true;
}

/* Inputs must be finite, nonnegative binary64 values. */
static inline bool ck_vg_exact_cfl(size_t d, size_t n, double dt, double viscosity, double speed_bound)
{
    const ck_vg_dyadic step = ck_vg_binary64(dt);
    uint64_t sum[VG_EXACT_WORDS] = {0};
    if (!ck_vg_add_term(sum, step, ck_vg_binary64(speed_bound), d, n, false) ||
        !ck_vg_add_term(sum, step, ck_vg_binary64(viscosity), d, n, true)) {
        return false;
    }

    const uint64_t top = sum[VG_ONE_BIT / 64];
    const uint64_t limit = UINT64_C(1) << (VG_ONE_BIT % 64);
    if (top != limit) {
        return top < limit;
    }
    for (size_t i = 0; i < VG_ONE_BIT / 64; ++i) {
        if (sum[i] != 0) {
            return false;
        }
    }
    return true;
}

#endif
