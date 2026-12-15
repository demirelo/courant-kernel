#ifndef CK_AD3_H
#define CK_AD3_H

#include <stddef.h>

typedef struct {
    size_t n, steps;
    double dt, a[3], D[9];
} ck_ad3_config;

typedef enum {
    CK_AD3_AUTO = 0, CK_AD3_REPEAT = 1, CK_AD3_FOURIER = 2
} ck_ad3_policy;

typedef enum {
    CK_AD3_REASON_NONE = 0, CK_AD3_REASON_FORCED, CK_AD3_REASON_GRID,
    CK_AD3_REASON_COST, CK_AD3_REASON_AUTO_FOURIER, CK_AD3_REASON_FFT_ALLOC,
    CK_AD3_REASON_FFT_NONFINITE
} ck_ad3_reason;

typedef enum {
    CK_AD3_OK = 0, CK_AD3_INVALID, CK_AD3_OVERFLOW, CK_AD3_TENSOR, CK_AD3_STABILITY,
    CK_AD3_INELIGIBLE, CK_AD3_ALLOC, CK_AD3_NONFINITE, CK_AD3_WORK_LIMIT
} ck_ad3_status;

typedef struct {
    size_t steps, rhs_evaluations, forward_ffts, inverse_ffts, powered_modes;
    double dt, auto_threshold;
    ck_ad3_policy executed;
    ck_ad3_reason reason;
} ck_ad3_stats;

/* Solve on a periodic unit cube with n >= 4. Fields contain n^3 binary64
 * values in [z,y,x] order. Config D is row major in physical x,y,z axes.
 * A positive dt and a strictly diagonally dominant symmetric part of D
 * are required, with a roundoff margin and a dimensionless step bound.
 *
 * This API caps n^3 and steps at 2^24 and steps*n^3 at 2^32 for repeated
 * solves. Both paths reject |initial| above DBL_MAX/(64*n^3).
 * Fourier requires a power-of-two n >= 8. AUTO selects it when steps
 * exceeds 8*log2(n) + 2*bit_length(steps) and can retry a failed transform
 * within the repeated work limit. Each call allocates fresh workspace.
 *
 * Initial and out may overlap. Stats must be present and separate from
 * the fields. A failed call leaves out unchanged. On success, steps and
 * dt report the prescribed schedule. FFT counters count complete 3D
 * transforms. RHS evaluations count actual repeated-stencil stages. */
ck_ad3_status ck_ad3_solve(const ck_ad3_config *config, ck_ad3_policy policy,
                           const double *initial, double *out, ck_ad3_stats *stats);

#endif
