#ifndef CK_SYNTH_H
#define CK_SYNTH_H

#include "ck_ad2.h"

typedef struct ck_synth_plan ck_synth_plan;

typedef enum {
    CK_SYNTH_AUTO = 0,
    CK_SYNTH_REPEAT_ONLY = 1,
    CK_SYNTH_FOURIER_ONLY = 2
} ck_synth_policy;

typedef enum {
    CK_SYNTH_NOT_RUN = 0,
    CK_SYNTH_REPEATED = 1,
    CK_SYNTH_FOURIER = 2
} ck_synth_backend;

typedef enum {
    CK_SYNTH_REASON_NONE = 0,
    CK_SYNTH_REASON_FORCED_REPEAT = 1,
    CK_SYNTH_REASON_GRID = 2,
    CK_SYNTH_REASON_FACES = 3,
    CK_SYNTH_REASON_WEIGHTS = 4,
    CK_SYNTH_REASON_COST = 5,
    CK_SYNTH_REASON_STORAGE = 6,
    CK_SYNTH_REASON_SPECTRUM = 7,
    CK_SYNTH_REASON_ARITHMETIC = 8
} ck_synth_reason;

/* Field order is part of the native interface. Enums have the C int ABI. */
typedef struct {
    ck_ad2_info ad2;
    ck_synth_backend selected;
    ck_synth_backend last_used;
    double threshold;
    ck_synth_reason reason;
    int eligible;
} ck_synth_info;

/*
 * The AD2 configuration sets the fixed grid, coefficients and step count.
 * Fourier eligibility requires uniform faces and stored weights, and a
 * power-of-two grid width of at least eight. AUTO selects Fourier when the
 * step count exceeds the reported threshold and preparation succeeds.
 * FOURIER_ONLY rejects ineligible configurations with CK_AD2_INVALID.
 * The caller can release the face arrays after plan creation.
 */
ck_ad2_status ck_synth_plan_create(const ck_ad2_config *config, ck_synth_policy policy,
                                  ck_synth_plan **out);

/* A null plan returns a zero-initialized report. */
ck_synth_info ck_synth_plan_info(const ck_synth_plan *plan);

/*
 * Binary64 fields have n*n*batch values in [y,x,tracer] order. Initial and
 * output may alias. This function writes output only on success. A plan
 * supports one solve at a time. The Fourier and repeated results can differ
 * due to rounding. AUTO retries a nonfinite transform with the repeated
 * update. The report gives the most recent executed backend and any fallback.
 */
ck_ad2_status ck_synth_solve(ck_synth_plan *plan, const double *initial, double *out);

void ck_synth_plan_destroy(ck_synth_plan *plan);

#endif
