#ifndef CK_CHEB_H
#define CK_CHEB_H

#include "ck_ad2.h"

typedef struct ck_cheb_plan ck_cheb_plan;

typedef enum {
    CK_CHEB_NOT_RUN = 0,
    CK_CHEB_CHEBYSHEV = 1,
    CK_CHEB_REPEATED = 2
} ck_cheb_backend;

typedef enum {
    CK_CHEB_REASON_NONE = 0,
    CK_CHEB_REASON_HORIZON = 1,
    CK_CHEB_REASON_NONFINITE = 2,
    CK_CHEB_REASON_GROWTH = 3,
    CK_CHEB_REASON_TOLERANCE = 4
} ck_cheb_reason;

typedef struct {
    double tolerance;
    size_t degree;
} ck_cheb_options;

typedef struct {
    ck_ad2_info ad2;
    double rho;
    double constant_defect;
    double escape_weight;
    double estimated_error;
    size_t degree;
    size_t chebyshev_tracers;
    size_t fallback_tracers;
} ck_cheb_info;

typedef struct {
    double estimated_error;
    double mean;
    double boundary_norm;
    double boundary_ceiling;
    size_t degree;
    ck_cheb_backend last_used;
    ck_cheb_reason reason;
} ck_cheb_tracer_info;

/* A null options pointer selects absolute tolerance 0.001 and degree 56.
 * An explicit degree must be from 1 to 64. The plan owns the AD2 weights
 * and reusable scratch space. The caller can release the face arrays. */
ck_ad2_status ck_cheb_plan_create(const ck_ad2_config *config, const ck_cheb_options *options,
                                 ck_cheb_plan **out);
ck_cheb_info ck_cheb_plan_info(const ck_cheb_plan *plan);
ck_cheb_tracer_info ck_cheb_plan_tracer_info(const ck_cheb_plan *plan, size_t tracer);

/* Fields follow the AD2 [y,x,tracer] layout. Input may alias output. On
 * failure, the caller's output is unchanged. The plan permits one solve at
 * a time. The estimate includes repeated binary64 roundoff and serves as
 * a numerical diagnostic. DBL_MAX marks an unavailable estimate. Rho is
 * the padded row sum upper bound, clamped from below at one. Escape weight
 * includes the coefficient walk allowance. Tracer degree gives the last
 * attempted basis index, capped by the polynomial degree. */
ck_ad2_status ck_cheb_solve(ck_cheb_plan *plan, const double *initial, double *out);

/* The observer sees each stored vector in order, from v0 through v(m+1)
 * on a complete recurrence. Early fallback can end the sequence. Each
 * vector is valid during the callback. The observer must leave the plan,
 * input, vector data and floating-point environment intact. */
typedef void (*ck_cheb_observer)(size_t tracer, size_t degree, const double *vector,
                                 size_t cells, void *context);
ck_ad2_status ck_cheb_solve_observed(ck_cheb_plan *plan, const double *initial, double *out,
                                    ck_cheb_observer observer, void *context);
void ck_cheb_plan_destroy(ck_cheb_plan *plan);

#endif
