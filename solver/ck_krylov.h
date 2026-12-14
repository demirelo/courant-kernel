#ifndef CK_KRYLOV_H
#define CK_KRYLOV_H

#include "ck_ad2.h"

typedef struct ck_krylov_plan ck_krylov_plan;

typedef enum {
    CK_KRYLOV_NOT_RUN = 0,
    CK_KRYLOV_ARNOLDI = 1,
    CK_KRYLOV_REPEATED = 2
} ck_krylov_backend;

typedef struct {
    double tolerance;
    size_t max_degree;
} ck_krylov_options;

typedef struct {
    ck_ad2_info ad2;
    double rho;
    double estimated_error;
    size_t degree;
    size_t arnoldi_tracers;
    size_t fallback_tracers;
} ck_krylov_info;

typedef struct {
    double estimated_error;
    size_t degree;
    ck_krylov_backend last_used;
} ck_krylov_tracer_info;

/*
 * The options give an absolute error tolerance and a basis limit from 1 to
 * 64 inclusive. The plan owns its AD2 weights and reuses its memory.
 * The caller can release the face arrays after construction.
 */
ck_ad2_status ck_krylov_plan_create(const ck_ad2_config *config, const ck_krylov_options *options,
                                   ck_krylov_plan **out);

/*
 * Per-tracer reports hold the last attempted basis size and error estimate.
 * DBL_MAX means the estimate is unavailable. The plan reports their maxima
 * and the number of tracers that used each path. Rho estimates an upper
 * bound on the maximum stored row sum. DBL_MAX means rho is unavailable.
 */
ck_krylov_info ck_krylov_plan_info(const ck_krylov_plan *plan);
ck_krylov_tracer_info ck_krylov_plan_tracer_info(const ck_krylov_plan *plan, size_t tracer);

/*
 * Fields have n*n*batch binary64 values in [y,x,tracer] order. Input and
 * output may alias. No output is written on failure. The numerical estimate
 * compares the mean-centered Arnoldi result with the exact recurrence on
 * stored weights. It includes the constant-mode defect, centering and
 * reconstruction roundoff, and rounding in the repeated binary64 update.
 * This estimate is not a floating-point certificate. Tracers outside the
 * tolerance or with unsafe arithmetic use the ordinary AD2 update.
 */
ck_ad2_status ck_krylov_solve(ck_krylov_plan *plan, const double *initial, double *out);
void ck_krylov_plan_destroy(ck_krylov_plan *plan);

#endif
