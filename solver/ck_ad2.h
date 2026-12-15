#ifndef CK_AD2_H
#define CK_AD2_H

#include <stddef.h>

typedef struct ck_ad2_plan ck_ad2_plan;

typedef enum {
    CK_AD2_OK = 0,
    CK_AD2_INVALID,
    CK_AD2_PE,
    CK_AD2_DIVERGENCE,
    CK_AD2_ALLOC,
    CK_AD2_NONFINITE
} ck_ad2_status;

typedef struct {
    size_t n;
    size_t batch;
    double diffusivity;
    double final_time;
    double divergence_tol;
    const double *east;
    const double *north;
} ck_ad2_config;

typedef struct {
    size_t steps;
    double dt;
    double max_peclet;
    double max_abs_divergence;
} ck_ad2_info;

/*
 * The grid has n >= 3 cells on each axis of the periodic unit square.
 * East and north each contain n*n physical velocities at positive-oriented
 * faces, indexed by y*n + x. The north face points in the positive y direction.
 * The computed divergence in 1/s must be within divergence_tol and within
 * 64 * DBL_EPSILON * n times the maximum absolute speed on the cell's four faces.
 * A zero limit requires a zero residual.
 * The caller can release the face arrays after plan creation.
 */
ck_ad2_status ck_ad2_plan_create(const ck_ad2_config *config, ck_ad2_plan **out);

/* A null plan returns a zero-initialized report. */
ck_ad2_info ck_ad2_plan_info(const ck_ad2_plan *plan);

/*
 * Fields contain n*n*batch binary64 values in [y, x, tracer] order.
 * Initial and output may be the same array. This function writes output only
 * on success. A plan owns its workspace and permits one solve at a time.
 */
ck_ad2_status ck_ad2_solve(ck_ad2_plan *plan, const double *initial, double *out);

void ck_ad2_plan_destroy(ck_ad2_plan *plan);

#endif
