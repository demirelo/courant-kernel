#ifndef CK_BURGERS2_H
#define CK_BURGERS2_H

#include <stddef.h>

typedef struct {
    size_t nx, ny;
    int degree;
    double final_time;
} ck_burgers2_config;

typedef struct {
    size_t steps, rhs_evaluations, x_face_nodes, y_face_nodes;
    double time, dt, max_stage_bound, max_mass_drift;
} ck_burgers2_stats;

typedef enum {
    CK_BURGERS2_OK, CK_BURGERS2_INVALID, CK_BURGERS2_ALLOC,
    CK_BURGERS2_NONFINITE, CK_BURGERS2_STAGE_BOUND
} ck_burgers2_status;

/* Uniform periodic mesh on [0,1]^2. Use degree 1 or 2 and positive time.
 * Arrays contain nx*ny cells in y-major order, each with (degree+1)^2
 * unnormalized tensor Legendre coefficients. Both x indices vary fastest.
 * The solver allocates its own scratch memory. Initial and output can alias.
 * Output changes only on success. The fixed step uses CFL 0.08 and speed
 * bound one, with the bound checked on the initial field and each stage. */
ck_burgers2_status ck_burgers2_solve(ck_burgers2_config config, const double *initial,
                                    double *out, ck_burgers2_stats *stats);

#endif
