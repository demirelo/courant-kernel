#ifndef CK_BURGERS_PLANE_H
#define CK_BURGERS_PLANE_H

#include <stddef.h>

typedef struct {
    size_t n, steps;
    double dt, speed_bound;
    int periodic_x, periodic_y;
} ck_burgers_plane_config;

typedef struct {
    size_t steps, rhs_evaluations;
    double time, boundary_mass, first_stage_flux, second_stage_flux;
} ck_burgers_plane_stats;

typedef enum {
    CK_BURGERS_PLANE_OK = 0, CK_BURGERS_PLANE_INVALID, CK_BURGERS_PLANE_STABILITY,
    CK_BURGERS_PLANE_ALLOC, CK_BURGERS_PLANE_NONFINITE, CK_BURGERS_PLANE_ABORTED
} ck_burgers_plane_status;

/* The observer runs at step zero with stage1 == NULL, then after every
 * complete step with its first Euler stage. Buffers are valid only during
 * the callback. A nonzero return aborts the solve. */
typedef int (*ck_burgers_plane_observer)(size_t steps, const double *current, const double *stage1,
                                        const ck_burgers_plane_stats *stats, void *context);

/* Unit square, x-fast fields, n >= 3, and steps >= 1. Flags are either
 * one for periodic or zero for copied endpoints. The CFL check rounds up
 * both products in 2*n*dt*speed_bound <= 1/3. It can reject values near
 * equality. Initial and output can overlap. Config and stats must use
 * separate storage from each other and the fields. Output is written only
 * on success. The stage fluxes sum physical endpoint influx over all open
 * lines. Boundary mass includes dx*dt and both stages. */
ck_burgers_plane_status ck_burgers_plane_solve(
    const ck_burgers_plane_config *config, const double *initial, double *out,
    ck_burgers_plane_stats *stats, ck_burgers_plane_observer observer, void *context);

#endif
