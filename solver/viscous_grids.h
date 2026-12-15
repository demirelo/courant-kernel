#ifndef CK_VISCOUS_GRIDS_H
#define CK_VISCOUS_GRIDS_H

#include <stddef.h>

typedef struct {
    size_t d, n, steps;
    double dt, viscosity, speed_bound;
} ck_viscous_grids_config;

typedef struct {
    size_t steps, rhs_evaluations;
    double time, boundary_mass, first_stage_flux, second_stage_flux;
} ck_viscous_grids_stats;

typedef enum {
    CK_VISCOUS_GRIDS_OK = 0, CK_VISCOUS_GRIDS_INVALID, CK_VISCOUS_GRIDS_STABILITY,
    CK_VISCOUS_GRIDS_ALLOC, CK_VISCOUS_GRIDS_NONFINITE, CK_VISCOUS_GRIDS_ABORTED
} ck_viscous_grids_status;

/* Step zero has no first Euler stage. All field pointers are read-only
 * and valid until the callback returns. A nonzero return aborts the solve. */
typedef int (*ck_viscous_grids_observer)(size_t step, const double *current, const double *stage1,
                                       const ck_viscous_grids_stats *stats, void *context);

enum {
    CK_VISCOUS_GRIDS_INITIAL, CK_VISCOUS_GRIDS_EULER1, CK_VISCOUS_GRIDS_EULER2, CK_VISCOUS_GRIDS_COMPLETE
};
/* The initial phase has step zero. All three later phases use the
 * upcoming complete step number. The same pointer and abort rules apply. */
typedef int (*ck_viscous_grids_stage_observer)(size_t step, int phase, const double *field,
                                             size_t cells, void *context);

/* Periodic unit square (d=2) or cube (d=3), x-fast fields,
 * n and steps >= 1, dt >= 0, viscosity > 0,
 * speed_bound >= 0. Every input |q| is at most speed_bound. The exact
 * binary64-input CFL test includes equality. Initial and output may
 * overlap. Config and stats use disjoint storage from each other and
 * the fields. Output is written only on success. Boundary mass and
 * stage boundary fluxes are zero by periodicity. */
ck_viscous_grids_status ck_viscous_grids_solve(
    const ck_viscous_grids_config *config, const double *initial, double *out,
    ck_viscous_grids_stats *stats, ck_viscous_grids_observer observer, void *context);

ck_viscous_grids_status ck_viscous_grids_solve_observed(
    const ck_viscous_grids_config *config, const double *initial, double *out,
    ck_viscous_grids_stats *stats, ck_viscous_grids_stage_observer observer, void *context);

#endif
