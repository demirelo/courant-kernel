#ifndef CK_ADVECTION_CUBE_H
#define CK_ADVECTION_CUBE_H

#include <stddef.h>

typedef struct {
    size_t n, steps;
    double dt, velocity[3];
} ck_advection_cube_config;

typedef struct {
    size_t steps, rhs_evaluations;
    double time, boundary_mass, first_stage_flux, second_stage_flux;
} ck_advection_cube_stats;

typedef enum {
    CK_ADVECTION_CUBE_OK = 0, CK_ADVECTION_CUBE_INVALID, CK_ADVECTION_CUBE_STABILITY,
    CK_ADVECTION_CUBE_ALLOC, CK_ADVECTION_CUBE_NONFINITE, CK_ADVECTION_CUBE_ABORTED
} ck_advection_cube_status;

/* Step zero has no first Euler stage. All field pointers are read-only
 * and valid until the callback returns. A nonzero return aborts the solve. */
typedef int (*ck_advection_cube_observer)(size_t step, const double *current, const double *stage1,
                                       const ck_advection_cube_stats *stats, void *context);

enum {
    CK_ADVECTION_CUBE_INITIAL, CK_ADVECTION_CUBE_EULER1, CK_ADVECTION_CUBE_EULER2, CK_ADVECTION_CUBE_COMPLETE
};
/* The initial phase has step zero. All three later phases use the
 * upcoming complete step number. The same pointer and abort rules apply. */
typedef int (*ck_advection_cube_stage_observer)(size_t step, int phase, const double *field,
                                             size_t cells, void *context);

/* Periodic unit cube, x-fast layout, n and steps >= 1, dt >= 0.
 * The conservative binary64 guard can reject values near n*dt*sum(abs(velocity)) = 1/3.
 * Initial and output may overlap. Config and stats each use separate
 * storage, disjoint from the fields. Output is written only on success.
 * Boundary mass and stage boundary fluxes are zero by periodicity. */
ck_advection_cube_status ck_advection_cube_solve(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_observer observer, void *context);

ck_advection_cube_status ck_advection_cube_solve_observed(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_stage_observer observer, void *context);

#endif
