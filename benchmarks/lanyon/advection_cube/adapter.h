#ifndef CK_ADVECTION_CUBE_ADAPTER_H
#define CK_ADVECTION_CUBE_ADAPTER_H

#include "advection_cube.h"

ck_advection_cube_status ck_advection_cube_public_guarded_solve(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_observer observer, void *context);

ck_advection_cube_status ck_advection_cube_public_raw_solve(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_observer observer, void *context);

ck_advection_cube_status ck_advection_cube_public_guarded_solve_observed(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_stage_observer observer, void *context);

ck_advection_cube_status ck_advection_cube_public_raw_solve_observed(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_stage_observer observer, void *context);

/* Axes zero, one and two are x, y and z. Guard one intercepts an exactly zero directional velocity.
 * Guard zero exposes the raw pinned functions, including their zero case. */
void ck_advection_cube_public_fluctuations(
    int axis, int guard, const double velocity[3], double left, double right, double *minus, double *plus);

#endif
