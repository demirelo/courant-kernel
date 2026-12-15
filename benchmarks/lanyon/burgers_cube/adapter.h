#ifndef CK_BURGERS_CUBE_ADAPTER_H
#define CK_BURGERS_CUBE_ADAPTER_H

#include "burgers_cube.h"

ck_burgers_cube_status ck_burgers_cube_public_guarded_solve(
    const ck_burgers_cube_config *config, const double *initial, double *out,
    ck_burgers_cube_stats *stats, ck_burgers_cube_observer observer, void *context);

ck_burgers_cube_status ck_burgers_cube_public_raw_solve(
    const ck_burgers_cube_config *config, const double *initial, double *out,
    ck_burgers_cube_stats *stats, ck_burgers_cube_observer observer, void *context);

ck_burgers_cube_status ck_burgers_cube_public_guarded_solve_observed(
    const ck_burgers_cube_config *config, const double *initial, double *out,
    ck_burgers_cube_stats *stats, ck_burgers_cube_stage_observer observer, void *context);

ck_burgers_cube_status ck_burgers_cube_public_raw_solve_observed(
    const ck_burgers_cube_config *config, const double *initial, double *out,
    ck_burgers_cube_stats *stats, ck_burgers_cube_stage_observer observer, void *context);

/* Axes zero, one and two are x, y and z. Guard one intercepts two zero traces.
 * Guard zero exposes the raw pinned functions, including their zero case. */
void ck_burgers_cube_public_fluctuations(
    int axis, int guard, double left, double right, double *minus, double *plus);

#endif
