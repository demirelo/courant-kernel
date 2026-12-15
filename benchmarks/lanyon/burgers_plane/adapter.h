#ifndef CK_BURGERS_PLANE_ADAPTER_H
#define CK_BURGERS_PLANE_ADAPTER_H

#include "burgers_plane.h"

ck_burgers_plane_status ck_burgers_plane_public_guarded_solve(
    const ck_burgers_plane_config *config, const double *initial, double *out,
    ck_burgers_plane_stats *stats, ck_burgers_plane_observer observer, void *context);

ck_burgers_plane_status ck_burgers_plane_public_raw_solve(
    const ck_burgers_plane_config *config, const double *initial, double *out,
    ck_burgers_plane_stats *stats, ck_burgers_plane_observer observer, void *context);

/* Axis zero is x and axis one is y. Guard one intercepts two zero traces.
 * Guard zero exposes the raw pinned functions, including their zero case. */
void ck_burgers_plane_public_fluctuations(
    int axis, int guard, double left, double right, double *minus, double *plus);

#endif
