#ifndef CK_BURGERS_PLANE_INTERNAL_H
#define CK_BURGERS_PLANE_INTERNAL_H

#include "burgers_plane.h"

typedef struct {
    double *left, *right, *minus, *plus;
} ck_burgers_plane_scratch;

typedef double (*ck_burgers_plane_stage)(
    const ck_burgers_plane_config *config, double scale, const double *input, double *output,
    ck_burgers_plane_scratch scratch);

ck_burgers_plane_status ck_burgers_plane_run(
    const ck_burgers_plane_config *config, const double *initial, double *out,
    ck_burgers_plane_stats *stats, ck_burgers_plane_observer observer, void *context,
    ck_burgers_plane_stage stage);

#endif
