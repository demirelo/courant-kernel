#ifndef CK_BURGERS_CUBE_INTERNAL_H
#define CK_BURGERS_CUBE_INTERNAL_H

#include "burgers_cube.h"

typedef struct {
    double *left, *right, *minus, *plus;
} ck_burgers_cube_scratch;

typedef void (*ck_burgers_cube_stage)(
    size_t n, double scale, const double *input, double *output, ck_burgers_cube_scratch scratch);

ck_burgers_cube_status ck_burgers_cube_run(
    const ck_burgers_cube_config *config, const double *initial, double *out,
    ck_burgers_cube_stats *stats, ck_burgers_cube_observer observer,
    ck_burgers_cube_stage_observer stage_observer, void *context, ck_burgers_cube_stage stage);

#endif
