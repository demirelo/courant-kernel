#ifndef CK_ADVECTION_CUBE_INTERNAL_H
#define CK_ADVECTION_CUBE_INTERNAL_H

#include "advection_cube.h"

#include <stdint.h>

typedef struct {
    double *left, *right, *minus, *plus;
} ck_advection_cube_scratch;

typedef void (*ck_advection_cube_stage)(
    const ck_advection_cube_config *config, double scale, const double *input, double *output, ck_advection_cube_scratch scratch);

ck_advection_cube_status ck_advection_cube_run(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_observer observer,
    ck_advection_cube_stage_observer stage_observer, void *context, ck_advection_cube_stage stage);

#ifdef CK_AC_COUNT
/* Diagnostic build only. Axes x/y/z, columns entry/reconstruct/waves/update. */
extern uint64_t ck_advection_cube_counts[3][4];
void ck_advection_cube_count_reset(void);
void ck_advection_cube_count_read(uint64_t out[3][4]);
#define AC_COUNT(axis, operation) (++ck_advection_cube_counts[axis][operation])
#else
#define AC_COUNT(axis, operation) ((void)0)
#endif

#endif
