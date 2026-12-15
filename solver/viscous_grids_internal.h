#ifndef CK_VISCOUS_GRIDS_INTERNAL_H
#define CK_VISCOUS_GRIDS_INTERNAL_H

#include "viscous_grids.h"

#include <stdint.h>

typedef void (*ck_viscous_grids_stage)(
    size_t n, double scale, double dx, double inverse_dx, double viscosity,
    const double *input, double *output, double *left, double *right, double *minus,
    double *plus, double *diffusive);

typedef int (*ck_viscous_grids_validator)(double viscosity);

ck_viscous_grids_status ck_viscous_grids_run(
    const ck_viscous_grids_config *config, const double *initial, double *out,
    ck_viscous_grids_stats *stats, ck_viscous_grids_observer observer,
    ck_viscous_grids_stage_observer stage_observer, void *context,
    ck_viscous_grids_stage stage, ck_viscous_grids_validator provider_valid);

/* Move along one x-fast direction, with wrap inside that coordinate. */
static inline size_t ck_vg_neighbor(size_t i, size_t n, size_t stride, int forward)
{
    const size_t coordinate = (i / stride) % n;
    const size_t wrap = (n - 1) * stride;
    if (forward) {
        return coordinate == n - 1 ? i - wrap : i + stride;
    }
    return coordinate == 0 ? i + wrap : i - stride;
}

static inline size_t ck_vg_stride(size_t n, size_t axis)
{
    return axis == 0 ? 1 : axis == 1 ? n : n * n;
}

/* Return zero for an unsupported dimension or allocation overflow. */
static inline size_t ck_vg_cells(size_t d, size_t n)
{
    if ((d != 2 && d != 3) || n == 0 || n > SIZE_MAX / (8 * sizeof(double)) / n) {
        return 0;
    }
    const size_t plane = n * n;
    if (d == 3) {
        return plane > SIZE_MAX / (8 * sizeof(double)) / n ? 0 : plane * n;
    }
    return plane;
}

#ifdef CK_VG_COUNT
/* Diagnostic build only. Stage, reconstruction, waves, diffusion and update. */
extern uint64_t ck_viscous_grids_counts[3][5];
void ck_viscous_grids_count_reset(void);
void ck_viscous_grids_count_read(uint64_t out[3][5]);
#define VG_COUNT(axis, operation) (++ck_viscous_grids_counts[axis][operation])
#else
#define VG_COUNT(axis, operation) ((void)0)
#endif

#endif
