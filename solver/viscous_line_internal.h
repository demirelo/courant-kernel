#ifndef CK_VISCOUS_LINE_INTERNAL_H
#define CK_VISCOUS_LINE_INTERNAL_H

#include "viscous_line.h"

#include <stdint.h>

typedef void (*ck_viscous_line_stage)(
    size_t n, double scale, double dx, double inverse_dx, double viscosity,
    const double *input, double *output, double *left, double *right, double *minus,
    double *plus, double *diffusive);

typedef int (*ck_viscous_line_validator)(double viscosity);

ck_viscous_line_status ck_viscous_line_run(
    const ck_viscous_line_config *config, const double *initial, double *out,
    ck_viscous_line_stats *stats, ck_viscous_line_observer observer,
    ck_viscous_line_stage_observer stage_observer, void *context,
    ck_viscous_line_stage stage, ck_viscous_line_validator provider_valid);

#ifdef CK_VL_COUNT
/* Diagnostic build only. Stage, reconstruction, waves, diffusion and update. */
extern uint64_t ck_viscous_line_counts[5];
void ck_viscous_line_count_reset(void);
void ck_viscous_line_count_read(uint64_t out[5]);
#define VL_COUNT(operation) (++ck_viscous_line_counts[operation])
#else
#define VL_COUNT(operation) ((void)0)
#endif

#endif
