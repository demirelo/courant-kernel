#include "viscous_line_internal.h"
#include "viscous_line_cfl.h"
#include "viscous_line_generated.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(long) == 8 && sizeof(void *) == 8 && sizeof(size_t) == 8 && sizeof(double) == 8 &&
                   FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 && FLT_EVAL_METHOD == 0,
               "CK viscous line requires LP64 and binary64");

#ifdef CK_VL_COUNT
uint64_t ck_viscous_line_counts[5];

void ck_viscous_line_count_reset(void)
{
    memset(ck_viscous_line_counts, 0, sizeof(ck_viscous_line_counts));
}

void ck_viscous_line_count_read(uint64_t out[5])
{
    memcpy(out, ck_viscous_line_counts, sizeof(ck_viscous_line_counts));
}
#endif

#define VL_STAGE ck_viscous_line_generated_stage
#define VL_RECONSTRUCT(viscosity, previous, center, next, left, right) \
    ck_vl_generated_reconstruct(previous, center, next, left, right)
#define VL_WAVES(viscosity, left, right, minus, plus) \
    ck_vl_generated_waves(left, right, minus, plus)
#define VL_DIFFUSION(viscosity, dx, inverse_dx, left, right) \
    ck_vl_generated_diffusion(viscosity, inverse_dx, left, right)
#define VL_FLUX(viscosity, state) ck_vl_generated_flux(state)
#include "viscous_line_spatial.inc"

static int valid_viscosity(double viscosity)
{
    return viscosity > 0.0;
}

static ck_viscous_line_status validate(const ck_viscous_line_config *config, const double *initial,
                                       double *out, ck_viscous_line_stage stage,
                                       ck_viscous_line_validator provider_valid)
{
    if (config == NULL || initial == NULL || out == NULL || stage == NULL || provider_valid == NULL ||
        config->n == 0 || config->steps == 0 || config->steps > SIZE_MAX / 2 ||
        config->n > SIZE_MAX / (8 * sizeof(double)) ||
        config->dt < 0 || config->viscosity <= 0 || config->speed_bound < 0) {
        return CK_VISCOUS_LINE_INVALID;
    }
    if (!isfinite(config->dt) || !isfinite(config->viscosity) || !isfinite(config->speed_bound) ||
        !isfinite((double)config->steps * config->dt)) {
        return CK_VISCOUS_LINE_NONFINITE;
    }
    if (!provider_valid(config->viscosity)) {
        return CK_VISCOUS_LINE_INVALID;
    }
    if (!isfinite(config->dt * (double)config->n) ||
        !ck_vl_exact_cfl(config->n, config->dt, config->viscosity, config->speed_bound)) {
        return CK_VISCOUS_LINE_STABILITY;
    }
    for (size_t i = 0; i < config->n; ++i) {
        if (!isfinite(initial[i])) {
            return CK_VISCOUS_LINE_NONFINITE;
        }
        if (fabs(initial[i]) > config->speed_bound) {
            return CK_VISCOUS_LINE_INVALID;
        }
    }
    return CK_VISCOUS_LINE_OK;
}

static ck_viscous_line_status evolve(
    const ck_viscous_line_config *config, size_t cells, const double *initial, double *out,
    ck_viscous_line_stats *stats, ck_viscous_line_observer observer,
    ck_viscous_line_stage_observer stage_observer, void *context, ck_viscous_line_stage stage, double *work)
{
    const double scale = config->dt * (double)cells;
    const double dx = 1.0 / (double)cells;
    const double inverse_dx = 1.0 / dx;
    const double viscosity = config->viscosity;
    double *stage1 = work + 2 * cells;
    double *left = work + 3 * cells;
    double *right = work + 4 * cells;
    double *minus = work + 5 * cells;
    double *plus = work + 6 * cells;
    double *diffusive = work + 7 * cells;
    const double *current = initial;
    if ((observer != NULL && observer(0, current, NULL, stats, context)) ||
        (stage_observer != NULL && stage_observer(0, CK_VISCOUS_LINE_INITIAL, current, cells, context))) {
        return CK_VISCOUS_LINE_ABORTED;
    }
    for (size_t step = 1; step <= config->steps; ++step) {
        double *next = work + ((step - 1) & 1) * cells;
        stage(cells, scale, dx, inverse_dx, viscosity, current, stage1, left, right, minus, plus, diffusive);
        if (stage_observer != NULL && stage_observer(step, CK_VISCOUS_LINE_EULER1, stage1, cells, context)) {
            return CK_VISCOUS_LINE_ABORTED;
        }
        stage(cells, scale, dx, inverse_dx, viscosity, stage1, next, left, right, minus, plus, diffusive);
        if (stage_observer != NULL && stage_observer(step, CK_VISCOUS_LINE_EULER2, next, cells, context)) {
            return CK_VISCOUS_LINE_ABORTED;
        }
        for (size_t i = 0; i < cells; ++i) {
            next[i] = 0.5 * current[i] + 0.5 * next[i];
        }
        current = next;
        stats->steps = step;
        stats->rhs_evaluations += 2;
        stats->time = (double)step * config->dt;
        if ((observer != NULL && observer(step, current, stage1, stats, context)) ||
            (stage_observer != NULL && stage_observer(step, CK_VISCOUS_LINE_COMPLETE, current, cells, context))) {
            return CK_VISCOUS_LINE_ABORTED;
        }
    }
    for (size_t i = 0; i < cells; ++i) {
        if (!isfinite(current[i])) {
            return CK_VISCOUS_LINE_NONFINITE;
        }
    }
    memcpy(out, current, cells * sizeof(*out));
    return CK_VISCOUS_LINE_OK;
}

__attribute__((noinline)) ck_viscous_line_status ck_viscous_line_run(
    const ck_viscous_line_config *config, const double *initial, double *out,
    ck_viscous_line_stats *stats, ck_viscous_line_observer observer,
    ck_viscous_line_stage_observer stage_observer, void *context,
    ck_viscous_line_stage stage, ck_viscous_line_validator provider_valid)
{
    if (stats == NULL) {
        return CK_VISCOUS_LINE_INVALID;
    }
    *stats = (ck_viscous_line_stats){0};
    const ck_viscous_line_status validity = validate(config, initial, out, stage, provider_valid);
    if (validity != CK_VISCOUS_LINE_OK) {
        return validity;
    }
    const size_t cells = config->n;
    double *work = malloc(8 * cells * sizeof(*work));
    if (work == NULL) {
        return CK_VISCOUS_LINE_ALLOC;
    }
    const ck_viscous_line_status status = evolve(
        config, cells, initial, out, stats, observer, stage_observer, context, stage, work);
    free(work);
    return status;
}

ck_viscous_line_status ck_viscous_line_solve(
    const ck_viscous_line_config *config, const double *initial, double *out,
    ck_viscous_line_stats *stats, ck_viscous_line_observer observer, void *context)
{
    return ck_viscous_line_run(config, initial, out, stats, observer, NULL, context,
                              ck_viscous_line_generated_stage, valid_viscosity);
}

ck_viscous_line_status ck_viscous_line_solve_observed(
    const ck_viscous_line_config *config, const double *initial, double *out,
    ck_viscous_line_stats *stats, ck_viscous_line_stage_observer observer, void *context)
{
    return ck_viscous_line_run(config, initial, out, stats, NULL, observer, context,
                              ck_viscous_line_generated_stage, valid_viscosity);
}
