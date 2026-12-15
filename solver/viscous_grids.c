#include "viscous_grids_internal.h"
#include "viscous_grids_cfl.h"
#include "viscous_grids_generated.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(long) == 8 && sizeof(void *) == 8 && sizeof(size_t) == 8 && sizeof(double) == 8 &&
                   FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 && FLT_EVAL_METHOD == 0,
               "CK viscous grids require LP64 and binary64");

#ifdef CK_VG_COUNT
uint64_t ck_viscous_grids_counts[3][5];

void ck_viscous_grids_count_reset(void)
{
    memset(ck_viscous_grids_counts, 0, sizeof(ck_viscous_grids_counts));
}

void ck_viscous_grids_count_read(uint64_t out[3][5])
{
    memcpy(out, ck_viscous_grids_counts, sizeof(ck_viscous_grids_counts));
}
#endif

#define VG_D 2
#define VG_STAGE ck_viscous_grids_2d_generated_stage
#define VG_X_SWEEP ck_viscous_grids_2d_generated_x_sweep
#define VG_X_RECONSTRUCT(viscosity, previous, center, next, left, right) \
    ck_vg_generated_reconstruct(previous, center, next, left, right)
#define VG_X_WAVES(viscosity, left, right, minus, plus) \
    ck_vg_generated_waves(left, right, minus, plus)
#define VG_X_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, j) \
    ck_vg_generated_diffusion(viscosity, inverse_dx, input[i], input[j])
#define VG_X_FLUX(viscosity, state) ck_vg_generated_flux(state)
#define VG_Y_SWEEP ck_viscous_grids_2d_generated_y_sweep
#define VG_Y_RECONSTRUCT(viscosity, previous, center, next, left, right) \
    ck_vg_generated_reconstruct(previous, center, next, left, right)
#define VG_Y_WAVES(viscosity, left, right, minus, plus) \
    ck_vg_generated_waves(left, right, minus, plus)
#define VG_Y_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, j) \
    ck_vg_generated_diffusion(viscosity, inverse_dx, input[i], input[j])
#define VG_Y_FLUX(viscosity, state) ck_vg_generated_flux(state)
#include "viscous_grids_spatial.inc"

#define VG_D 3
#define VG_STAGE ck_viscous_grids_3d_generated_stage
#define VG_X_SWEEP ck_viscous_grids_3d_generated_x_sweep
#define VG_X_RECONSTRUCT(viscosity, previous, center, next, left, right) \
    ck_vg_generated_reconstruct(previous, center, next, left, right)
#define VG_X_WAVES(viscosity, left, right, minus, plus) \
    ck_vg_generated_waves(left, right, minus, plus)
#define VG_X_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, j) \
    ck_vg_generated_diffusion(viscosity, inverse_dx, input[i], input[j])
#define VG_X_FLUX(viscosity, state) ck_vg_generated_flux(state)
#define VG_Y_SWEEP ck_viscous_grids_3d_generated_y_sweep
#define VG_Y_RECONSTRUCT(viscosity, previous, center, next, left, right) \
    ck_vg_generated_reconstruct(previous, center, next, left, right)
#define VG_Y_WAVES(viscosity, left, right, minus, plus) \
    ck_vg_generated_waves(left, right, minus, plus)
#define VG_Y_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, j) \
    ck_vg_generated_diffusion(viscosity, inverse_dx, input[i], input[j])
#define VG_Y_FLUX(viscosity, state) ck_vg_generated_flux(state)
#define VG_Z_SWEEP ck_viscous_grids_3d_generated_z_sweep
#define VG_Z_RECONSTRUCT(viscosity, previous, center, next, left, right) \
    ck_vg_generated_reconstruct(previous, center, next, left, right)
#define VG_Z_WAVES(viscosity, left, right, minus, plus) \
    ck_vg_generated_waves(left, right, minus, plus)
#define VG_Z_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, j) \
    ck_vg_generated_diffusion(viscosity, inverse_dx, input[i], input[j])
#define VG_Z_FLUX(viscosity, state) ck_vg_generated_flux(state)
#include "viscous_grids_spatial.inc"

static int valid_viscosity(double viscosity)
{
    return viscosity > 0.0;
}

static ck_viscous_grids_status validate(const ck_viscous_grids_config *config, const double *initial,
                                       double *out, ck_viscous_grids_stage stage,
                                       ck_viscous_grids_validator provider_valid)
{
    if (config == NULL || initial == NULL || out == NULL || stage == NULL || provider_valid == NULL ||
        config->n == 0 || config->steps == 0 || config->steps > SIZE_MAX / 2 ||
        ck_vg_cells(config->d, config->n) == 0 ||
        config->dt < 0 || config->viscosity <= 0 || config->speed_bound < 0) {
        return CK_VISCOUS_GRIDS_INVALID;
    }
    if (!isfinite(config->dt) || !isfinite(config->viscosity) || !isfinite(config->speed_bound) ||
        !isfinite((double)config->steps * config->dt)) {
        return CK_VISCOUS_GRIDS_NONFINITE;
    }
    if (!provider_valid(config->viscosity)) {
        return CK_VISCOUS_GRIDS_INVALID;
    }
    if (!isfinite(config->dt * (double)config->n) ||
        !ck_vg_exact_cfl(config->d, config->n, config->dt, config->viscosity, config->speed_bound)) {
        return CK_VISCOUS_GRIDS_STABILITY;
    }
    const size_t cells = ck_vg_cells(config->d, config->n);
    for (size_t i = 0; i < cells; ++i) {
        if (!isfinite(initial[i])) {
            return CK_VISCOUS_GRIDS_NONFINITE;
        }
        if (fabs(initial[i]) > config->speed_bound) {
            return CK_VISCOUS_GRIDS_INVALID;
        }
    }
    return CK_VISCOUS_GRIDS_OK;
}

static ck_viscous_grids_status evolve(
    const ck_viscous_grids_config *config, size_t cells, const double *initial, double *out,
    ck_viscous_grids_stats *stats, ck_viscous_grids_observer observer,
    ck_viscous_grids_stage_observer stage_observer, void *context, ck_viscous_grids_stage stage, double *work)
{
    const size_t n = config->n;
    const double scale = config->dt * (double)n;
    const double dx = 1.0 / (double)n;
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
        (stage_observer != NULL && stage_observer(0, CK_VISCOUS_GRIDS_INITIAL, current, cells, context))) {
        return CK_VISCOUS_GRIDS_ABORTED;
    }
    for (size_t step = 1; step <= config->steps; ++step) {
        double *next = work + ((step - 1) & 1) * cells;
        stage(n, scale, dx, inverse_dx, viscosity, current, stage1, left, right, minus, plus, diffusive);
        if (stage_observer != NULL && stage_observer(step, CK_VISCOUS_GRIDS_EULER1, stage1, cells, context)) {
            return CK_VISCOUS_GRIDS_ABORTED;
        }
        stage(n, scale, dx, inverse_dx, viscosity, stage1, next, left, right, minus, plus, diffusive);
        if (stage_observer != NULL && stage_observer(step, CK_VISCOUS_GRIDS_EULER2, next, cells, context)) {
            return CK_VISCOUS_GRIDS_ABORTED;
        }
        for (size_t i = 0; i < cells; ++i) {
            next[i] = 0.5 * current[i] + 0.5 * next[i];
        }
        current = next;
        stats->steps = step;
        stats->rhs_evaluations += 2;
        stats->time = (double)step * config->dt;
        if ((observer != NULL && observer(step, current, stage1, stats, context)) ||
            (stage_observer != NULL && stage_observer(step, CK_VISCOUS_GRIDS_COMPLETE, current, cells, context))) {
            return CK_VISCOUS_GRIDS_ABORTED;
        }
    }
    for (size_t i = 0; i < cells; ++i) {
        if (!isfinite(current[i])) {
            return CK_VISCOUS_GRIDS_NONFINITE;
        }
    }
    memcpy(out, current, cells * sizeof(*out));
    return CK_VISCOUS_GRIDS_OK;
}

__attribute__((noinline)) ck_viscous_grids_status ck_viscous_grids_run(
    const ck_viscous_grids_config *config, const double *initial, double *out,
    ck_viscous_grids_stats *stats, ck_viscous_grids_observer observer,
    ck_viscous_grids_stage_observer stage_observer, void *context,
    ck_viscous_grids_stage stage, ck_viscous_grids_validator provider_valid)
{
    if (stats == NULL) {
        return CK_VISCOUS_GRIDS_INVALID;
    }
    *stats = (ck_viscous_grids_stats){0};
    const ck_viscous_grids_status validity = validate(config, initial, out, stage, provider_valid);
    if (validity != CK_VISCOUS_GRIDS_OK) {
        return validity;
    }
    const size_t cells = ck_vg_cells(config->d, config->n);
    double *work = malloc(8 * cells * sizeof(*work));
    if (work == NULL) {
        return CK_VISCOUS_GRIDS_ALLOC;
    }
    const ck_viscous_grids_status status = evolve(
        config, cells, initial, out, stats, observer, stage_observer, context, stage, work);
    free(work);
    return status;
}

ck_viscous_grids_status ck_viscous_grids_solve(
    const ck_viscous_grids_config *config, const double *initial, double *out,
    ck_viscous_grids_stats *stats, ck_viscous_grids_observer observer, void *context)
{
    return ck_viscous_grids_run(config, initial, out, stats, observer, NULL, context,
                              config != NULL && config->d == 3 ?
                                  ck_viscous_grids_3d_generated_stage : ck_viscous_grids_2d_generated_stage,
                              valid_viscosity);
}

ck_viscous_grids_status ck_viscous_grids_solve_observed(
    const ck_viscous_grids_config *config, const double *initial, double *out,
    ck_viscous_grids_stats *stats, ck_viscous_grids_stage_observer observer, void *context)
{
    return ck_viscous_grids_run(config, initial, out, stats, NULL, observer, context,
                              config != NULL && config->d == 3 ?
                                  ck_viscous_grids_3d_generated_stage : ck_viscous_grids_2d_generated_stage,
                              valid_viscosity);
}
