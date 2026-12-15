#include "burgers_cube_internal.h"
#include "burgers_cube_generated.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(long) == 8 && sizeof(void *) == 8 && sizeof(size_t) == 8 && sizeof(double) == 8 &&
                   FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 && FLT_EVAL_METHOD == 0,
               "CK cubic Burgers requires LP64 and binary64");

#define BC_STAGE ck_burgers_cube_generated_stage
#define BC_X_RECONSTRUCT ck_bc_generated_x_reconstruct
#define BC_Y_RECONSTRUCT ck_bc_generated_y_reconstruct
#define BC_Z_RECONSTRUCT ck_bc_generated_z_reconstruct
#define BC_X_WAVES ck_bc_generated_x_waves
#define BC_Y_WAVES ck_bc_generated_y_waves
#define BC_Z_WAVES ck_bc_generated_z_waves
#define BC_X_FLUX ck_bc_generated_x_flux
#define BC_Y_FLUX ck_bc_generated_y_flux
#define BC_Z_FLUX ck_bc_generated_z_flux
#include "burgers_cube_spatial.inc"

static ck_burgers_cube_status validate(const ck_burgers_cube_config *config, const double *initial,
                                       double *out, ck_burgers_cube_stage stage)
{
    if (config == NULL || initial == NULL || out == NULL || stage == NULL ||
        config->n == 0 || config->steps == 0 || config->steps > SIZE_MAX / 2 ||
        config->n > SIZE_MAX / (7 * sizeof(double)) / config->n / config->n ||
        config->dt <= 0 || config->speed_bound <= 0) {
        return CK_BURGERS_CUBE_INVALID;
    }
    if (!isfinite(config->dt) || !isfinite(config->speed_bound) ||
        !isfinite((double)config->steps * config->dt)) {
        return CK_BURGERS_CUBE_NONFINITE;
    }

    /* n is exactly representable under the allocation bound. Round up
     * each CFL product and compare with binary64 1/3, which rounds down. */
    const double upper_scale = nextafter(config->dt * (double)config->n, INFINITY);
    const double upper_one_axis = nextafter(upper_scale * config->speed_bound, INFINITY);
    const double upper_courant = nextafter(3.0 * upper_one_axis, INFINITY);
    if (upper_courant > 1.0 / 3.0) {
        return CK_BURGERS_CUBE_STABILITY;
    }

    const size_t cells = config->n * config->n * config->n;
    for (size_t i = 0; i < cells; ++i) {
        if (!isfinite(initial[i])) {
            return CK_BURGERS_CUBE_NONFINITE;
        }
        if (fabs(initial[i]) > config->speed_bound) {
            return CK_BURGERS_CUBE_INVALID;
        }
    }
    return CK_BURGERS_CUBE_OK;
}

static ck_burgers_cube_status evolve(
    const ck_burgers_cube_config *config, size_t cells, const double *initial, double *out,
    ck_burgers_cube_stats *stats, ck_burgers_cube_observer observer,
    ck_burgers_cube_stage_observer stage_observer, void *context, ck_burgers_cube_stage stage, double *work)
{
    const double scale = config->dt * (double)config->n;
    double *stage1 = work + 2 * cells;
    const ck_burgers_cube_scratch scratch = {
        work + 3 * cells, work + 4 * cells, work + 5 * cells, work + 6 * cells,
    };
    const double *current = initial;
    if ((observer != NULL && observer(0, current, NULL, stats, context)) ||
        (stage_observer != NULL && stage_observer(0, CK_BURGERS_CUBE_INITIAL, current, cells, context))) {
        return CK_BURGERS_CUBE_ABORTED;
    }
    for (size_t step = 1; step <= config->steps; ++step) {
        double *next = work + ((step - 1) & 1) * cells;
        stage(config->n, scale, current, stage1, scratch);
        if (stage_observer != NULL && stage_observer(step, CK_BURGERS_CUBE_EULER1, stage1, cells, context)) {
            return CK_BURGERS_CUBE_ABORTED;
        }
        stage(config->n, scale, stage1, next, scratch);
        if (stage_observer != NULL && stage_observer(step, CK_BURGERS_CUBE_EULER2, next, cells, context)) {
            return CK_BURGERS_CUBE_ABORTED;
        }
        for (size_t i = 0; i < cells; ++i) {
            next[i] = 0.5 * current[i] + 0.5 * next[i];
        }
        current = next;
        stats->steps = step;
        stats->rhs_evaluations += 2;
        stats->time = (double)step * config->dt;
        if ((observer != NULL && observer(step, current, stage1, stats, context)) ||
            (stage_observer != NULL && stage_observer(step, CK_BURGERS_CUBE_COMPLETE, current, cells, context))) {
            return CK_BURGERS_CUBE_ABORTED;
        }
    }
    for (size_t i = 0; i < cells; ++i) {
        if (!isfinite(current[i])) {
            return CK_BURGERS_CUBE_NONFINITE;
        }
    }
    memcpy(out, current, cells * sizeof(*out));
    return CK_BURGERS_CUBE_OK;
}

__attribute__((noinline)) ck_burgers_cube_status ck_burgers_cube_run(
    const ck_burgers_cube_config *config, const double *initial, double *out,
    ck_burgers_cube_stats *stats, ck_burgers_cube_observer observer,
    ck_burgers_cube_stage_observer stage_observer, void *context, ck_burgers_cube_stage stage)
{
    if (stats == NULL) {
        return CK_BURGERS_CUBE_INVALID;
    }
    *stats = (ck_burgers_cube_stats){0};
    const ck_burgers_cube_status validity = validate(config, initial, out, stage);
    if (validity != CK_BURGERS_CUBE_OK) {
        return validity;
    }
    const size_t cells = config->n * config->n * config->n;
    double *work = malloc(7 * cells * sizeof(*work));
    if (work == NULL) {
        return CK_BURGERS_CUBE_ALLOC;
    }
    const ck_burgers_cube_status status = evolve(
        config, cells, initial, out, stats, observer, stage_observer, context, stage, work);
    free(work);
    return status;
}

ck_burgers_cube_status ck_burgers_cube_solve(
    const ck_burgers_cube_config *config, const double *initial, double *out,
    ck_burgers_cube_stats *stats, ck_burgers_cube_observer observer, void *context)
{
    return ck_burgers_cube_run(config, initial, out, stats, observer, NULL, context,
                              ck_burgers_cube_generated_stage);
}

ck_burgers_cube_status ck_burgers_cube_solve_observed(
    const ck_burgers_cube_config *config, const double *initial, double *out,
    ck_burgers_cube_stats *stats, ck_burgers_cube_stage_observer observer, void *context)
{
    return ck_burgers_cube_run(config, initial, out, stats, NULL, observer, context,
                              ck_burgers_cube_generated_stage);
}
