#include "advection_cube_internal.h"
#include "advection_cube_generated.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(long) == 8 && sizeof(void *) == 8 && sizeof(size_t) == 8 && sizeof(double) == 8 &&
                   FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 && FLT_EVAL_METHOD == 0,
               "CK cube advection requires LP64 and binary64");

#ifdef CK_AC_COUNT
uint64_t ck_advection_cube_counts[3][4];

void ck_advection_cube_count_reset(void)
{
    memset(ck_advection_cube_counts, 0, sizeof(ck_advection_cube_counts));
}

void ck_advection_cube_count_read(uint64_t out[3][4])
{
    memcpy(out, ck_advection_cube_counts, sizeof(ck_advection_cube_counts));
}
#endif

#define AC_STAGE ck_advection_cube_generated_stage
#define AC_X_SWEEP ck_advection_cube_generated_x_sweep
#define AC_Y_SWEEP ck_advection_cube_generated_y_sweep
#define AC_Z_SWEEP ck_advection_cube_generated_z_sweep
#define AC_X_RECONSTRUCT ck_ac_generated_x_reconstruct
#define AC_Y_RECONSTRUCT ck_ac_generated_y_reconstruct
#define AC_Z_RECONSTRUCT ck_ac_generated_z_reconstruct
#define AC_X_WAVES ck_ac_generated_x_waves
#define AC_Y_WAVES ck_ac_generated_y_waves
#define AC_Z_WAVES ck_ac_generated_z_waves
#define AC_X_FLUX ck_ac_generated_x_flux
#define AC_Y_FLUX ck_ac_generated_y_flux
#define AC_Z_FLUX ck_ac_generated_z_flux
#include "advection_cube_spatial.inc"

static ck_advection_cube_status validate(const ck_advection_cube_config *config, const double *initial,
                                       double *out, ck_advection_cube_stage stage)
{
    if (config == NULL || initial == NULL || out == NULL || stage == NULL ||
        config->n == 0 || config->steps == 0 || config->steps > SIZE_MAX / 2 ||
        config->n > SIZE_MAX / (7 * sizeof(double)) / config->n / config->n ||
        config->dt < 0) {
        return CK_ADVECTION_CUBE_INVALID;
    }
    if (!isfinite(config->dt) || !isfinite(config->velocity[0]) ||
        !isfinite(config->velocity[1]) || !isfinite(config->velocity[2]) ||
        !isfinite((double)config->steps * config->dt)) {
        return CK_ADVECTION_CUBE_NONFINITE;
    }

    const double scale = config->dt * (double)config->n;
    if (!isfinite(scale)) {
        return CK_ADVECTION_CUBE_STABILITY;
    }
    const double ax = fabs(config->velocity[0]);
    const double ay = fabs(config->velocity[1]);
    const double az = fabs(config->velocity[2]);
    if (config->dt != 0 && (ax != 0 || ay != 0 || az != 0)) {
        /* The allocation limit makes n exactly representable. Round each
         * operation up, and compare with binary64 1/3, which rounds down. */
        const double upper_speed = nextafter(nextafter(ax + ay, INFINITY) + az, INFINITY);
        const double upper_courant = nextafter(nextafter(scale, INFINITY) * upper_speed, INFINITY);
        if (upper_courant > 1.0 / 3.0) {
            return CK_ADVECTION_CUBE_STABILITY;
        }
    }

    const size_t cells = config->n * config->n * config->n;
    for (size_t i = 0; i < cells; ++i) {
        if (!isfinite(initial[i])) {
            return CK_ADVECTION_CUBE_NONFINITE;
        }
    }
    return CK_ADVECTION_CUBE_OK;
}

static ck_advection_cube_status evolve(
    const ck_advection_cube_config *config, size_t cells, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_observer observer,
    ck_advection_cube_stage_observer stage_observer, void *context, ck_advection_cube_stage stage, double *work)
{
    const double scale = config->dt * (double)config->n;
    double *stage1 = work + 2 * cells;
    const ck_advection_cube_scratch scratch = {
        work + 3 * cells, work + 4 * cells, work + 5 * cells, work + 6 * cells,
    };
    const double *current = initial;
    if ((observer != NULL && observer(0, current, NULL, stats, context)) ||
        (stage_observer != NULL && stage_observer(0, CK_ADVECTION_CUBE_INITIAL, current, cells, context))) {
        return CK_ADVECTION_CUBE_ABORTED;
    }
    for (size_t step = 1; step <= config->steps; ++step) {
        double *next = work + ((step - 1) & 1) * cells;
        stage(config, scale, current, stage1, scratch);
        if (stage_observer != NULL && stage_observer(step, CK_ADVECTION_CUBE_EULER1, stage1, cells, context)) {
            return CK_ADVECTION_CUBE_ABORTED;
        }
        stage(config, scale, stage1, next, scratch);
        if (stage_observer != NULL && stage_observer(step, CK_ADVECTION_CUBE_EULER2, next, cells, context)) {
            return CK_ADVECTION_CUBE_ABORTED;
        }
        for (size_t i = 0; i < cells; ++i) {
            next[i] = 0.5 * current[i] + 0.5 * next[i];
        }
        current = next;
        stats->steps = step;
        stats->rhs_evaluations += 2;
        stats->time = (double)step * config->dt;
        if ((observer != NULL && observer(step, current, stage1, stats, context)) ||
            (stage_observer != NULL && stage_observer(step, CK_ADVECTION_CUBE_COMPLETE, current, cells, context))) {
            return CK_ADVECTION_CUBE_ABORTED;
        }
    }
    for (size_t i = 0; i < cells; ++i) {
        if (!isfinite(current[i])) {
            return CK_ADVECTION_CUBE_NONFINITE;
        }
    }
    memcpy(out, current, cells * sizeof(*out));
    return CK_ADVECTION_CUBE_OK;
}

__attribute__((noinline)) ck_advection_cube_status ck_advection_cube_run(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_observer observer,
    ck_advection_cube_stage_observer stage_observer, void *context, ck_advection_cube_stage stage)
{
    if (stats == NULL) {
        return CK_ADVECTION_CUBE_INVALID;
    }
    *stats = (ck_advection_cube_stats){0};
    const ck_advection_cube_status validity = validate(config, initial, out, stage);
    if (validity != CK_ADVECTION_CUBE_OK) {
        return validity;
    }
    const size_t cells = config->n * config->n * config->n;
    double *work = malloc(7 * cells * sizeof(*work));
    if (work == NULL) {
        return CK_ADVECTION_CUBE_ALLOC;
    }
    const ck_advection_cube_status status = evolve(
        config, cells, initial, out, stats, observer, stage_observer, context, stage, work);
    free(work);
    return status;
}

ck_advection_cube_status ck_advection_cube_solve(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_observer observer, void *context)
{
    return ck_advection_cube_run(config, initial, out, stats, observer, NULL, context,
                              ck_advection_cube_generated_stage);
}

ck_advection_cube_status ck_advection_cube_solve_observed(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_stage_observer observer, void *context)
{
    return ck_advection_cube_run(config, initial, out, stats, NULL, observer, context,
                              ck_advection_cube_generated_stage);
}
