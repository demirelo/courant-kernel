#include "burgers_plane_internal.h"
#include "burgers_plane_generated.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(long) == 8 && sizeof(void *) == 8 && sizeof(size_t) == 8 && sizeof(double) == 8 &&
                   FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 && FLT_EVAL_METHOD == 0,
               "CK planar Burgers requires LP64 and binary64");

#define BP_STAGE ck_burgers_plane_generated_stage
#define BP_X_RECONSTRUCT ck_bp_generated_x_reconstruct
#define BP_Y_RECONSTRUCT ck_bp_generated_y_reconstruct
#define BP_X_WAVES ck_bp_generated_x_waves
#define BP_Y_WAVES ck_bp_generated_y_waves
#define BP_X_FLUX ck_bp_generated_x_flux
#define BP_Y_FLUX ck_bp_generated_y_flux
#include "burgers_plane_spatial.inc"

static ck_burgers_plane_status validate(const ck_burgers_plane_config *config,
                                        const double *initial, double *out, ck_burgers_plane_stage stage)
{
    if (config == NULL || initial == NULL || out == NULL || stage == NULL ||
        config->n < 3 || config->steps == 0 || config->steps > SIZE_MAX / 2 ||
        (config->periodic_x != 0 && config->periodic_x != 1) ||
        (config->periodic_y != 0 && config->periodic_y != 1) ||
        config->n > SIZE_MAX / (7 * sizeof(double)) / config->n ||
        config->dt <= 0 || config->speed_bound <= 0) {
        return CK_BURGERS_PLANE_INVALID;
    }
    if (!isfinite(config->dt) || !isfinite(config->speed_bound) ||
        !isfinite((double)config->steps * config->dt)) {
        return CK_BURGERS_PLANE_NONFINITE;
    }
    const double scale = config->dt * (double)config->n;
    if (!isfinite(scale)) {
        return CK_BURGERS_PLANE_STABILITY;
    }
    /* Bound both products upward. Doubling a finite binary64 is exact
     * unless it overflows, and binary64 1/3 rounds down. */
    const double upper_scale = nextafter(scale, INFINITY);
    const double upper_half_courant = nextafter(upper_scale * config->speed_bound, INFINITY);
    if (2 * upper_half_courant > 1.0 / 3) {
        return CK_BURGERS_PLANE_STABILITY;
    }
    const size_t cells = config->n * config->n;
    for (size_t i = 0; i < cells; ++i) {
        if (!isfinite(initial[i])) {
            return CK_BURGERS_PLANE_NONFINITE;
        }
        if (fabs(initial[i]) > config->speed_bound) {
            return CK_BURGERS_PLANE_INVALID;
        }
    }
    return CK_BURGERS_PLANE_OK;
}

static ck_burgers_plane_status evolve(const ck_burgers_plane_config *config, size_t cells,
    const double *initial, double *out, ck_burgers_plane_stats *stats,
    ck_burgers_plane_observer observer, void *context, ck_burgers_plane_stage stage, double *work)
{
    const double scale = config->dt * (double)config->n;
    const double mass_weight = config->dt / (double)config->n;
    double *stage1 = work + 2 * cells;
    const ck_burgers_plane_scratch scratch = {
        work + 3 * cells, work + 4 * cells, work + 5 * cells, work + 6 * cells,
    };
    const double *current = initial;
    if (observer != NULL && observer(0, current, NULL, stats, context)) {
        return CK_BURGERS_PLANE_ABORTED;
    }
    for (size_t step = 0; step < config->steps; ++step) {
        double *next = work + (step & 1) * cells;
        const double first_flux = stage(config, scale, current, stage1, scratch);
        const double second_flux = stage(config, scale, stage1, next, scratch);
        for (size_t i = 0; i < cells; ++i) {
            next[i] = 0.5 * current[i] + 0.5 * next[i];
        }
        current = next;
        stats->steps = step + 1;
        stats->rhs_evaluations += 2;
        stats->time = (double)stats->steps * config->dt;
        stats->first_stage_flux = first_flux;
        stats->second_stage_flux = second_flux;
        stats->boundary_mass += mass_weight * (0.5 * first_flux + 0.5 * second_flux);
        if (observer != NULL && observer(stats->steps, current, stage1, stats, context)) {
            return CK_BURGERS_PLANE_ABORTED;
        }
    }
    if (!isfinite(stats->boundary_mass)) {
        return CK_BURGERS_PLANE_NONFINITE;
    }
    for (size_t i = 0; i < cells; ++i) {
        if (!isfinite(current[i])) {
            return CK_BURGERS_PLANE_NONFINITE;
        }
    }
    memcpy(out, current, cells * sizeof(*out));
    return CK_BURGERS_PLANE_OK;
}

__attribute__((noinline)) ck_burgers_plane_status ck_burgers_plane_run(
    const ck_burgers_plane_config *config, const double *initial, double *out,
    ck_burgers_plane_stats *stats, ck_burgers_plane_observer observer, void *context,
    ck_burgers_plane_stage stage)
{
    if (stats == NULL) {
        return CK_BURGERS_PLANE_INVALID;
    }
    *stats = (ck_burgers_plane_stats){0};
    const ck_burgers_plane_status validity = validate(config, initial, out, stage);
    if (validity != CK_BURGERS_PLANE_OK) {
        return validity;
    }
    const size_t cells = config->n * config->n;
    double *work = malloc(7 * cells * sizeof(*work));
    if (work == NULL) {
        return CK_BURGERS_PLANE_ALLOC;
    }
    const ck_burgers_plane_status status = evolve(config, cells, initial, out, stats, observer, context, stage, work);
    free(work);
    return status;
}

ck_burgers_plane_status ck_burgers_plane_solve(
    const ck_burgers_plane_config *config, const double *initial, double *out,
    ck_burgers_plane_stats *stats, ck_burgers_plane_observer observer, void *context)
{
    return ck_burgers_plane_run(config, initial, out, stats, observer, context,
                              ck_burgers_plane_generated_stage);
}
