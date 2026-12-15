#include "wave1_internal.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   DBL_MIN_EXP == -1021 && sizeof(double) == 8,
               "CK wave1 requires binary64 double");
_Static_assert(FLT_EVAL_METHOD == 0, "CK wave1 requires binary64 intermediate results");

static inline double minmod(double a, double b)
{
    const double lo = a < b ? a : b;
    const double hi = a > b ? a : b;
    return (lo > 0.0 ? lo : 0.0) + (hi < 0.0 ? hi : 0.0);
}

static inline void reconstruct(const ck_wave1_plan *p, double previous, double q, double next,
                               double *left, double *right)
{
    const double offset = (0.5 * p->predictor) * minmod(q - previous, next - q);
    *left = q - offset;
    *right = q + offset;
}

static inline void waves(const ck_wave1_plan *p, double left, double right,
                         double *left_wave, double *right_wave)
{
    const double jump = right - left;
    *left_wave = p->negative_speed * jump;
    *right_wave = p->positive_speed * jump;
}

static inline double cell_flux(const ck_wave1_plan *p, double left, double right)
{
    return p->velocity * (right - left);
}

#define WAVE1_UPDATE wave1_native_update
#include "wave1_spatial.h"

ck_wave1_status wave1_create(const ck_wave1_config *cfg, ck_wave1_plan **out, wave1_update update)
{
    if (!out) {
        return CK_WAVE1_INVALID;
    }
    *out = NULL;
    if (!cfg || cfg->cells < 3 || !update ||
        cfg->cells > (SIZE_MAX - sizeof(ck_wave1_plan)) / (6 * sizeof(double))) {
        return CK_WAVE1_INVALID;
    }
    if (!isfinite(cfg->length) || !isfinite(cfg->velocity) ||
        !isfinite(cfg->final_time) || !isfinite(cfg->cfl)) {
        return CK_WAVE1_NONFINITE;
    }
    if (cfg->length <= 0.0 || cfg->final_time <= 0.0 || cfg->cfl <= 0.0 || cfg->cfl > 1.0) {
        return CK_WAVE1_INVALID;
    }

    const size_t n = cfg->cells;
    const double dx = cfg->length / (double)n;
    if (dx <= 0.0) {
        return CK_WAVE1_INVALID;
    }
    const double speed = fabs(cfg->velocity);
    double steps = fmax(1.0, ceil(((speed / dx) * cfg->final_time) / cfg->cfl));
    if (!isfinite(steps) || steps >= (double)SIZE_MAX) {
        return CK_WAVE1_INVALID;
    }
    double dt = cfg->final_time / steps;
    double scale = dt / dx;
    double cfl = speed * scale;
    /* Guard a rounding overshoot at the stability ceiling. */
    if (cfl > 1.0 && steps + 1.0 > steps && steps + 1.0 < (double)SIZE_MAX) {
        steps += 1.0;
        dt = cfg->final_time / steps;
        scale = dt / dx;
        cfl = speed * scale;
    }
    if (dt <= 0.0 || scale <= 0.0 || !isfinite(scale) || cfl > 1.0) {
        return CK_WAVE1_INVALID;
    }

    ck_wave1_plan *p = malloc(sizeof(*p) + 6 * n * sizeof(double));
    if (!p) {
        return CK_WAVE1_ALLOC;
    }
    p->info = (ck_wave1_info){(size_t)steps, dx, dt};
    p->n = n;
    p->velocity = cfg->velocity;
    /* C fmin/fmax need not preserve the requested sign on zero ties. */
    p->positive_speed = signbit(cfg->velocity) ? 0.0 : cfg->velocity;
    p->negative_speed = signbit(cfg->velocity) ? cfg->velocity : 0.0;
    p->scale = scale;
    p->predictor = 1.0 - cfl;
    p->update = update;
    p->left = p->storage;
    p->right = p->left + n;
    p->left_wave = p->right + n;
    p->right_wave = p->left_wave + n;
    p->work[0] = p->right_wave + n;
    p->work[1] = p->work[0] + n;
    *out = p;
    return CK_WAVE1_OK;
}

ck_wave1_status ck_wave1_plan_create(const ck_wave1_config *cfg, ck_wave1_plan **out)
{
    return wave1_create(cfg, out, wave1_native_update);
}

ck_wave1_info ck_wave1_plan_info(const ck_wave1_plan *p)
{
    return p == NULL ? (ck_wave1_info){0} : p->info;
}

void ck_wave1_plan_destroy(ck_wave1_plan *p)
{
    free(p);
}

static ck_wave1_status advance(ck_wave1_plan *p, size_t steps, const double *initial, double *out)
{
    if (!p || !initial || !out) {
        return CK_WAVE1_INVALID;
    }
    const size_t n = p->n;
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(initial[i])) {
            return CK_WAVE1_NONFINITE;
        }
    }

    const double *current = initial;
    for (size_t step = 0; step < steps; ++step) {
        double *next = p->work[step % 2];
        p->update(p, current, next);
        current = next;
    }
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(current[i])) {
            return CK_WAVE1_NONFINITE;
        }
    }
    memcpy(out, current, n * sizeof(*out));
    return CK_WAVE1_OK;
}

ck_wave1_status ck_wave1_solve(ck_wave1_plan *p, const double *initial, double *out)
{
    return advance(p, p == NULL ? 0 : p->info.steps, initial, out);
}

ck_wave1_status ck_wave1_step(ck_wave1_plan *p, const double *initial, double *out)
{
    return advance(p, 1, initial, out);
}
