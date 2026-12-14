#include "fv1_internal.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   DBL_MIN_EXP == -1021 && sizeof(double) == 8,
               "CK FV1 requires binary64 double");
_Static_assert(FLT_EVAL_METHOD == 0, "CK FV1 requires binary64 intermediate results");

static inline double fv1_minmod(double left, double right)
{
    const double lo = left < right ? left : right;
    const double hi = left > right ? left : right;
    return (lo > 0.0 ? lo : 0.0) + (hi < 0.0 ? hi : 0.0);
}

static inline void fv1_reconstruct(const ck_fv1_plan *p, double previous, double q, double next,
                                   double *left, double *right)
{
    (void)p;
    const double half_slope = 0.5 * fv1_minmod(q - previous, next - q);
    *left = q - half_slope;
    *right = q + half_slope;
}

static inline void fv1_waves(const ck_fv1_plan *p, double left, double right,
                              double *left_wave, double *right_wave)
{
    const double jump = right - left;
    *left_wave = p->negative_speed * jump;
    *right_wave = p->positive_speed * jump;
}

static inline double fv1_cell_flux(const ck_fv1_plan *p, double left, double right)
{
    return p->velocity * (right - left);
}

static inline double fv1_diffusion(const ck_fv1_plan *p, double left, double right)
{
    if (p->diffusivity == 0.0) {
        return 0.0;
    }
    return p->diffusivity * ((right - left) / p->info.dx);
}

#define FV1_EULER ck_fv1_euler
#include "fv1_spatial.h"

ck_fv1_status fv1_create(const ck_fv1_config *config, ck_fv1_plan **out,
                         fv1_euler_fn euler)
{
    if (out == NULL) {
        return CK_FV1_INVALID;
    }
    *out = NULL;
    if (config == NULL || euler == NULL || config->cells < 3 ||
        config->cells > (SIZE_MAX - sizeof(ck_fv1_plan)) / (8 * sizeof(double))) {
        return CK_FV1_INVALID;
    }
    if (!isfinite(config->length) || !isfinite(config->velocity) ||
        !isfinite(config->diffusivity) || !isfinite(config->final_time) ||
        !isfinite(config->cfl)) {
        return CK_FV1_NONFINITE;
    }
    if (config->length <= 0.0 || config->diffusivity < 0.0 || config->final_time <= 0.0 ||
        config->cfl <= 0.0 || config->cfl > 1.0) {
        return CK_FV1_INVALID;
    }

    const size_t n = config->cells;
    const double dx = config->length / (double)n;
    if (dx <= 0.0) {
        return CK_FV1_INVALID;
    }
    const double advection_rate = fabs(config->velocity) / dx;
    const double diffusion_rate = (config->diffusivity / dx) / dx;
    const double rate = 1.5 * advection_rate + 2.0 * diffusion_rate;
    const double steps = fmax(1.0, ceil((config->final_time * rate) / config->cfl));
    if (!isfinite(steps) || steps >= (double)SIZE_MAX) {
        return CK_FV1_INVALID;
    }
    const double dt = config->final_time / steps;
    const double scale = dt / dx;
    if (dt <= 0.0 || scale <= 0.0 || !isfinite(scale)) {
        return CK_FV1_INVALID;
    }

    ck_fv1_plan *p = malloc(sizeof(*p) + 8 * n * sizeof(double));
    if (p == NULL) {
        return CK_FV1_ALLOC;
    }
    p->info = (ck_fv1_info){(size_t)steps, dx, dt};
    p->cells = n;
    p->velocity = config->velocity;
    p->diffusivity = config->diffusivity;
    p->positive_speed = fmax(config->velocity, 0.0);
    p->negative_speed = fmin(config->velocity, 0.0);
    p->scale = scale;
    p->euler = euler;
    p->left = p->storage;
    p->right = p->left + n;
    p->left_wave = p->right + n;
    p->right_wave = p->left_wave + n;
    p->diffusion_flux = p->right_wave + n;
    p->stage = p->diffusion_flux + n;
    p->work[0] = p->stage + n;
    p->work[1] = p->work[0] + n;
    *out = p;
    return CK_FV1_OK;
}

ck_fv1_status ck_fv1_plan_create(const ck_fv1_config *config, ck_fv1_plan **out)
{
    return fv1_create(config, out, ck_fv1_euler);
}

ck_fv1_info ck_fv1_plan_info(const ck_fv1_plan *plan)
{
    return plan == NULL ? (ck_fv1_info){0} : plan->info;
}

void ck_fv1_plan_destroy(ck_fv1_plan *plan)
{
    free(plan);
}

static ck_fv1_status advance(ck_fv1_plan *p, size_t steps, const double *initial, double *out)
{
    if (p == NULL || initial == NULL || out == NULL) {
        return CK_FV1_INVALID;
    }
    const size_t n = p->cells;
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(initial[i])) {
            return CK_FV1_NONFINITE;
        }
    }

    const double *current = initial;
    for (size_t step = 0; step < steps; ++step) {
        double *next = p->work[step % 2];
        p->euler(p, current, p->stage);
        p->euler(p, p->stage, next);
        for (size_t i = 0; i < n; ++i) {
            next[i] = 0.5 * current[i] + 0.5 * next[i];
        }
        current = next;
    }
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(current[i])) {
            return CK_FV1_NONFINITE;
        }
    }
    memcpy(out, current, n * sizeof(*out));
    return CK_FV1_OK;
}

ck_fv1_status ck_fv1_solve(ck_fv1_plan *p, const double *initial, double *out)
{
    return advance(p, p == NULL ? 0 : p->info.steps, initial, out);
}

ck_fv1_status ck_fv1_step(ck_fv1_plan *p, const double *initial, double *out)
{
    return advance(p, 1, initial, out);
}
