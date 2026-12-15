#include "fv2_internal.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   DBL_MIN_EXP == -1021 && sizeof(double) == 8,
               "CK FV2 requires binary64 double");
_Static_assert(FLT_EVAL_METHOD == 0, "CK FV2 requires binary64 intermediate results");

static inline double minmod(double a, double b)
{
    const double lo = a < b ? a : b;
    const double hi = a > b ? a : b;
    return (lo > 0.0 ? lo : 0.0) + (hi < 0.0 ? hi : 0.0);
}

static inline double upwind(double speed, double far_left, double left,
                            double right, double far_right)
{
    const double jump = right - left;
    if (speed >= 0.0) {
        return speed * (left + 0.5 * minmod(left - far_left, jump));
    }
    return speed * (right - 0.5 * minmod(jump, far_right - right));
}

static inline double fv2_x_face(const ck_fv2_plan *p, double speed, double far_left,
                               double left, double right, double far_right)
{
    (void)p;
    return upwind(speed, far_left, left, right, far_right);
}

static inline double fv2_y_face(const ck_fv2_plan *p, double speed, double far_left,
                               double left, double right, double far_right)
{
    (void)p;
    return upwind(speed, far_left, left, right, far_right);
}

#define FV2_ROTATION fv2_rotation_euler
#include "fv2_rotation.h"

static inline double fv2_diffusive_face(const ck_fv2_plan *p, double lower, double upper)
{
    return p->diffusivity * ((upper - lower) / p->info.dx);
}

#define FV2_DIFFUSION fv2_diffusion_euler
#include "fv2_diffusion.h"

ck_fv2_status fv2_create(const ck_fv2_config *cfg, ck_fv2_plan **out, fv2_euler euler)
{
    if (!out) {
        return CK_FV2_INVALID;
    }
    *out = NULL;
    if (!cfg || !euler || cfg->cells_per_axis < 3 || !cfg->step_multiple) {
        return CK_FV2_INVALID;
    }
    if (!isfinite(cfg->angular_velocity) || !isfinite(cfg->y_diffusivity) ||
        !isfinite(cfg->final_time) || !isfinite(cfg->cfl)) {
        return CK_FV2_NONFINITE;
    }
    if (cfg->y_diffusivity < 0.0 || cfg->final_time <= 0.0 || cfg->cfl <= 0.0 ||
        cfg->cfl > 1.0 || (cfg->angular_velocity != 0.0 && cfg->y_diffusivity != 0.0)) {
        return CK_FV2_INVALID;
    }

    const size_t n = cfg->cells_per_axis;
    if (n > (SIZE_MAX - sizeof(ck_fv2_plan)) / (6 * sizeof(double)) / n) {
        return CK_FV2_INVALID;
    }
    const size_t cells = n * n;
    const double dx = 1.0 / (double)n;
    const double rotation_rate = (fabs(cfg->angular_velocity) / dx) * (1.0 - dx);
    const double diffusion_rate = (cfg->y_diffusivity / dx) / dx;
    const double euler_rate = 1.5 * rotation_rate + 2.0 * diffusion_rate;
    const double groups = fmax(1.0, ceil((cfg->final_time * euler_rate / cfg->cfl) /
                                           (double)cfg->step_multiple));
    if (!isfinite(groups) || groups >= (double)SIZE_MAX ||
        (size_t)groups > SIZE_MAX / cfg->step_multiple) {
        return CK_FV2_INVALID;
    }
    const size_t steps = (size_t)groups * cfg->step_multiple;
    const double dt = cfg->final_time / (double)steps;
    const double scale = dt / dx;
    if (dt <= 0.0 || scale <= 0.0 || !isfinite(scale)) {
        return CK_FV2_INVALID;
    }

    ck_fv2_plan *p = malloc(sizeof(*p) + (5 * cells + n) * sizeof(double));
    if (!p) {
        return CK_FV2_ALLOC;
    }
    p->info = (ck_fv2_info){steps, dx, dt};
    p->n = n;
    p->cells = cells;
    p->diffusivity = cfg->y_diffusivity;
    p->scale = scale;
    p->speeds = p->storage;
    p->x_flux = p->speeds + n;
    p->y_flux = p->x_flux + cells;
    p->stage = p->y_flux + cells;
    p->work[0] = p->stage + cells;
    p->work[1] = p->work[0] + cells;
    p->euler = euler;
    for (size_t i = 0; i < n; ++i) {
        p->speeds[i] = cfg->angular_velocity * (((double)i + 0.5) * dx - 0.5);
    }
    *out = p;
    return CK_FV2_OK;
}

ck_fv2_status ck_fv2_plan_create(const ck_fv2_config *cfg, ck_fv2_plan **out)
{
    return fv2_create(cfg, out, cfg && cfg->angular_velocity != 0.0 ?
                      fv2_rotation_euler : fv2_diffusion_euler);
}

ck_fv2_info ck_fv2_plan_info(const ck_fv2_plan *p)
{
    return p == NULL ? (ck_fv2_info){0} : p->info;
}

void ck_fv2_plan_destroy(ck_fv2_plan *p)
{
    free(p);
}

ck_fv2_status ck_fv2_advance(ck_fv2_plan *p, size_t steps, const double *input, double *out)
{
    if (!p || !input || !out || steps > p->info.steps) {
        return CK_FV2_INVALID;
    }
    for (size_t i = 0; i < p->cells; ++i) {
        if (!isfinite(input[i])) {
            return CK_FV2_NONFINITE;
        }
    }

    const double *current = input;
    for (size_t step = 0; step < steps; ++step) {
        double *next = p->work[step % 2];
        p->euler(p, current, p->stage);
        p->euler(p, p->stage, next);
        for (size_t i = 0; i < p->cells; ++i) {
            next[i] = 0.5 * current[i] + 0.5 * next[i];
        }
        current = next;
    }
    for (size_t i = 0; i < p->cells; ++i) {
        if (!isfinite(current[i])) {
            return CK_FV2_NONFINITE;
        }
    }
    memmove(out, current, p->cells * sizeof(*out));
    return CK_FV2_OK;
}

ck_fv2_status ck_fv2_solve(ck_fv2_plan *p, const double *input, double *out)
{
    return ck_fv2_advance(p, p == NULL ? 0 : p->info.steps, input, out);
}
